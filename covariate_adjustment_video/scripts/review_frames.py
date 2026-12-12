#!/usr/bin/env python3
"""Build timestamped motion strips from the actual local video frames."""

import argparse
import json
import os
from pathlib import Path
import subprocess

import av
import numpy as np
from PIL import Image, ImageDraw, ImageFont, ImageOps


ROOT = Path(__file__).resolve().parents[1]
BUILD = Path(os.environ.get("CA_BUILD_DIR", ROOT / "build")).resolve()
CHAPTERS = tuple(f"{number:02d}" for number in range(1, 13))
FPS = 30


def load(path):
    return json.loads(path.read_text(encoding="utf-8"))


def review_points(timing, marks):
    """Return frame-indexed labels for transitions, settled reveals and cue samples."""
    last = timing["frames"] - 1
    points = {}

    def record(time, label):
        frame = min(max(int(time * FPS + 0.5), 0), last)
        points.setdefault(frame, []).append(label)

    record(0, "Chapter start")
    record(last / FPS, "Chapter end")
    for beat in timing["beats"]:
        for offset, label in ((-0.07, "before"), (0.24, "during"), (0.70, "after")):
            record(beat["start"] + offset, f"{beat['id']} / {label}")
    for mark in marks:
        record(mark["time"] - 0.22, f"{mark['name']} / motion")
        record(mark["time"] + 0.07, mark["name"])
    cues = [cue for beat in timing["beats"] for cue in beat["cues"]]
    for name, cue in zip(("first", "middle", "last"), (cues[0], cues[len(cues) // 2], cues[-1])):
        record((cue["start"] + cue["end"]) / 2, f"{name} caption")
    # Cover long intervals even where the production manifest logs no new mark.
    for left, right in zip(sorted(points), sorted(points)[1:]):
        for frame in range(left + 6 * FPS, right, 6 * FPS):
            record(frame / FPS, "continuous chapter sample")
    return sorted(points.items())


def frames(path, start, points, quality):
    """Yield the decoded original image at each ordered presentation timestamp."""
    with av.open(str(path)) as movie:
        stream = movie.streams.video[0]
        expected = 480 if quality == "preview" else 1080
        if stream.height != expected or stream.average_rate != FPS:
            raise ValueError(f"{path}: expected {expected}p at {FPS} fps")
        movie.seek(max(0, int((start - 0.03) / stream.time_base)), stream=stream)
        ordered = iter(points)
        number, labels = next(ordered)
        target = start + number / FPS
        for raw in movie.decode(stream):
            actual = raw.time
            # ffconcat can round timestamps by a few microseconds between chapters.
            if actual is None or actual < target - 0.002:
                continue
            if abs(actual - target) >= 0.03:
                raise ValueError(f"{path}: frame at {actual:.6f}s, expected {target:.6f}s")
            yield number, actual, labels, raw.to_image()
            point = next(ordered, None)
            if point is None:
                return
            number, labels = point
            target = start + number / FPS
        raise ValueError(f"{path}: frame missing at {target:.3f}s")


def write_strip(path, images, chapter, page):
    width, height = 480, 270
    gap, top, footer = 12, 48, 46
    cols, rows = 3, (len(images) + 2) // 3
    page_image = Image.new(
        "RGB",
        (cols * width + (cols + 1) * gap, top + rows * (height + footer + gap)),
        "#101820",
    )
    draw = ImageDraw.Draw(page_image)
    draw.text((gap, 12), f"CA-{chapter}  /  Ordered playback samples  /  {page}",
              fill="#F0F5F7", font=ImageFont.load_default(size=23))
    for index, (local, actual, labels, image) in enumerate(images):
        x = gap + (index % cols) * (width + gap)
        y = top + (index // cols) * (height + footer + gap)
        page_image.paste(ImageOps.contain(image, (width, height), Image.Resampling.LANCZOS), (x, y))
        draw.text((x, y + height + 2), f"{local / FPS:06.2f}s local · {actual:07.2f}s video",
                  fill="#F0F5F7", font=ImageFont.load_default(size=17))
        description = " · ".join(labels)
        draw.text((x, y + height + 23), description[:53], fill="#BAC9D0",
                  font=ImageFont.load_default(size=15))
    page_image.save(path, quality=92, subsampling=0)


def review_chapter(video, start, chapter, quality, output):
    timing = load(BUILD / "timing" / f"{chapter}.json")
    height = 480 if quality == "preview" else 1080
    marks = load(BUILD / "marks" / f"{chapter}-{height}p.json")
    points = review_points(timing, marks)
    halfway = timing["duration"] / 2
    representative = min(marks, key=lambda item: abs(item["time"] - halfway))
    pick = min(points, key=lambda item: abs(item[0] - (representative["time"] + 0.07) * FPS))[0]
    batch, receipt = [], []
    for number, actual, labels, image in frames(video, start, points, quality):
        if number == pick:
            image.save(output / f"CA{chapter}-representative.png")
        receipt.append({"frame": number, "time": actual, "labels": labels})
        batch.append((number, actual, labels, image))
        if len(batch) == 12:
            page = len(receipt) // 12
            write_strip(output / f"CA{chapter}-{page:02d}.jpg", batch, chapter, page)
            batch.clear()
    if batch:
        page = (len(receipt) + 11) // 12
        write_strip(output / f"CA{chapter}-{page:02d}.jpg", batch, chapter, page)
    return {"chapter": chapter, "video": str(video), "samples": receipt}


def scan_video(path, clean=None, *, cues=()):
    """Read every frame in presentation order and flag brief luma excursions."""
    width, height = 192, 108
    region = int(height * 0.80)
    blanks, flashes, caption_intrusions, missing_captions = [], [], [], []
    clean_in_caption_zone = []
    before, previous = None, None
    frame = -1
    cue_index = 0
    largest_top_change = 0

    def luma(source):
        command = [
            "ffmpeg", "-nostdin", "-v", "error", "-threads", "2", "-i", str(source),
            "-map", "0:v:0", "-filter_threads", "1", "-vf", f"scale={width}:{height}:flags=area",
            "-fps_mode", "passthrough", "-f", "rawvideo", "-pix_fmt", "gray", "-",
        ]
        with subprocess.Popen(command, stdout=subprocess.PIPE) as process:
            try:
                for data in iter(lambda: process.stdout.read(width * height), b""):
                    yield np.frombuffer(data, dtype=np.uint8).reshape(height, width).astype(np.int16)
            finally:
                process.stdout.close()
                if process.wait():
                    raise RuntimeError(f"Sequential decode failed for {source}")

    original = luma(clean) if clean else iter(())
    for frame, picture in enumerate(luma(path)):
        top = picture[:region]
        if np.count_nonzero(top > 75) < 8:
            blanks.append(frame)
        if before is not None and np.abs(before - top).mean() < 0.18:
            if min(np.abs(before - previous).mean(), np.abs(top - previous).mean()) > 0.85:
                flashes.append(frame - 1)
        before, previous = previous, top
        base = next(original, None) if clean else picture
        if base is None:
            raise ValueError("Captioned video has more frames than clean video.")
        if np.count_nonzero(base[region + 1:] > 75) > 25:
            clean_in_caption_zone.append(frame)
        if clean:
            delta = np.abs(picture - base)
            # One reduced frame pixel straddles the 80% boundary. Leave a one-pixel guard.
            top_change = int(np.count_nonzero(delta[:region - 1] > 12))
            largest_top_change = max(largest_top_change, top_change)
            if top_change > 40:
                caption_intrusions.append(frame)
            now = frame / FPS
            while cue_index < len(cues) and cues[cue_index][1] < now:
                cue_index += 1
            if cue_index < len(cues):
                start, end = cues[cue_index]
                if start + 0.07 < now < end - 0.07 and np.count_nonzero(delta[region:] > 12) < 8:
                    missing_captions.append(frame)
    if clean and next(original, None) is not None:
        raise ValueError("Clean video has more frames than captioned video.")
    return {
        "video": str(path), "frames_scanned": frame + 1, "low_luma_content_frames": blanks,
        "isolated_large_luma_excursions": flashes, "possible_caption_intrusions": caption_intrusions,
        "possible_missing_captions": missing_captions, "max_changed_pixels_above_caption_zone": largest_top_change,
        "possible_clean_content_in_caption_zone": clean_in_caption_zone,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("chapters", nargs="*", metavar="NN")
    parser.add_argument("--quality", default="final", choices=("preview", "final"))
    parser.add_argument("--video", help="Video path. For per-chapter videos use a {chapter} placeholder.")
    parser.add_argument("--output", type=Path, help="Defaults to build/review/<quality>.")
    parser.add_argument("--scan", action="store_true", help="Also scan every frame for possible flashes or blanks.")
    args = parser.parse_args()
    chapters = args.chapters or CHAPTERS
    if any(chapter not in CHAPTERS for chapter in chapters):
        parser.error("chapters must be zero-padded integers from 01 to 12")
    final = BUILD / "deliverables" / "covariate-adjustment.captioned.mp4"
    preview = BUILD / "preview" / "CA{chapter}.mp4"
    template = args.video or str(preview if args.quality == "preview" else final)
    assembled = "{chapter}" not in template
    if assembled:
        chapters_from_video = json.loads(subprocess.check_output(
            ["ffprobe", "-v", "error", "-show_chapters", "-of", "json", template],
        )).get("chapters", [])
        if chapters_from_video:
            if len(chapters_from_video) != len(CHAPTERS):
                parser.error("assembled video must contain all twelve chapter markers")
            starts = {chapter: float(item["start_time"])
                      for chapter, item in zip(CHAPTERS, chapters_from_video)}
        elif len(chapters) == 1:
            starts = {chapters[0]: 0}
        else:
            parser.error("an unchaptered video requires one chapter or a {chapter} path")
    else:
        starts = dict.fromkeys(chapters, 0)
    output = args.output or BUILD / "review" / args.quality
    output.mkdir(parents=True, exist_ok=True)
    runs = []
    for chapter in chapters:
        video = Path(template.format(chapter=chapter))
        run = review_chapter(video, starts[chapter], chapter, args.quality, output)
        print(f"CA-{chapter} {args.quality}: {len(run['samples'])} decoded samples", flush=True)
        runs.append(run)
    (output / "sample-index.json").write_text(json.dumps(runs, indent=2) + "\n", encoding="utf-8")
    if args.scan:
        if not args.video and args.quality == "final":
            cues = tuple(
                (starts[chapter] + cue["start"], starts[chapter] + cue["end"])
                for chapter in CHAPTERS
                for beat in load(BUILD / "timing" / f"{chapter}.json")["beats"]
                for cue in beat["cues"]
            )
            scans = [scan_video(final, final.with_name("covariate-adjustment.mp4"), cues=cues)]
        else:
            scans = [scan_video(path) for path in dict.fromkeys(run["video"] for run in runs)]
        (output / "sequence-scan.json").write_text(json.dumps(scans, indent=2) + "\n", encoding="utf-8")
        print(f"Scanned {sum(result['frames_scanned'] for result in scans)} consecutive frames", flush=True)


if __name__ == "__main__":
    main()
