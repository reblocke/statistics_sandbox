#!/usr/bin/env python3
"""Build timestamped motion strips from the actual local video frames."""

import argparse
from fractions import Fraction
import json
from pathlib import Path
import shutil
import subprocess

import av
import numpy as np
from PIL import Image, ImageDraw, ImageFont, ImageOps


from build import BUILD, CHAPTERS, FPS, NAME, OUT, SIZES, caption_font, caption_tile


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
        for index, cue in enumerate(beat["cues"], 1):
            record(cue["start"] + .24, f"{beat['id']}.{index} / cue transition")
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
    draw.text((gap, 12), f"TH-{chapter}  /  Ordered playback samples  /  {page}",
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
    representative = min(marks or [{"time": halfway}], key=lambda item: abs(item["time"] - halfway))
    pick = min(points, key=lambda item: abs(item[0] - (representative["time"] + 0.07) * FPS))[0]
    batch, receipt = [], []
    for number, actual, labels, image in frames(video, start, points, quality):
        if number == pick:
            image.save(output / f"TH{chapter}-representative.png")
        receipt.append({"frame": number, "time": actual, "labels": labels,
                        "representative": number == pick})
        batch.append((number, actual, labels, image))
        if len(batch) == 12:
            page = len(receipt) // 12
            write_strip(output / f"TH{chapter}-{page:02d}.jpg", batch, chapter, page)
            batch.clear()
    if batch:
        page = (len(receipt) + 11) // 12
        write_strip(output / f"TH{chapter}-{page:02d}.jpg", batch, chapter, page)
    return {"chapter": chapter, "video": str(video), "samples": receipt}


def contact_sheet(output, runs):
    """Combine the chapter representatives with their video timecodes."""
    width, height = 512, 288
    gap, heading, foot = 14, 66, 34
    rows = (len(runs) + 1) // 2
    board = Image.new("RGB", (2 * width + 3 * gap, heading + rows * (height + foot + gap)), "#101820")
    draw = ImageDraw.Draw(board)
    title = "Conflicting trials or conflicting interpretations?"
    draw.text((gap, 16), title, fill="#F0F5F7", font=ImageFont.load_default(size=28))
    for index, run in enumerate(runs):
        chapter = run["chapter"]
        x, y = gap + index % 2 * (width + gap), heading + index // 2 * (height + foot + gap)
        selected = next(sample for sample in run["samples"] if sample["representative"])
        with Image.open(output / f"TH{chapter}-representative.png") as image:
            board.paste(ImageOps.contain(image, (width, height), Image.Resampling.LANCZOS), (x, y))
        when = f"{selected['time'] // 60:02.0f}:{selected['time'] % 60:05.2f}"
        draw.text((x, y + height + 4), f"TH-{chapter}  ·  {when}",
                  fill="#BAC9D0", font=ImageFont.load_default(size=22))
    path = output / "contact-sheet.jpg"
    board.save(path, quality=92, subsampling=0)
    return path


def scan_video(path, clean=None, *, cues=()):
    """Read every frame in presentation order and flag brief luma excursions."""
    width, height = 192, 108
    region = int(height * 0.80)
    blanks, flashes, caption_intrusions, missing_captions, stray_captions = [], [], [], [], []
    clean_in_caption_zone = []
    before, previous = None, None
    frame = -1
    cue_index = 0
    cue_frames = [(round(start * FPS), round(end * FPS)) for start, end in cues]
    caption_frames_seen = 0
    caption_runs = 0
    previously_visible = False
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
            while cue_index < len(cue_frames) and cue_frames[cue_index][1] <= frame:
                cue_index += 1
            expected = cue_index < len(cue_frames) and cue_frames[cue_index][0] <= frame
            # White glyphs survive downsampling. Ignore the seam with the plot area.
            visible = np.count_nonzero(delta[region + 1:] > 36) >= 8
            if visible:
                caption_frames_seen += 1
                caption_runs += int(not previously_visible)
            previously_visible = visible
            if expected and not visible:
                missing_captions.append(frame)
            if visible and not expected:
                stray_captions.append(frame)
    if clean and next(original, None) is not None:
        raise ValueError("Clean video has more frames than captioned video.")
    return {
        "video": str(path), "frames_scanned": frame + 1, "low_luma_content_frames": blanks,
        "expected_caption_cues": len(cues), "visible_caption_runs": caption_runs,
        "frames_with_caption_pixels": caption_frames_seen,
        "isolated_large_luma_excursions": flashes, "possible_caption_intrusions": caption_intrusions,
        "possible_missing_captions": missing_captions, "possible_stray_captions": stray_captions,
        "max_changed_pixels_above_caption_zone": largest_top_change,
        "possible_clean_content_in_caption_zone": clean_in_caption_zone,
    }


def compare_caption_text(video, captions):
    """Check that the visible letters at each cue midpoint match the authored lines."""
    width, height = SIZES["final"]
    band = round(height * .20 / 2) * 2
    font = ImageFont.truetype(str(caption_font()), round(height * .059))
    points = [(round((start + end) * FPS / 2), lines) for start, end, lines in captions]
    scores = []
    for _, actual, lines, image in frames(video, 0, points, "final"):
        expected = caption_tile(lines, (width, band), font).convert("L")
        observed = image.crop((0, height - band, width, height)).convert("L")
        reference_ink = np.asarray(expected) > 160
        rendered_ink = np.asarray(observed) > 160
        agreement = 2 * np.count_nonzero(reference_ink & rendered_ink) / (
            np.count_nonzero(reference_ink) + np.count_nonzero(rendered_ink)
        )
        scores.append({"time": actual, "glyph_dice": round(agreement, 5)})
    return {"cues_compared": len(scores), "min_glyph_dice": min(s["glyph_dice"] for s in scores),
            "possible_text_mismatches": [s for s in scores if s["glyph_dice"] < .97]}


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
        parser.error(f"chapters must be zero-padded integers from {CHAPTERS[0]} to {CHAPTERS[-1]}")
    final = OUT / f"{NAME}.captioned.mp4"
    preview = BUILD / "preview" / "TH{chapter}.mp4"
    template = args.video or str(preview if args.quality == "preview" else final)
    assembled = "{chapter}" not in template
    if assembled:
        chapters_from_video = json.loads(subprocess.check_output(
            ["ffprobe", "-v", "error", "-show_chapters", "-of", "json", template],
        )).get("chapters", [])
        if chapters_from_video:
            if len(chapters_from_video) != len(CHAPTERS):
                parser.error(f"assembled video must contain all {len(CHAPTERS)} chapter markers")
            # ffprobe's six-decimal time string can move a half-frame tie by one frame.
            starts = {chapter: float(int(item["start"]) * Fraction(item["time_base"]))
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
        print(f"TH-{chapter} {args.quality}: {len(run['samples'])} decoded samples", flush=True)
        runs.append(run)
    (output / "sample-index.json").write_text(json.dumps(runs, indent=2) + "\n", encoding="utf-8")
    overview = contact_sheet(output, runs)
    if args.quality == "final" and not args.video and tuple(chapters) == CHAPTERS:
        if overview.resolve() != (OUT / overview.name).resolve():
            shutil.copyfile(overview, OUT / overview.name)
    if args.scan:
        if not args.video and args.quality == "final":
            captions = [
                (starts[chapter] + cue["start"], starts[chapter] + cue["end"], cue["lines"])
                for chapter in CHAPTERS
                for beat in load(BUILD / "timing" / f"{chapter}.json")["beats"]
                for cue in beat["cues"]
            ]
            cues = [(start, end) for start, end, _ in captions]
            scans = [scan_video(final, final.with_name(f"{NAME}.mp4"), cues=cues)]
            scans[0]["rendered_text"] = compare_caption_text(final, captions)
        else:
            scans = [scan_video(path) for path in dict.fromkeys(run["video"] for run in runs)]
        scan_path = output / "sequence-scan.json"
        scan_path.write_text(json.dumps(scans, indent=2) + "\n", encoding="utf-8")
        if args.quality == "final" and not args.video and tuple(chapters) == CHAPTERS:
            if scan_path.resolve() != (OUT / scan_path.name).resolve():
                shutil.copyfile(scan_path, OUT / scan_path.name)
        print(f"Scanned {sum(result['frames_scanned'] for result in scans)} consecutive frames", flush=True)


if __name__ == "__main__":
    main()
