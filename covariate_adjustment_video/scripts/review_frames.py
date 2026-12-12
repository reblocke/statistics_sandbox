#!/usr/bin/env python3
"""Build timestamped motion strips from the actual local video frames."""

import argparse
import json
from pathlib import Path
import subprocess

import av
from PIL import Image, ImageDraw, ImageFont, ImageOps


from covariate_adjustment.media_scan import scan_video

if __package__:
    from .build import BUILD, CHAPTERS, FPS, INPUTS, build_lock, manifest
else:
    from build import BUILD, CHAPTERS, FPS, INPUTS, build_lock, manifest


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


def review_chapter(video, start, chapter, quality, output, references):
    timing = load(references / "timing" / f"{chapter}.json")
    height = 480 if quality == "preview" else 1080
    marks = load(references / "marks" / f"{chapter}-{height}p.json")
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


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("chapters", nargs="*", metavar="NN")
    parser.add_argument("--quality", default="final", choices=("preview", "final"))
    parser.add_argument("--video", help="Video path. For per-chapter videos use a {chapter} placeholder.")
    parser.add_argument("--output", type=Path, help="Defaults to build/review/<quality>.")
    parser.add_argument("--scan", action="store_true", help="Also scan every frame for possible flashes or blanks.")
    args = parser.parse_args()
    with build_lock(BUILD):
        run_review(args, parser)


def run_review(args, parser):
    final = BUILD / "deliverables" / "covariate-adjustment.captioned.mp4"
    snapshot = final.parent / INPUTS
    use_snapshot = args.quality == "final" and not args.video and snapshot.is_dir()
    references = snapshot if use_snapshot else BUILD
    ordered = tuple(item["id"] for item in manifest(snapshot)) if use_snapshot else CHAPTERS
    chapters = args.chapters or ordered
    if any(chapter not in ordered for chapter in chapters):
        parser.error(f"chapters must be zero-padded integers from {ordered[0]} to {ordered[-1]}")
    preview = BUILD / "preview" / "CA{chapter}.mp4"
    template = args.video or str(preview if args.quality == "preview" else final)
    assembled = "{chapter}" not in template
    if assembled:
        chapters_from_video = json.loads(subprocess.check_output(
            ["ffprobe", "-v", "error", "-show_chapters", "-of", "json", template],
        )).get("chapters", [])
        if chapters_from_video:
            if len(chapters_from_video) != len(ordered):
                parser.error(f"assembled video must contain all {len(ordered)} chapter markers")
            starts = {chapter: float(item["start_time"])
                      for chapter, item in zip(ordered, chapters_from_video)}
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
        run = review_chapter(video, starts[chapter], chapter, args.quality, output, references)
        print(f"CA-{chapter} {args.quality}: {len(run['samples'])} decoded samples", flush=True)
        runs.append(run)
    (output / "sample-index.json").write_text(json.dumps(runs, indent=2) + "\n", encoding="utf-8")
    if args.scan:
        if not args.video and args.quality == "final":
            cues = tuple(
                (starts[chapter] + cue["start"], starts[chapter] + cue["end"])
                for chapter in ordered
                for beat in load(references / "timing" / f"{chapter}.json")["beats"]
                for cue in beat["cues"]
            )
            scans = [scan_video(final, final.with_name("covariate-adjustment.mp4"), cues=cues, fps=FPS)]
        else:
            scans = [scan_video(path) for path in dict.fromkeys(run["video"] for run in runs)]
        (output / "sequence-scan.json").write_text(json.dumps(scans, indent=2) + "\n", encoding="utf-8")
        print(f"Scanned {sum(result['frames_scanned'] for result in scans)} consecutive frames", flush=True)


if __name__ == "__main__":
    main()
