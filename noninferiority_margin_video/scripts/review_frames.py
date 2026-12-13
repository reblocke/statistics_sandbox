#!/usr/bin/env python3
"""Build timestamped motion strips from the actual local video frames."""

import argparse
import json
import math
from pathlib import Path
import shutil
import subprocess

import av
import numpy as np
from PIL import Image, ImageDraw, ImageFont, ImageOps


from build import BUILD, CHAPTERS, FPS, NAME, OUT


OVERVIEW_MARKS = {
    "03": "margin-5-settled",
    "04": "opposite-rule-verdicts",
    "05": "n-4000-width-and-reverse-margin",
    "06": "availability-and-switching",
    "10": "whole-interval-claims",
}


def load(path):
    return json.loads(path.read_text(encoding="utf-8"))


def review_path(path):
    """Keep references to local build artifacts usable when the build folder moves."""
    path = Path(path)
    resolved = path.resolve()
    for public in (OUT, BUILD / "preview"):
        active = public.resolve()
        if resolved.is_relative_to(active):
            return str(public.relative_to(BUILD) / resolved.relative_to(active))
        if path.absolute().is_relative_to(public):
            return str(path.absolute().relative_to(BUILD))
    return str(resolved.relative_to(BUILD) if resolved.is_relative_to(BUILD) else resolved)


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
    for index, cue in enumerate(cues, start=1):
        record((cue["start"] + cue["end"]) / 2, f"caption {index}")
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
    draw.text((gap, 12), f"NI-{chapter}  /  Ordered playback samples  /  {page}",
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
    # The overview should show readable values after the reveal has settled.
    focus = [mark for mark in marks if mark["name"] == OVERVIEW_MARKS.get(chapter)]
    representative = min(focus or marks or [{"time": halfway}], key=lambda item: abs(item["time"] - halfway))
    pick = min(points, key=lambda item: abs(item[0] - (representative["time"] + 0.07) * FPS))[0]
    batch, receipt = [], []
    for number, actual, labels, image in frames(video, start, points, quality):
        if number == pick:
            image.save(output / f"NI{chapter}-representative.png")
        receipt.append({"frame": number, "time": actual, "labels": labels,
                        "representative": number == pick})
        batch.append((number, actual, labels, image))
        if len(batch) == 12:
            page = len(receipt) // 12
            write_strip(output / f"NI{chapter}-{page:02d}.jpg", batch, chapter, page)
            batch.clear()
    if batch:
        page = (len(receipt) + 11) // 12
        write_strip(output / f"NI{chapter}-{page:02d}.jpg", batch, chapter, page)
    return {"chapter": chapter, "video": review_path(video), "samples": receipt}


def contact_sheet(output, runs):
    """Combine the chapter representatives with their video timecodes."""
    width, height = 512, 288
    gap, heading, foot = 14, 66, 34
    rows = (len(runs) + 1) // 2
    board = Image.new("RGB", (2 * width + 3 * gap, heading + rows * (height + foot + gap)), "#101820")
    draw = ImageDraw.Draw(board)
    title = "Noninferiority: testing what matters"
    draw.text((gap, 16), title, fill="#F0F5F7", font=ImageFont.load_default(size=28))
    for index, run in enumerate(runs):
        chapter = run["chapter"]
        x, y = gap + index % 2 * (width + gap), heading + index // 2 * (height + foot + gap)
        selected = next(sample for sample in run["samples"] if sample["representative"])
        with Image.open(output / f"NI{chapter}-representative.png") as image:
            board.paste(ImageOps.contain(image, (width, height), Image.Resampling.LANCZOS), (x, y))
        when = f"{selected['time'] // 60:02.0f}:{selected['time'] % 60:05.2f}"
        draw.text((x, y + height + 4), f"NI-{chapter}  ·  {when}",
                  fill="#BAC9D0", font=ImageFont.load_default(size=22))
    path = output / "contact-sheet.jpg"
    board.save(path, quality=92, subsampling=0)
    return path


def scan_video(path, clean=None, *, cues=(), clean_input=False):
    """Read every frame in presentation order and flag brief luma excursions."""
    width, height = 192, 108
    region = int(height * 0.80)
    blanks, flashes, caption_intrusions, missing_captions, stray_captions = [], [], [], [], []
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
        if (clean or clean_input) and np.count_nonzero(base[region + 1:] > 75) > 25:
            clean_in_caption_zone.append(frame)
        if clean:
            delta = np.abs(picture - base)
            # One reduced frame pixel straddles the 80% boundary. Leave a one-pixel guard.
            top_change = int(np.count_nonzero(delta[:region - 1] > 12))
            largest_top_change = max(largest_top_change, top_change)
            if top_change > 40:
                caption_intrusions.append(frame)
            now = frame / FPS
            while cue_index < len(cues) and cues[cue_index][1] + 0.07 < now:
                cue_index += 1
            start, end = cues[cue_index] if cue_index < len(cues) else (math.inf, math.inf)
            subtitle_pixels = np.count_nonzero(delta[region:] > 12)
            if start + 0.07 < now < end - 0.07 and subtitle_pixels < 8:
                missing_captions.append(frame)
            if now < start - 0.07 and subtitle_pixels > 24:
                stray_captions.append(frame)
    if clean and next(original, None) is not None:
        raise ValueError("Clean video has more frames than captioned video.")
    paired = clean is not None
    return {
        "video": review_path(path), "frames_scanned": frame + 1, "low_luma_content_frames": blanks,
        "isolated_large_luma_excursions": flashes, "clean_reference": review_path(clean) if paired else None,
        "timed_cues_checked": len(cues) if paired else 0,
        "checks_run": {"blanks": True, "flashes": True, "clean_caption_zone": paired or clean_input,
                       "caption_intrusions": paired, "missing_captions": paired, "stray_captions": paired},
        "possible_caption_intrusions": caption_intrusions if paired else None,
        "possible_missing_captions": missing_captions if paired else None,
        "possible_stray_captions": stray_captions if paired else None,
        "max_changed_pixels_above_caption_zone": largest_top_change if paired else None,
        "possible_clean_content_in_caption_zone": clean_in_caption_zone if paired or clean_input else None,
    }


def clean_reference(video, explicit):
    """Find the clean sibling using the public name or the destination of a symlink."""
    if not video.is_file():
        raise ValueError(f"Video is missing: {video}")
    if explicit is None:
        aliases = [video, video.resolve()]
        default = OUT / f"{NAME}.captioned.mp4"
        if default.is_file() and video.samefile(default):
            aliases.append(default)
        companions = [path.with_name(path.name.removesuffix(".captioned.mp4") + ".mp4")
                      for path in aliases if path.name.endswith(".captioned.mp4")]
        if not companions:
            return None
        reference = next((path for path in companions if path.is_file()), companions[0])
    else:
        reference = explicit
    if not reference.is_file():
        raise ValueError(f"Clean reference is missing: {reference}. Supply its path with --clean-video.")
    if reference.samefile(video):
        raise ValueError(f"The captioned input and clean reference are the same file: {video}")
    if reference.name.endswith(".captioned.mp4") or reference.resolve().name.endswith(".captioned.mp4"):
        raise ValueError(f"--clean-video points to a captioned edition: {reference}")
    return reference


def scan_inputs(template, clean_template, chapters, starts):
    per_chapter = "{chapter}" in template
    if clean_template and ("{chapter}" in clean_template) != per_chapter and len(starts) > 1:
        raise ValueError("Use matching {chapter} templates for per-chapter pairs, or two paths for a whole film.")
    if per_chapter:
        sources = [(Path(template.format(chapter=chapter)), {chapter: 0}) for chapter in chapters]
    else:
        # A whole movie is scanned in full even when only some chapter sheets were requested.
        sources = [(Path(template), starts)]
    for video, offsets in sources:
        chapter = next(iter(offsets))
        explicit = Path(clean_template.format(chapter=chapter)) if clean_template else None
        reference = clean_reference(video, explicit)
        cues = ()
        clean_input = False
        if reference is not None:
            cues = tuple((start + cue["start"], start + cue["end"])
                         for key, start in offsets.items()
                         for beat in load(BUILD / "timing" / f"{key}.json")["beats"]
                         for cue in beat["cues"])
        else:
            known_clean = (OUT / f"{NAME}.mp4", BUILD / "preview" / f"{NAME}.mp4",
                           BUILD / "preview" / f"NI{chapter}.mp4", BUILD / "video" / "preview" / f"NI{chapter}.mp4",
                           BUILD / "video" / "final" / f"NI{chapter}.mp4")
            clean_input = any(path.is_file() and video.samefile(path) for path in known_clean)
        yield video, reference, cues, clean_input


def chapter_cuts(video, starts, output):
    """Place the last and first decoded frames on either side of each cut together."""
    w, h, gap = 512, 288, 14
    heading, row = 52, h + 42
    sheet = Image.new("RGB", (2 * w + 3 * gap, heading + (len(CHAPTERS) - 1) * row), "#101820")
    draw = ImageDraw.Draw(sheet)
    font = ImageFont.load_default(size=18)
    for col, name in enumerate(("Last frame before the cut", "First frame after the cut")):
        draw.text((gap + col * (w + gap), 14), name, font=font, fill="#F0F5F7")
    for index, (left, right) in enumerate(zip(CHAPTERS, CHAPTERS[1:])):
        cut = starts[right]
        pair = frames(video, cut - 1 / FPS, [(0, [left]), (1, [right])], "final")
        for col, when, labels, img in pair:
            x, y = gap + col * (w + gap), heading + index * row
            sheet.paste(ImageOps.contain(img, (w, h), Image.Resampling.LANCZOS), (x, y))
            draw.text((x, y + h + 3), f"NI-{labels[0]}   {int(when // 60)}:{when % 60:05.2f}",
                      font=font, fill="#BAC9D0")
    path = output / "chapter-cuts.jpg"
    sheet.save(path, quality=92, subsampling=0)
    return path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("chapters", nargs="*", metavar="NN")
    parser.add_argument("--quality", default="final", choices=("preview", "final"))
    parser.add_argument("--video", help="Video path. For per-chapter videos use a {chapter} placeholder.")
    parser.add_argument("--clean-video", help="Clean reference for a captioned --scan, optionally with {chapter}. "
                        "A *.captioned.mp4 input uses its *.mp4 sibling by default.")
    parser.add_argument("--output", type=Path, help="Defaults to build/review/<quality>.")
    parser.add_argument("--scan", action="store_true", help="Also scan every frame for possible flashes or blanks.")
    args = parser.parse_args()
    if args.clean_video and not args.scan:
        parser.error("--clean-video is used with --scan.")
    chapters = args.chapters or CHAPTERS
    if any(chapter not in CHAPTERS for chapter in chapters):
        parser.error(f"Choose a chapter from {', '.join(CHAPTERS)}.")
    final = OUT / f"{NAME}.captioned.mp4"
    preview = BUILD / "preview" / "NI{chapter}.mp4"
    template = args.video or str(preview if args.quality == "preview" else final)
    assembled = "{chapter}" not in template
    if assembled:
        chapters_from_video = json.loads(subprocess.check_output(
            ["ffprobe", "-v", "error", "-show_chapters", "-of", "json", template],
        )).get("chapters", [])
        if chapters_from_video:
            if len(chapters_from_video) != len(CHAPTERS):
                parser.error(f"Expected {len(CHAPTERS)} chapter markers from the manifest.")
            starts = {chapter: float(item["start_time"])
                      for chapter, item in zip(CHAPTERS, chapters_from_video)}
        elif len(chapters) == 1:
            starts = {chapters[0]: 0}
        else:
            parser.error("an unchaptered video requires one chapter or a {chapter} path")
    else:
        starts = dict.fromkeys(chapters, 0)
    try:
        inputs = list(scan_inputs(template, args.clean_video, chapters, starts)) if args.scan else []
    except ValueError as error:
        parser.error(str(error))
    output = args.output or BUILD / "review" / args.quality
    output.mkdir(parents=True, exist_ok=True)
    runs = []
    for chapter in chapters:
        video = Path(template.format(chapter=chapter))
        run = review_chapter(video, starts[chapter], chapter, args.quality, output)
        print(f"NI-{chapter} {args.quality}: {len(run['samples'])} decoded samples", flush=True)
        runs.append(run)
    (output / "sample-index.json").write_text(json.dumps(runs, indent=2) + "\n", encoding="utf-8")
    overview = contact_sheet(output, runs)
    if args.quality == "final" and not args.video and tuple(chapters) == CHAPTERS:
        for sheet in (overview, chapter_cuts(final, starts, output)):
            if sheet.resolve() != (OUT / sheet.name).resolve():
                shutil.copyfile(sheet, OUT / sheet.name)
    if args.scan:
        scans = [scan_video(path, reference, cues=cues, clean_input=clean_input)
                 for path, reference, cues, clean_input in inputs]
        (output / "sequence-scan.json").write_text(json.dumps(scans, indent=2) + "\n", encoding="utf-8")
        print(f"Scanned {sum(result['frames_scanned'] for result in scans)} consecutive frames", flush=True)


if __name__ == "__main__":
    main()
