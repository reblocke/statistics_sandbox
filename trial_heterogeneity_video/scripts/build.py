#!/usr/bin/env python3
"""Build the local narrated Manim video from measured, sample-aligned cues."""

from __future__ import annotations

import argparse
from array import array
from concurrent.futures import ThreadPoolExecutor
from functools import cache
import hashlib
import inspect
import json
import math
import os
from pathlib import Path
import platform
import re
import shlex
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory
import wave


ROOT = Path(__file__).resolve().parents[1]
BUILD = Path(os.environ.get("TH_BUILD_DIR", ROOT / "build")).resolve()
FPS = 30
SAMPLE_RATE = 48_000
FRAME_SAMPLES = SAMPLE_RATE // FPS
MAX_LINES = 2
MAX_LINE = 42
MAX_RATE = 17
CHAPTERS = ("01", "02", "03", "04", "05")
SIZES = {"preview": (854, 480), "final": (1920, 1080)}
SHARED_PICTURE_FILES = ("__init__.py", "scenes.py", "style.py", "model.py", "fixtures.json")
CHAPTER_PICTURE_FILES = {
    "01": ("journal_club.py", "pair_plots.py"),
    "02": ("pairs.py", "pair_plots.py"),
    "03": ("sampling_chapters.py",),
    "04": ("forest_chapters.py",),
    "05": ("closing.py", "pair_plots.py"),
}
NAME = "trial-heterogeneity"
TITLE = "Conflicting trials or conflicting interpretations?"
OUT = BUILD / "deliverables"


def run(args, *, log=None, capture=False, input_data=None):
    args = [str(argument) for argument in args]
    if log:
        log.parent.mkdir(parents=True, exist_ok=True)
        with log.open("a", encoding="utf-8") as transcript:
            transcript.write("\n$ " + shlex.join(args) + "\n")
            transcript.flush()
            result = subprocess.run(
                args, cwd=ROOT, stdout=transcript, stderr=subprocess.STDOUT, input=input_data
            )
            transcript.write(f"\nexit {result.returncode}\n")
        if result.returncode:
            raise RuntimeError(f"Command exited {result.returncode}. See {log}")
        return None
    return subprocess.run(
        args, cwd=ROOT, check=True, stdout=subprocess.PIPE if capture else None, input=input_data
    ).stdout


def probe(path, *, frames=False):
    flags = ["-count_frames"] if frames else []
    output = run(
        ["ffprobe", "-v", "error", *flags, "-show_format", "-show_streams",
         "-show_chapters", "-of", "json", path], capture=True
    )
    return json.loads(output)


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def write_text(path, text):
    path.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix=f".{path.name}-", dir=path.parent) as directory:
        temporary = Path(directory) / path.name
        temporary.write_text(text, encoding="utf-8")
        temporary.replace(path)


def write_json(path, value):
    write_text(path, json.dumps(value, ensure_ascii=False, indent=2) + "\n")


def digest(paths, *settings):
    result = hashlib.sha256()
    for path in paths:
        result.update(path.name.encode())
        with path.open("rb") as stream:
            result.update(hashlib.file_digest(stream, "sha256").digest())
    result.update(repr(settings).encode())
    return result.hexdigest()


NUMBER_WORD = (
    r"(?:zero|oh|one|two|three|four|five|six|seven|eight|nine|ten|eleven|twelve|"
    r"thirteen|fourteen|fifteen|sixteen|seventeen|eighteen|nineteen|twenty|"
    r"thirty|forty|fifty|sixty|seventy|eighty|ninety)(?:-[a-z]+)?"
)
COMPOUND_UNIT = r"(?:percentage points?|standard errors?|degrees of freedom)"
MAGNITUDE = r"(?:hundred(?: (?:thousand|million))?|thousand|million)"
QUANTITY = re.compile(
    rf"(?<!\w)(?:(?:(?:minus|plus|negative|positive) )?"
    rf"(?:[+−-]?\d+(?:[.,]\d+)*|(?:{NUMBER_WORD}(?: {MAGNITUDE})?|a {MAGNITUDE})"
    rf"(?: point {NUMBER_WORD}(?: {NUMBER_WORD}){{0,5}}| and a half)?)"
    rf"(?: (?:{COMPOUND_UNIT}|percent|pp|days))?|{COMPOUND_UNIT}|(?:trial|collection) [A-D])(?!\w)",
    flags=re.IGNORECASE,
)


def wrap(text):
    """Keep sentences, quantities and trial labels together when they fit."""
    if len(text) <= MAX_LINE:
        return [text]
    protected = [group.span() for group in QUANTITY.finditer(text)]
    words = text.split()
    candidates = []
    for index in range(1, len(words)):
        left, right = " ".join(words[:index]), " ".join(words[index:])
        if len(left) > MAX_LINE or len(right) > MAX_LINE:
            continue
        if any(start < len(left) < end for start, end in protected):
            continue
        sentence_end = left.endswith((".", "?", "!"))
        balance = abs(len(left) - len(right)) - (7 if left.endswith(",") else 0)
        score = (not sentence_end, balance)
        candidates.append((score, left, right))
    if not candidates:
        raise ValueError(f"Caption needs an authored phrase break at {MAX_LINE} characters: {text}")
    _, left, right = min(candidates)
    return [left, right]


def narration(chapter):
    path = ROOT / "narration" / f"{chapter}.json"
    source = path.read_bytes()
    script = json.loads(source)
    if not script.get("title") or not script.get("beats"):
        raise ValueError(f"{path.name}: expected title and nonempty beats")
    seen = set()
    for beat in script["beats"]:
        if beat["id"] in seen:
            raise ValueError(f"{path.name}: repeated beat {beat['id']}")
        seen.add(beat["id"])
        if not beat["cues"]:
            raise ValueError(f"{path.name}: empty beat {beat['id']}")
        try:
            holds = [beat.get("hold", 0.3), beat.get("gap", 0.0), *beat.get("pauses", {}).values()]
            indices = {str(index) for index in range(1, len(beat["cues"]))}
            if not all(0 <= seconds <= 10 for seconds in holds):
                raise ValueError("pause durations must be 0–10 seconds")
            if not beat.get("pauses", {}).keys() <= indices:
                raise ValueError("use 1-based pause indices before the final cue")
            for text in beat["cues"]:
                if not text or text != " ".join(text.split()):
                    raise ValueError(f"empty cue or unintended whitespace: {text!r}")
                wrap(text)
        except (KeyError, TypeError, ValueError) as error:
            raise ValueError(f"{path.name} beat {beat['id']}: {error}") from error
    return script, hashlib.sha256(source).hexdigest()


def wav_frames(path):
    with wave.open(str(path), "rb") as source:
        if (source.getnchannels(), source.getsampwidth(), source.getframerate()) != (
            1, 2, SAMPLE_RATE
        ):
            raise ValueError(f"Expected signed 16-bit mono {SAMPLE_RATE} Hz: {path}")
        return source.getnframes()


def write_wave(path, pcm):
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(".tmp")
    with wave.open(str(temporary), "wb") as stream:
        stream.setparams((1, 2, SAMPLE_RATE, 0, "NONE", ""))
        stream.writeframes(pcm)
    temporary.replace(path)


def silence(seconds):
    return bytes(2 * round(seconds * SAMPLE_RATE))


def speech_bounds(pcm):
    """Return sample indices for the first/last audible 10 ms windows."""
    samples = array("h")
    samples.frombytes(pcm)
    if sys.byteorder != "little":
        samples.byteswap()
    window = SAMPLE_RATE // 100
    floor = max(26, max(map(abs, samples), default=0) * 0.012)
    begins = []
    for start in range(0, len(samples), window):
        portion = samples[start:start + window]
        energy = sum(value * value for value in portion)
        if energy > floor * floor * len(portion):
            begins.append(start)
    if not begins:
        raise ValueError("Speech backend returned silent audio")
    return begins[0], min(len(samples), begins[-1] + window)


def decode_pcm(path, *, tempo=1):
    return run(
        ["ffmpeg", "-nostdin", "-v", "error", "-i", path,
         "-af", f"atempo={tempo:.8f},aresample={SAMPLE_RATE}", "-f", "s16le",
         "-acodec", "pcm_s16le", "-ac", "1", "-"], capture=True
    )


def spoken_clip(text, temporary, voice, rate, pace, recording):
    if recording is None:
        source = temporary / "phrase.wav"
        source.unlink(missing_ok=True)
        run(["say", "-v", voice, "-r", rate, "-o", source,
             f"--data-format=LEI16@{SAMPLE_RATE}", "-f", "-"], input_data=text.encode())
    else:
        source = recording
    base_tempo = pace if recording is None else 1
    pcm = decode_pcm(source, tempo=base_tempo)
    first, last = speech_bounds(pcm)
    target = min(5.84, max(0.86, len(text) / MAX_RATE + 0.01))
    speech_seconds = (last - first) / SAMPLE_RATE
    if speech_seconds > 5.88 or speech_seconds < target - 0.14:
        tempo = min(2.0, max(0.5, base_tempo * speech_seconds / target))
        pcm = decode_pcm(source, tempo=tempo)
        first, last = speech_bounds(pcm)
    handle = round(0.06 * SAMPLE_RATE)
    sample_start, sample_end = max(0, first - handle), min(len(pcm) // 2, last + handle)
    clip = pcm[2 * sample_start: 2 * sample_end]
    return clip, first - sample_start, last - sample_start


@cache
def tool_version(binary):
    return run([binary, "-version"], capture=True).decode().splitlines()[0]


def build_audio(chapter, args):
    script, narration_sha256 = narration(chapter)
    time_path = BUILD / "timing" / f"{chapter}.json"
    audio_path = BUILD / "audio" / f"{chapter}.wav"
    recordings = None
    if args.recordings:
        directory = args.recordings.resolve() / chapter
        recordings = [
            directory / f"{beat['id']}-{cue_index:02d}.wav"
            for beat in script["beats"] for cue_index, _ in enumerate(beat["cues"], start=1)
        ]
    algorithm = tuple(inspect.getsource(function) for function in (
        build_audio, decode_pcm, speech_bounds, spoken_clip, wrap
    ))
    key = digest(recordings or (), narration_sha256, algorithm, QUANTITY.pattern,
                 args.voice, args.rate, args.tempo, platform.release(), tool_version("ffmpeg"),
                 SAMPLE_RATE, FPS)
    if audio_path.is_file() and time_path.is_file():
        cached = read_json(time_path)
        if (cached.get("source") == key and cached.get("narration_sha256") == narration_sha256
                and wav_frames(audio_path) == cached["frames"] * FRAME_SAMPLES
                and cached.get("audio_sha256") == sha256(audio_path)):
            print(f"TH-{chapter} audio cache hit", flush=True)
            return cached
    if recordings is None and shutil.which("say") is None:
        raise RuntimeError("Install a local macOS say voice or supply --recordings.")
    pcm = bytearray(silence(0.12))
    timing = []
    clip_index = 0
    with TemporaryDirectory(prefix=f"th-{chapter}-") as temporary:
        for beat in script["beats"]:
            start_time = len(pcm) / 2 / SAMPLE_RATE
            cues = []
            for index, text in enumerate(beat["cues"], start=1):
                recording = recordings[clip_index] if recordings else None
                clip, first, last = spoken_clip(
                    text, Path(temporary), args.voice, args.rate, args.tempo, recording
                )
                prefix = len(pcm) // 2
                speech_start = (prefix + first) / SAMPLE_RATE
                speech_end = (prefix + last) / SAMPLE_RATE
                caption_start = speech_start - min(0.065, first / SAMPLE_RATE)
                caption_duration = max(1.0, len(text) / MAX_RATE, speech_end + 0.045 - caption_start)
                caption_end = caption_start + caption_duration
                if caption_duration > 6.0 or caption_end - speech_end > 0.20:
                    raise ValueError(
                        f"TH-{chapter} {beat['id']}: {caption_duration:.2f} s cue, "
                        f"{caption_end - speech_end:.2f} s offset. Edit phrase: {text}"
                    )
                cues.append(
                    {"start": round(caption_start, 6), "end": round(caption_end, 6),
                     "speech_start": round(speech_start, 6), "speech_end": round(speech_end, 6),
                     "text": text, "lines": wrap(text)}
                )
                pcm.extend(clip)
                gap = beat.get("gap", 0.08 if text.endswith((".", "!", "?")) else 0.025)
                gap += beat.get("pauses", {}).get(str(index), 0)
                pcm.extend(silence(max(gap, caption_end - len(pcm) / 2 / SAMPLE_RATE + 0.012)))
                clip_index += 1
            pcm.extend(silence(beat.get("hold", 0.3)))
            timing.append({
                "id": beat["id"], "start": round(start_time, 6),
                "end": round(len(pcm) / 2 / SAMPLE_RATE, 6), "cues": cues,
            })
    frames = math.ceil(len(pcm) / 2 / FRAME_SAMPLES)
    pcm.extend(bytes(2 * frames * FRAME_SAMPLES - len(pcm)))
    write_wave(audio_path, pcm)
    measured = probe(audio_path)["streams"][0]
    if measured["duration_ts"] != frames * FRAME_SAMPLES:
        raise ValueError(f"TH-{chapter} PCM and ffprobe durations disagree")
    stamp = {"title": script["title"], "chapter": chapter, "source": key,
             "narration_sha256": narration_sha256,
             "backend": "recording" if recordings else f"macOS say ({args.voice}, {args.rate} requested wpm; tempo {args.tempo:g})",
             "frames": frames, "duration": frames / FPS, "beats": timing,
             "audio_sha256": sha256(audio_path)}
    write_json(time_path, stamp)
    print(f"TH-{chapter} audio {frames / FPS:.2f} s ({clip_index} captions)", flush=True)
    return stamp


def manifest():
    ordered = read_json(ROOT / "chapters.json")
    if [item["id"] for item in ordered] != list(CHAPTERS):
        raise ValueError(f"Assembly manifest must contain TH-{CHAPTERS[0]} through TH-{CHAPTERS[-1]} in order.")
    if [item["scene"] for item in ordered] != [f"TH{chapter}" for chapter in CHAPTERS]:
        raise ValueError("Assembly manifest has an unexpected scene class.")
    return ordered


def timing(chapter):
    return read_json(BUILD / "timing" / f"{chapter}.json")


def raw_video(chapter, quality):
    return BUILD / "video" / quality / f"TH{chapter}.mp4"


def video_parameters(path):
    streams = [item for item in probe(path)["streams"] if item["codec_type"] == "video"]
    if len(streams) != 1:
        raise ValueError(f"Expected one video stream: {path}")
    return streams[0]


def mux(inputs, destination, filters, *, logs, chapter_meta=None):
    temporary = destination.with_suffix(".tmp.mp4")
    destination.parent.mkdir(parents=True, exist_ok=True)
    mapping = ["-map", "0:v:0", "-map", "1:a:0"]
    arguments = [*inputs]
    if chapter_meta:
        arguments.extend(["-i", chapter_meta])
        mapping.extend(["-map_metadata", "2", "-map_chapters", "2"])
    run(
        ["ffmpeg", "-nostdin", "-y", "-v", "warning", *arguments, *mapping,
         "-c:v", "copy", "-af", filters, "-c:a", "aac", "-b:a", "128k",
         "-movflags", "+faststart", temporary], log=logs
    )
    temporary.replace(destination)


def audio_filters(frames):
    length = frames * FRAME_SAMPLES
    return (
        "asetpts=N/SR/TB,loudnorm=I=-18:TP=-1.5:LRA=7,"
        f"aresample={SAMPLE_RATE},apad=whole_len={length},atrim=end_sample={length},"
        "asetpts=N/SR/TB"
    )


def render_source(chapter, quality):
    width, height = SIZES[quality]
    package = ROOT / "src" / "trial_heterogeneity"
    sources = [package / name for name in (*SHARED_PICTURE_FILES, *CHAPTER_PICTURE_FILES[chapter])]
    fonts = sorted((ROOT / "fonts").glob("*.ttf"))
    inputs = [*sources, *fonts, ROOT / "pyproject.toml", ROOT / "uv.lock", BUILD / "timing" / f"{chapter}.json"]
    return digest(inputs,
                  chapter, width, height, FPS, inspect.getsource(render_video), tool_version("ffmpeg"))


def verified_render_hash(video, source):
    """A cache hit requires both the current inputs and the exact completed picture."""
    try:
        stamp = read_json(video.with_suffix(".json"))
        if isinstance(stamp, dict) and stamp.get("source") == source and stamp.get("video_sha256"):
            actual = sha256(video)
            if actual == stamp["video_sha256"]:
                return actual
    except (FileNotFoundError, UnicodeDecodeError, json.JSONDecodeError):
        pass
    return None


def chapter_video_hashes(receipts, quality):
    hashes = {}
    for receipt in receipts:
        chapter = receipt["chapter"]
        checksum = verified_render_hash(raw_video(chapter, quality), render_source(chapter, quality))
        if checksum is None:
            raise ValueError(f"TH-{chapter}: {quality} picture is missing, stale or damaged. Render that chapter.")
        hashes[chapter] = checksum
    return hashes


def render_video(chapter, quality):
    receipt = timing(chapter)
    width, height = SIZES[quality]
    video = raw_video(chapter, quality)
    stamp = video.with_suffix(".json")
    scene_entry = ROOT / "src" / "trial_heterogeneity" / "scenes.py"
    key = render_source(chapter, quality)
    log = BUILD / "logs" / f"render-{quality}-{chapter}.log"
    if verified_render_hash(video, key):
        print(f"TH-{chapter} {quality} render cache hit", flush=True)
    else:
        video.parent.mkdir(parents=True, exist_ok=True)
        scratch = BUILD / "manim"
        scratch.mkdir(parents=True, exist_ok=True)
        with TemporaryDirectory(prefix=f"{quality}-{chapter}-", dir=scratch) as temporary:
            run(
                [sys.executable, "-m", "manim", "render", "--renderer", "cairo", "--format", "mp4",
                 "--progress_bar", "none", "--silent", "--disable_caching", "--media_dir", temporary,
                 "-r", f"{width},{height}", "--fps", FPS, "-o", f"TH{chapter}.mp4",
                 scene_entry, f"TH{chapter}"], log=log
            )
            rendered = list(Path(temporary).glob(f"videos/*/*/TH{chapter}.mp4"))
            if len(rendered) != 1:
                raise RuntimeError(f"Unable to locate rendered TH-{chapter} file. See {log}")
            original = rendered[0]
            info = video_parameters(original)
            expect = receipt["frames"]
            actual = int(info["nb_frames"])
            if abs(expect - actual) > 1:
                raise ValueError(
                    f"TH-{chapter}: scene emitted {actual} frames. Timing specifies {expect}. See {log}"
                )
            aligned = Path(temporary) / "aligned.mp4"
            if actual < expect:
                # Cairo static wait truncates any fractional frame at a segment boundary.
                run(
                    ["ffmpeg", "-nostdin", "-y", "-v", "warning", "-i", original,
                     "-vf", "tpad=stop_mode=clone:stop=1", "-frames:v", expect,
                     "-c:v", "libx264", "-pix_fmt", "yuv420p", "-preset", "veryfast",
                     "-crf", "19", aligned], log=log
                )
            elif actual > expect:
                run(
                    ["ffmpeg", "-nostdin", "-y", "-v", "warning", "-i", original,
                     "-frames:v", expect, "-c:v", "copy", aligned], log=log
                )
            else:
                aligned = original
            info = video_parameters(aligned)
            if (int(info["nb_frames"]), info["width"], info["height"], info["r_frame_rate"]) != (
                expect, width, height, f"{FPS}/1"
            ):
                raise ValueError(f"TH-{chapter} emitted unexpected format: {video}")
            checksum = sha256(aligned)
            aligned.replace(video)
        write_json(stamp, {"source": key, "manim_frames": actual, "frames": expect, "video_sha256": checksum})
        print(f"TH-{chapter} {quality} rendered ({expect} frames)", flush=True)
    if quality == "preview":
        destination = BUILD / "preview" / f"TH{chapter}.mp4"
        if not destination.is_file() or destination.stat().st_mtime < video.stat().st_mtime:
            mux(["-i", video, "-i", BUILD / "audio" / f"{chapter}.wav"],
                destination, audio_filters(receipt["frames"]), logs=log)
    return video


def cue_list(receipts):
    cursor = 0
    for receipt in receipts:
        for item in receipt["beats"]:
            for cue in item["cues"]:
                yield {
                    **cue,
                    "start": cursor / FPS + cue["start"],
                    "end": cursor / FPS + cue["end"],
                    "chapter": receipt["chapter"], "beat": item["id"],
                }
        cursor += receipt["frames"]


def timestamp(seconds, separator="."):
    millis = round(seconds * 1000)
    total_seconds, remainder = divmod(millis, 1000)
    hours, remainder_seconds = divmod(total_seconds, 3600)
    minutes, secs = divmod(remainder_seconds, 60)
    return f"{hours:02d}:{minutes:02d}:{secs:02d}{separator}{remainder:03d}"


def subtitle(cues, kind):
    separator = "," if kind == "srt" else "."
    chunks = ["WEBVTT\n"] if kind == "vtt" else []
    for index, cue in enumerate(cues, 1):
        # Quantize outward so the millisecond format cannot shorten a reading window.
        start = math.floor(cue["start"] * 1000 + 1e-7) / 1000
        end = math.ceil(cue["end"] * 1000 - 1e-7) / 1000
        header = f"{timestamp(start, separator)} --> {timestamp(end, separator)}"
        if kind == "srt":
            header = f"{index}\n{header}"
        chunks.append(header + "\n" + "\n".join(cue["lines"]) + "\n")
    return "\n".join(chunks)


def transcript_text(receipts):
    spoken = [f"# {TITLE}", ""]
    chapter_frames = 0
    for receipt in receipts:
        start = chapter_frames / FPS
        spoken.extend([f"## {timestamp(start)} · {receipt['title']}", ""])
        for beat in receipt["beats"]:
            spoken.extend([" ".join(cue["text"] for cue in beat["cues"]), ""])
        chapter_frames += receipt["frames"]
    return "\n".join(spoken)


def delivery_text(receipts, cues):
    rows = []
    chapter_frames = 0
    index = ["# Chapter index", "", "| Start | Duration | Chapter |", "|---|---:|---|"]
    metadata = [";FFMETADATA1", f"title={TITLE}"]
    for receipt in receipts:
        start = chapter_frames / FPS
        chapter_frames += receipt["frames"]
        title = receipt["title"]
        chapter = receipt["chapter"]
        rows.append({"chapter": chapter, "title": title, "start": start,
                     "end": chapter_frames / FPS, "duration": receipt["duration"]})
        index.append(f"| {timestamp(start)} | {receipt['duration']:.2f} s | TH-{chapter} · {title} |")
        metadata.extend(["", "[CHAPTER]", f"TIMEBASE=1/{FPS}", f"START={chapter_frames - receipt['frames']}",
                         f"END={chapter_frames}", f"title={metadata_value(title)}"])
    documents = {
        f"{NAME}.srt": subtitle(cues, "srt"),
        f"{NAME}.vtt": subtitle(cues, "vtt"),
        "transcript.md": transcript_text(receipts),
        "chapters.md": "\n".join(index) + "\n",
        "chapters.json": json.dumps(rows, ensure_ascii=False, indent=2) + "\n",
    }
    return documents, "\n".join(metadata) + "\n"


def metadata_value(text):
    return re.sub(r"([=;#\\])", r"\\\1", text)


def concat_entry(path):
    """Escape a local filename for ffconcat's quoting rules."""
    value = str(path).replace("'", "'\\''")
    return f"file '{value}'\n"


def caption_font():
    setting = os.environ.get("TH_CAPTION_FONT")
    font = Path(setting).expanduser().resolve() if setting else ROOT / "fonts" / "LiberationSans-Regular.ttf"
    if not font.is_file():
        raise RuntimeError(f"Caption font missing: {font}. Supply TH_CAPTION_FONT or restore the bundled font.")
    return font


def sha256(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def caption_tile(lines, size, font):
    from PIL import Image, ImageDraw

    image = Image.new("RGBA", size, (0, 0, 0, 0))
    if not lines:
        return image
    draw = ImageDraw.Draw(image)
    width, height = size
    step = round(font.size * 1.06)
    ink_height = max(index * step + draw.textbbox((0, 0), line, font=font, anchor="mt")[3]
                     for index, line in enumerate(lines))
    gutter = round(font.size * 0.46)
    padding = round(font.size * 0.20)
    # The tile occupies the lower 20%. Keep its visible backing above the 5% bottom margin.
    ink_bottom = height - round(height / 4) - padding
    top = ink_bottom - ink_height
    box_width = max(draw.textlength(line, font=font) for line in lines)
    if box_width + 2 * gutter > width * 0.90 or top < padding:
        raise ValueError(f"Caption exceeds safe area: {lines}")
    draw.rounded_rectangle(
        (width / 2 - box_width / 2 - gutter, top - padding,
         width / 2 + box_width / 2 + gutter, ink_bottom + padding),
        radius=round(font.size / 5), fill=(5, 10, 15, 237),
    )
    for index, line in enumerate(lines):
        draw.text(
            (width / 2, top + index * step), line, font=font, anchor="mt",
            fill=(249, 252, 255), stroke_width=1, stroke_fill=(7, 12, 16),
        )
    return image


def caption_frames(cue):
    return round(cue["start"] * FPS), round(cue["end"] * FPS)


def burn_captions(source, destination, cues, frames, size, log):
    from PIL import ImageFont

    width, height = size
    tile_height = round(height * 0.20 / 2) * 2
    font = ImageFont.truetype(str(caption_font()), round(height * 0.059))
    destination.parent.mkdir(parents=True, exist_ok=True)
    temporary_video = destination.with_suffix(".tmp.mp4")
    with TemporaryDirectory(prefix="th-caption-", dir=destination.parent) as temporary:
        directory = Path(temporary)
        blank = directory / "blank.png"
        caption_tile(None, (width, tile_height), font).save(blank)
        events = {0: blank, frames: blank}
        for index, cue in enumerate(cues):
            tile = directory / f"{index + 1:04d}.png"
            caption_tile(cue["lines"], (width, tile_height), font).save(tile)
            start, end = caption_frames(cue)
            events[end] = blank
            events[start] = tile
        concat = directory / "captions.ffconcat"
        entries = ["ffconcat version 1.0\n"]
        timestamps = sorted(events)
        for index, moment in enumerate(timestamps):
            entries.append(concat_entry(events[moment]))
            entries.append(f"option framerate {FPS}\n")
            if index < len(timestamps) - 1:
                entries.append(f"duration {(timestamps[index + 1] - moment) / FPS:.9f}\n")
        write_text(concat, "".join(entries))
        run(
            ["ffmpeg", "-nostdin", "-y", "-v", "warning", "-i", source,
             "-f", "concat", "-safe", "0", "-i", concat,
             "-filter_complex", f"[0:v][1:v]overlay=0:{height - tile_height}:eof_action=pass[v]",
             "-map", "[v]", "-map", "0:a:0", "-map_metadata", "0", "-map_chapters", "0",
             "-c:v", "libx264", "-preset", "veryfast", "-crf", "18", "-pix_fmt", "yuv420p",
             "-c:a", "copy", "-movflags", "+faststart", temporary_video], log=log,
        )
    temporary_video.replace(destination)


def assembly_timing():
    order = manifest()
    receipts = [timing(item["id"]) for item in order]
    if any((item["id"], item["title"]) != (receipt["chapter"], receipt["title"])
           for item, receipt in zip(order, receipts)):
        raise ValueError("The narration and ordered manifest chapter IDs and titles must match.")
    check_frame_timing(receipts)
    frames = sum(receipt["frames"] for receipt in receipts)
    return receipts, frames


def assemble(quality="final"):
    output = OUT if quality == "final" else BUILD / "preview"
    receipts, frames = assembly_timing()
    chapter_hashes = chapter_video_hashes(receipts, quality)
    cues = list(cue_list(receipts))
    documents, metadata = delivery_text(receipts, cues)
    log = BUILD / "logs" / f"assembly-{quality}.log"
    assembly = BUILD / "assembly"
    assembly.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix=f"{quality}-", dir=assembly) as temporary:
        scratch = Path(temporary)
        exports = scratch / "exports"
        chapter_meta = scratch / f"{output.name}-chapters.ffmeta"
        write_text(chapter_meta, metadata)
        for name, content in documents.items():
            write_text(exports / name, content)
        concat = scratch / "picture.ffconcat"
        write_text(concat, "ffconcat version 1.0\n" + "".join(
            concat_entry(raw_video(receipt["chapter"], quality))
            + f"duration {receipt['frames'] / FPS:.9f}\n" for receipt in receipts
        ))
        voice = scratch / "narration.ffconcat"
        voice_entries = ["ffconcat version 1.0\n"]
        for receipt in receipts:
            chapter = receipt["chapter"]
            path = BUILD / "audio" / f"{chapter}.wav"
            if (wav_frames(path) != receipt["frames"] * FRAME_SAMPLES
                    or sha256(path) != receipt["audio_sha256"]):
                raise ValueError(f"TH-{chapter} PCM changed after alignment.")
            voice_entries.append(concat_entry(path))
        write_text(voice, "".join(voice_entries))
        clean = exports / f"{NAME}.mp4"
        mux(["-f", "concat", "-safe", "0", "-i", concat,
             "-f", "concat", "-safe", "0", "-i", voice], clean,
            audio_filters(frames), logs=log, chapter_meta=chapter_meta)
        captioned = exports / f"{NAME}.captioned.mp4"
        burn_captions(clean, captioned, cues, frames, SIZES[quality], log)
        stamp = {
            "chapter_video_sha256": chapter_hashes,
            "editions_sha256": {path.name: sha256(path) for path in (clean, captioned)},
            "caption_font": {"name": caption_font().name, "sha256": sha256(caption_font())},
            "finalized_captions_sha256": sha256(exports / f"{NAME}.srt"),
        }
        output.mkdir(parents=True, exist_ok=True)
        for path in exports.iterdir():
            path.replace(output / path.name)
        chapter_meta.replace(assembly / chapter_meta.name)
        # Verification can accept this set only after both editions have been installed.
        write_json(assembly / f"{quality}.json", stamp)
    print(f"Narrated and captioned {quality} video assembled in {output}", flush=True)


def check_frame_timing(receipts):
    for receipt in receipts:
        chapter = receipt["chapter"]
        previous = 0
        if receipt["duration"] != receipt["frames"] / FPS:
            raise ValueError(f"TH-{chapter}: chapter timing is not frame-quantized.")
        script, narration_sha256 = narration(chapter)
        if receipt.get("narration_sha256") != narration_sha256:
            raise ValueError(f"TH-{chapter}: narration timing is stale. Render that chapter again.")
        if [beat["id"] for beat in script["beats"]] != [beat["id"] for beat in receipt["beats"]]:
            raise ValueError(f"TH-{chapter}: narration beat IDs differ from measured beats.")
        for authored, measured in zip(script["beats"], receipt["beats"]):
            if not previous <= measured["start"] < measured["end"] <= receipt["duration"] + 1e-6:
                raise ValueError(f"TH-{chapter}: invalid start/end for {measured['id']}")
            if authored["cues"] != [cue["text"] for cue in measured["cues"]]:
                raise ValueError(f"TH-{chapter}: caption text differs from narration.")
            previous = measured["start"]
            for cue in measured["cues"]:
                length = cue["end"] - cue["start"]
                safe_shape = len(cue["lines"]) <= MAX_LINES and max(map(len, cue["lines"])) <= MAX_LINE
                if not previous <= cue["start"] < cue["end"] <= measured["end"]:
                    raise ValueError(f"TH-{chapter}: cues overlap or fall outside the beat.")
                if not safe_shape or not 0.9999 <= length <= 6.0001 or len(cue["text"]) / length > 17.001:
                    raise ValueError(f"TH-{chapter}: caption bounds failed for {cue['text']!r}")
                if not (abs(cue["start"] - cue["speech_start"]) <= 0.20
                        and abs(cue["end"] - cue["speech_end"]) <= 0.20):
                    raise ValueError(f"TH-{chapter}: caption is out of sync with measured speech.")
                if " ".join(cue["lines"]) != cue["text"]:
                    raise ValueError(f"TH-{chapter}: caption wrapping changed the spoken text.")
                previous = cue["end"]
            hold = measured["end"] - measured["cues"][-1]["speech_end"]
            if hold + 1e-6 < authored.get("hold", 0.3):
                raise ValueError(f"TH-{chapter}: scheduled hold is shorter than authored.")
            previous = measured["end"]


def verify_media(path, receipts):
    metadata = probe(path)
    width, height = SIZES["final"]
    frames = sum(receipt["frames"] for receipt in receipts)
    audio = [stream for stream in metadata["streams"] if stream["codec_type"] == "audio"]
    videos = [stream for stream in metadata["streams"] if stream["codec_type"] == "video"]
    if len(audio) != 1 or len(videos) != 1:
        raise ValueError(f"Expected one video and one narration track in {path.name}")
    video = videos[0]
    if (video["codec_name"], video["width"], video["height"], video["r_frame_rate"],
            int(video["nb_frames"])) != ("h264", width, height, f"{FPS}/1", frames):
        raise ValueError(f"Unexpected final stream in {path.name}: {video}")
    if audio[0]["codec_name"] != "aac":
        raise ValueError(f"Expected AAC narration in {path.name}")
    actual_video = float(video["duration"])
    actual_audio = float(audio[0]["duration"])
    if max(abs(actual_video - actual_audio), abs(actual_video - frames / FPS)) > 1 / FPS + 0.0002:
        raise ValueError(f"Audio, video or expected duration differ by more than one frame in {path}")
    if any(abs(float(stream["start_time"])) > 1 / FPS for stream in [*videos, *audio]):
        raise ValueError(f"Unexpected initial media offset in {path.name}")
    if len(metadata["chapters"]) != len(receipts):
        raise ValueError(f"Missing chapter markers in {path.name}")
    cursor = 0
    for chapter, receipt in zip(metadata["chapters"], receipts):
        if abs(float(chapter["start_time"]) - cursor / FPS) > 0.0011:
            raise ValueError(f"Chapter start time drift in {path.name}")
        cursor += receipt["frames"]
        if abs(float(chapter["end_time"]) - cursor / FPS) > 0.0011:
            raise ValueError(f"Chapter end time drift in {path.name}")
        if chapter["tags"]["title"] != receipt["title"]:
            raise ValueError(f"Chapter metadata order failed in {path.name}")
    return metadata


def audio_alignment(path, receipts):
    """Compare both speech boundaries of every cue to the delivered AAC."""
    import numpy as np
    from scipy.signal import correlate

    final = np.frombuffer(
        run(["ffmpeg", "-v", "error", "-i", path, "-vn", "-f", "s16le",
             "-ac", "1", "-ar", SAMPLE_RATE, "-"], capture=True),
        dtype="<i2"
    )
    results = []
    cursor = 0
    allowance = round(0.18 * SAMPLE_RATE)
    snippet = round(0.24 * SAMPLE_RATE)
    for receipt in receipts:
        chapter = receipt["chapter"]
        cues = [cue for beat in receipt["beats"] for cue in beat["cues"]]
        with wave.open(str(BUILD / "audio" / f"{chapter}.wav"), "rb") as source:
            original = np.frombuffer(source.readframes(source.getnframes()), dtype="<i2")
        for index, cue in enumerate(cues, 1):
            check = {"chapter": chapter, "index": index, "text": cue["text"]}
            for key, speech_key, shift in (("start", "speech_start", 0), ("end", "speech_end", -snippet)):
                location = round(cue[speech_key] * SAMPLE_RATE) + shift
                reference = original[location:location + snippet].astype(float)
                reference -= reference.mean()
                left = max(0, cursor + location - allowance)
                right = min(len(final), cursor + location + snippet + allowance)
                area = final[left:right].astype(float)
                scores = correlate(area, reference, mode="valid", method="fft")
                sums = np.concatenate(([0], np.cumsum(area)))
                squares = np.concatenate(([0], np.cumsum(area * area)))
                centered_energy = squares[snippet:] - squares[:-snippet] - (
                    (sums[snippet:] - sums[:-snippet]) ** 2 / snippet
                )
                scores /= np.sqrt(np.maximum(centered_energy, 1) * (reference @ reference))
                peak = int(np.argmax(scores))
                similarity = scores[peak]
                shift_samples = left + peak - (cursor + location)
                boundary_error = cue[key] - cue[speech_key] - shift_samples / SAMPLE_RATE
                film_time = cursor / SAMPLE_RATE + cue[key]
                frame_error = boundary_error + round(film_time * FPS) / FPS - film_time
                check[f"{key}_offset_ms"] = round(boundary_error * 1000, 1)
                check[f"{key}_burned_offset_ms"] = round(frame_error * 1000, 1)
                check[f"{key}_correlation"] = round(float(similarity), 4)
                if not similarity >= 0.75 or max(abs(boundary_error), abs(frame_error)) > 0.2:
                    raise ValueError(f"Delivered audio alignment check failed: {check}")
            results.append(check)
        cursor += receipt["frames"] * FRAME_SAMPLES
    return results


def verify_picture_order(path, receipts):
    """Match two decoded picture frames per chapter to the standalone chapter renders."""
    import av

    def fingerprint(movie, time):
        stream = movie.streams.video[0]
        movie.seek(max(0, int((time - 0.03) / stream.time_base)), stream=stream)
        for frame in movie.decode(stream):
            if frame.time is None or frame.time < time - 0.002:
                continue
            if abs(frame.time - time) > 0.002:
                break
            pixels = frame.to_ndarray(format="yuv420p")
            return hashlib.sha256(pixels).hexdigest()
        raise ValueError(f"Cannot decode picture at expected timestamp {time:.3f}s")

    result = []
    cursor = 0
    with av.open(str(path)) as assembled:
        for receipt in receipts:
            chapter = receipt["chapter"]
            with av.open(str(raw_video(chapter, "final"))) as individual:
                frames = receipt["frames"]
                for frame in (frames // 4, frames * 3 // 4):
                    start, local = (cursor + frame) / FPS, frame / FPS
                    actual, expected = fingerprint(assembled, start), fingerprint(individual, local)
                    if actual != expected:
                        raise ValueError(f"Assembled picture differs from TH-{chapter} at {start:.3f}s")
                    result.append({"chapter": chapter, "time": start, "pixel_sha256": actual})
            cursor += receipt["frames"]
    return result


def measure_loudness(path, *seek):
    analysis = subprocess.run(
        ["ffmpeg", "-nostdin", "-hide_banner", *seek, "-i", str(path), "-vn", "-af",
         "loudnorm=print_format=json", "-f", "null", "-"], cwd=ROOT, check=True,
        stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, text=True,
    ).stderr
    levels = json.loads(analysis[analysis.rfind("{"): analysis.rfind("}") + 1])
    if not math.isfinite(float(levels["input_i"])) or float(levels["input_tp"]) >= 0:
        raise ValueError(f"Delivered narration clips or contains only silence: {levels}")
    return levels


def verify_burned_captions(clean, captioned, cues, frames, *, decode=False):
    """Compare actual caption pixels at every cue and blank-gap midpoint."""
    import numpy as np

    positions = {}
    cursor = 0
    for cue in cues:
        start, end = caption_frames(cue)
        if not cursor <= start < end <= frames:
            raise ValueError("Burned-in caption frame ranges overlap or exceed the film.")
        if cursor < start:
            positions[(cursor + start - 1) // 2] = False
        positions[(start + end - 1) // 2] = True
        cursor = end
    if cursor < frames:
        positions[(cursor + frames - 1) // 2] = False

    # Decode once per edition. On a full decode check, verify audio in the same pass.
    # Only selected frames go through the lower-fifth luma filter.
    width, height = 320, 180
    band = height // 5

    def expression(targets):
        # A flat sum of many comparisons exceeds FFmpeg's expression parser depth.
        if len(targets) == 1:
            return f"eq(n\\,{targets[0]})"
        midpoint = len(targets) // 2
        return f"({expression(targets[:midpoint])}+{expression(targets[midpoint:])})"

    if not positions:
        raise ValueError("No video frames to check for burned-in captions.")
    select = expression(tuple(positions))
    filters = f"select={select},scale={width}:{height}:flags=area,crop={width}:{band}:0:{height - band}"

    def bands(path):
        stage = "decode" if decode else "caption-pixels"
        log = BUILD / "logs" / f"{stage}-{path.name}.log"
        with TemporaryDirectory(prefix="th-pixel-check-") as temporary:
            samples = Path(temporary) / "samples.gray"
            audio = ["-map", "0:a:0", "-f", "null", "-"] if decode else []
            run(
                ["ffmpeg", "-nostdin", "-v", "error", "-xerror", "-i", path,
                 "-map", "0:v:0", "-vf", filters, "-fps_mode", "passthrough",
                 "-pix_fmt", "gray", "-f", "rawvideo", samples, *audio], log=log
            )
            pixels = np.fromfile(samples, dtype=np.uint8)
        if pixels.size != len(positions) * width * band:
            raise ValueError(f"{path.name}: missing picture samples for the caption checks.")
        return pixels.astype(np.int16).reshape(len(positions), width * band)

    # The captions add bright text, whereas re-encoding may slightly change the background.
    added = np.count_nonzero(bands(captioned) - bands(clean) > 55, axis=1)
    for (frame, expected), count in zip(positions.items(), added):
        if (count >= 12) != expected:
            problem = "no burned-in caption" if expected else "caption in a blank gap"
            raise ValueError(f"{captioned.name}: {problem} at {timestamp(frame / FPS)}.")
    return {"cue_midpoints": sum(positions.values()), "blank_gap_midpoints": len(positions) - sum(positions.values())}


def verify(*, decode=False):
    receipts, frames = assembly_timing()
    chapter_hashes = chapter_video_hashes(receipts, "final")
    metadata = read_json(BUILD / "assembly" / "final.json")
    if metadata.get("chapter_video_sha256") != chapter_hashes:
        raise ValueError("The assembled video does not match the current chapter renders. Reassemble the video.")
    cues = list(cue_list(receipts))
    documents, _ = delivery_text(receipts, cues)
    for name, expected in documents.items():
        path = OUT / name
        if not path.is_file() or path.read_text(encoding="utf-8") != expected:
            raise ValueError(f"{name} is missing or differs from the current narration, chapter order or timing.")
    if sha256(OUT / f"{NAME}.srt") != metadata.get("finalized_captions_sha256"):
        raise ValueError("Captions changed after burn-in. Reassemble the video.")
    for suffix in ("srt", "vtt"):
        path = OUT / f"{NAME}.{suffix}"
        if probe(path)["streams"][0]["codec_type"] != "subtitle":
            raise ValueError(f"ffprobe could not parse {path.name}")
    clean = OUT / f"{NAME}.mp4"
    captioned = OUT / f"{NAME}.captioned.mp4"
    editions = (clean, captioned)
    edition_hashes = metadata.get("editions_sha256")
    for path in editions:
        if not isinstance(edition_hashes, dict) or not path.is_file() or edition_hashes.get(path.name) != sha256(path):
            raise ValueError(f"{path.name} has no matching hash from the completed assembly. Reassemble the video.")
    info = {path.name: verify_media(path, receipts) for path in editions}
    caption_pixels = verify_burned_captions(clean, captioned, cues, frames, decode=decode)
    decoded = {path.name: "complete decode exit 0" for path in editions} if decode else {}
    audio_fingerprints = [
        run(["ffmpeg", "-v", "error", "-i", path, "-map", "0:a:0",
             "-c:a", "copy", "-f", "hash", "-"], capture=True)
        for path in (clean, captioned)
    ]
    if audio_fingerprints[0] != audio_fingerprints[1]:
        raise ValueError("Clean and captioned exports contain different AAC payloads.")
    timing_report = audio_alignment(clean, receipts)
    loudness = measure_loudness(clean) if decode else None
    chapter_levels = []
    if decode:
        start_frame = 0
        for receipt in receipts:
            levels = measure_loudness(clean, "-ss", f"{start_frame / FPS:.6f}", "-t", f"{receipt['duration']:.6f}")
            chapter_levels.append({"chapter": receipt["chapter"], "integrated_lufs": float(levels["input_i"]),
                                   "true_peak_dbtp": float(levels["input_tp"])})
            start_frame += receipt["frames"]
    spoken_words = sum(len(cue["text"].split()) for cue in cues)
    active_seconds = sum(cue["speech_end"] - cue["speech_start"] for cue in cues)
    report = {
        "duration": frames / FPS,
        "chapters": len(receipts), "cues": len(cues), "decoded": decoded,
        "chapter_video_sha256": chapter_hashes, "editions_sha256": edition_hashes,
        "spoken_words": spoken_words, "active_speech_wpm": round(60 * spoken_words / active_seconds, 1),
        "max_caption_characters_per_second": round(
            max(len(cue["text"]) / (cue["end"] - cue["start"]) for cue in cues), 2
        ),
        "captioned_and_clean_audio_fingerprint": audio_fingerprints[0].decode().strip(),
        "voice_settings": sorted({receipt["backend"] for receipt in receipts}),
        "caption_font": metadata["caption_font"],
        "sampled_caption_alignment": timing_report, "burned_caption_frame_checks": caption_pixels,
        "caption_duration_range_seconds": [
            round(bound(cue["end"] - cue["start"] for cue in cues), 3) for bound in (min, max)
        ],
        "loudness": loudness,
        "chapter_narration_levels": chapter_levels,
        "sampled_picture_order": verify_picture_order(clean, receipts),
        "python": sys.version.split()[0],
        "manim": run([sys.executable, "-m", "manim", "--version"], capture=True).decode().strip(),
        "ffmpeg": tool_version("ffmpeg"),
        "ffprobe": tool_version("ffprobe"),
        "media": info,
    }
    write_json(OUT / "verification.json", report)
    write_checksums()
    print(
        f"Verified {len(receipts)} chapters, {len(cues)} cues, "
        f"{len(timing_report)} AAC-to-caption alignments, "
        f"runtime {timestamp(report['duration'])}.",
        flush=True,
    )


def write_checksums():
    """Refresh the inventory after local review artifacts are added."""
    files = sorted(path for path in OUT.rglob("*") if path.is_file() and path.name != "SHA256SUMS")
    if not files:
        raise ValueError("No deliverables to checksum. Assemble the final video first.")
    checksums = [f"{sha256(path)}  {path.relative_to(OUT)}" for path in files]
    write_text(OUT / "SHA256SUMS", "\n".join(checksums) + "\n")


def audio_options(parser):
    parser.add_argument("--voice", default=os.environ.get("TH_VOICE", "Samantha"))
    parser.add_argument("--rate", type=int, default=137, help="Requested backend speech rate")
    parser.add_argument("--tempo", type=float, default=0.84,
                        help="Pitch-preserving correction for local speech pacing (default .84)")
    parser.add_argument("--jobs", type=int, default=2, help="Parallel chapters (default 2)")
    parser.add_argument("--recordings", type=Path, help="Directory of chapter/beat-id-NN.wav files")


def cli():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    commands.add_parser("list", help="Print the ordered scene manifest without rendering.")
    commands.add_parser("checksums", help="Refresh SHA256SUMS after adding local review artifacts.")
    aud = commands.add_parser("audio", help="Generate or ingest narration and create timing receipts.")
    ren = commands.add_parser("render", help="Build narration and render chapters at the requested quality.")
    for stage in (aud, ren):
        audio_options(stage)
        stage.add_argument("chapter", nargs="*", metavar="NN", help="Chapter numbers, or none for all")
    ren.add_argument("--quality", default="preview", choices=SIZES)
    join = commands.add_parser("assemble", help="Mux rendered chapters and create accessibility exports.")
    join.add_argument("--quality", default="final", choices=SIZES)
    full = commands.add_parser("build", help="Generate narration, render all chapters, assemble and verify.")
    audio_options(full)
    validation = commands.add_parser("verify", help="Verify assembled media and refresh checksums.")
    full.add_argument("--decode", action="store_true", help="Decode both complete exports for QA.")
    validation.add_argument("--decode", action="store_true", help="Decode both complete exports for QA.")
    args = parser.parse_args()
    if args.command == "list":
        for item in manifest():
            print(f"TH-{item['id']} · {item['scene']} · {item['title']}")
        return 0
    if args.command in {"audio", "render", "build"}:
        if args.jobs < 1:
            parser.error("--jobs must be positive.")
        if not 0.65 <= args.tempo <= 1.25:
            parser.error("--tempo must be between .65 and 1.25.")
        if not 80 <= args.rate <= 200:
            parser.error("--rate must be between 80 and 200 words per minute.")
        requested = getattr(args, "chapter", None) or CHAPTERS
        numbers = [str(chapter).removeprefix("TH-").zfill(2) for chapter in requested]
        if any(number not in CHAPTERS for number in numbers) or len(set(numbers)) != len(numbers):
            parser.error(f"Choose distinct chapter numbers from {CHAPTERS[0]} through {CHAPTERS[-1]}.")
        with ThreadPoolExecutor(max_workers=args.jobs) as pool:
            list(pool.map(lambda chapter: build_audio(chapter, args), numbers))
            if args.command != "audio":
                quality = getattr(args, "quality", "final")
                list(pool.map(lambda chapter: render_video(chapter, quality), numbers))
    if args.command in {"assemble", "build"}:
        assemble(getattr(args, "quality", "final"))
    if args.command in {"verify", "build"}:
        verify(decode=args.decode)
    if args.command == "checksums":
        write_checksums()
    return 0


if __name__ == "__main__":
    try:
        sys.exit(cli())
    except (RuntimeError, ValueError, OSError, subprocess.CalledProcessError) as error:
        print(f"Build failed: {error}", file=sys.stderr)
        sys.exit(1)
