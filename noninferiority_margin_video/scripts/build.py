#!/usr/bin/env python3
"""Build the local narrated Manim video from measured, sample-aligned cues.

The companion video builds use the same frame clock, measured speech cues,
and Pillow overlay so FFmpeg need not include libass. This runner keeps its
code and media inputs within this project.
"""

from __future__ import annotations

import argparse
from array import array
from concurrent.futures import ThreadPoolExecutor
from contextlib import contextmanager, nullcontext
from functools import cache, lru_cache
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
from tempfile import TemporaryDirectory, mkdtemp
from time import sleep
import wave


ROOT = Path(__file__).resolve().parents[1]
BUILD = Path(os.environ.get("NI_BUILD_DIR", ROOT / "build")).resolve()
FPS = 30
VIDEO_TIMESCALE = 90_000
SAMPLE_RATE = 48_000
FRAME_SAMPLES = SAMPLE_RATE // FPS
MAX_LINES = 2
MAX_LINE = 42
MAX_RATE = 17
SIZES = {"preview": (854, 480), "final": (1920, 1080)}
NAME = "noninferiority-margin"
TITLE = "Noninferiority: testing what matters"
OUT = BUILD / "deliverables"


def run(args, *, log=None, capture=False, input_data=None):
    args = [str(argument) for argument in args]
    if args[0] == "say":
        synthesize_speech(args, input_data)
        return None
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


def synthesize_speech(args, input_data):
    """Serialize macOS speech requests and retry empty or silent voice files."""
    import fcntl

    destination = Path(args[args.index("-o") + 1])
    chapter = destination.parent.name.removeprefix("ni-").split("-", 1)[0]
    phrase = input_data.decode("utf-8")
    log = BUILD / "logs" / f"audio-{chapter}.log"
    log.parent.mkdir(parents=True, exist_ok=True)
    failures = []
    with (BUILD / "say.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        for pause in (0, 0.20, 0.60):
            if pause:
                sleep(pause)
            try:
                destination.unlink(missing_ok=True)
                subprocess.run(args, cwd=ROOT, input=input_data, stderr=subprocess.PIPE,
                               timeout=20, check=True)
                with wave.open(str(destination), "rb") as source:
                    speech_bounds(source.readframes(source.getnframes()))
            except (EOFError, OSError, ValueError, wave.Error, subprocess.SubprocessError) as error:
                detail = (getattr(error, "stderr", None) or b"").decode("utf-8", errors="replace").strip()
                message = f"NI-{chapter} request {len(failures) + 1}, {phrase!r}: {error}"
                failures.append(f"{message} ({detail})" if detail else message)
                continue
            if failures:
                with log.open("a", encoding="utf-8") as transcript:
                    transcript.write("\n".join(failures) + "\nRecovered on retry.\n")
            return
    message = f"NI-{chapter}: local voice failed for {phrase!r} after {len(failures)} requests."
    try:
        with log.open("a", encoding="utf-8") as transcript:
            transcript.write("\n".join(failures + [message]) + "\n")
    except OSError:
        raise RuntimeError(f"{message} {failures[-1]}") from None
    raise RuntimeError(f"{message} See {log}.")


def probe(path, *, frames=False):
    flags = ["-count_frames"] if frames else []
    output = run(
        ["ffprobe", "-v", "error", *flags, "-show_format", "-show_streams",
         "-show_chapters", "-of", "json", path], capture=True
    )
    return json.loads(output)


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def manifest():
    ordered = read_json(ROOT / "chapters.json")
    if not isinstance(ordered, list) or not ordered:
        raise ValueError("The assembly manifest must contain at least one chapter.")
    seen = set()
    for item in ordered:
        chapter = item.get("id") if isinstance(item, dict) else None
        if not isinstance(chapter, str) or not re.fullmatch(r"[0-9]{2}", chapter) or chapter in seen:
            raise ValueError(f"Expected a unique two-digit chapter ID, got {chapter!r}.")
        if item.get("scene") != f"NI{chapter}" or not isinstance(item.get("title"), str) or not item["title"].strip():
            raise ValueError(f"NI-{chapter} needs a title and its matching scene class.")
        seen.add(chapter)
    return ordered


CHAPTERS = tuple(item["id"] for item in manifest())


def write_text(path, text):
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(path.suffix + ".tmp")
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
COMPOUND_UNIT = r"(?:percentage points?|standard errors?|death equivalents?)"
QUANTITY = re.compile(
    rf"(?<!\w)(?:(?:(?:minus|plus|negative|positive) )?"
    rf"(?:[+−-]?\d+(?:[.,]\d+)*|{NUMBER_WORD}(?: (?:hundred|thousand|million))?"
    rf"(?: point {NUMBER_WORD}(?: {NUMBER_WORD}){{0,5}}| and a half)?)"
    rf"(?: (?:{COMPOUND_UNIT}|percent|pp|days))?|{COMPOUND_UNIT})(?!\w)",
    flags=re.IGNORECASE,
)


def wrap(text):
    """Find a balanced break while keeping a signed number with its unit."""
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
        punctuation = left.endswith((",", ".", "?", "!"))
        score = abs(len(left) - len(right)) - (7 if punctuation else 0)
        candidates.append((score, left, right))
    if not candidates:
        raise ValueError(f"Caption needs an authored phrase break at {MAX_LINE} characters: {text}")
    _, left, right = min(candidates)
    return [left, right]


def narration(chapter):
    path = ROOT / "narration" / f"{chapter}.json"
    script = read_json(path)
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
    return script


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
    speech_seconds = (last - first) / SAMPLE_RATE
    target = 5.80 if speech_seconds > 5.88 else min(5.84, max(0.86, len(text) / MAX_RATE + 0.01))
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
    source = ROOT / "narration" / f"{chapter}.json"
    authored_hash = sha256(source)
    script = narration(chapter)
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
    key = digest([source, *(recordings or [])], script, algorithm, QUANTITY.pattern,
                 args.voice, args.rate, args.tempo, platform.release(), tool_version("ffmpeg"),
                 SAMPLE_RATE, FPS, MAX_LINE, MAX_RATE)
    if audio_path.is_file() and time_path.is_file():
        cached = read_json(time_path)
        if (cached.get("source") == key and cached.get("author_script_sha256") == authored_hash
                and wav_frames(audio_path) == cached["frames"] * FRAME_SAMPLES
                and cached.get("audio_sha256") == sha256(audio_path)):
            print(f"NI-{chapter} audio cache hit", flush=True)
            return cached
    if recordings is None and shutil.which("say") is None:
        raise RuntimeError("Install a local macOS say voice or supply --recordings.")
    pcm = bytearray(silence(0.12))
    timing = []
    clip_index = 0
    with TemporaryDirectory(prefix=f"ni-{chapter}-") as temporary:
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
                        f"NI-{chapter} {beat['id']}: {caption_duration:.2f} s cue, "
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
        raise ValueError(f"NI-{chapter} PCM and ffprobe durations disagree")
    stamp = {"title": script["title"], "chapter": chapter, "source": key, "author_script_sha256": authored_hash,
             "backend": "recording" if recordings else f"macOS say ({args.voice}, {args.rate} requested wpm; tempo {args.tempo:g})",
             "frames": frames, "duration": frames / FPS, "beats": timing,
             "audio_sha256": sha256(audio_path)}
    write_json(time_path, stamp)
    print(f"NI-{chapter} audio {frames / FPS:.2f} s ({clip_index} captions)", flush=True)
    return stamp


def timing(chapter):
    return read_json(BUILD / "timing" / f"{chapter}.json")


def raw_video(chapter, quality):
    return BUILD / "video" / quality / f"NI{chapter}.mp4"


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
    sources = sorted(path for path in (ROOT / "src").rglob("*") if path.suffix in {".py", ".json"})
    inputs = [*sources, ROOT / "pyproject.toml", ROOT / "uv.lock", BUILD / "timing" / f"{chapter}.json"]
    return digest(
        inputs, chapter, width, height, FPS, VIDEO_TIMESCALE, platform.release(), os.environ.get("NI_FONT", "Arial"),
        inspect.getsource(render_video), inspect.getsource(finish_picture), tool_version("ffmpeg"),
    )


def matching_picture(picture, source):
    stamp = picture.with_suffix(".json")
    if not picture.is_file() or not stamp.is_file():
        return None
    saved = read_json(stamp)
    if saved.get("source") != source:
        return None
    actual = sha256(picture)
    return actual if saved.get("picture_sha256") == actual else None


def finish_picture(source, destination, expected, size, log):
    """Put one chapter on the shared MP4 clock and publish the verified picture track."""
    info = video_parameters(source)
    actual = int(info["nb_frames"])
    if abs(expected - actual) > 1:
        raise ValueError(f"{source.name}: scene emitted {actual} frames. Timing specifies {expected}. See {log}")
    if (info["width"], info["height"]) != size or info["r_frame_rate"] != f"{FPS}/1":
        raise ValueError(f"{source.name}: unexpected picture dimensions or frame rate.")
    result = source
    if actual != expected or info["time_base"] != f"1/{VIDEO_TIMESCALE}":
        result = source.with_name("normalized.mp4")
        if actual == expected:
            codec = ["-c:v", "copy"]
        else:
            # H.264 packets can be reordered. Trim decoded pictures in presentation order.
            # One cloned frame supplies the last picture if a static Manim wait was short.
            codec = ["-vf", f"tpad=stop_mode=clone:stop=1,trim=end_frame={expected},setpts=N/({FPS}*TB)",
                     "-c:v", "libx264", "-pix_fmt", "yuv420p", "-preset", "veryfast", "-crf", "19"]
        run(["ffmpeg", "-nostdin", "-y", "-v", "warning", "-i", source, "-map", "0:v:0", *codec,
             "-video_track_timescale", VIDEO_TIMESCALE, result], log=log)
        info = video_parameters(result)
    expected_duration = expected * (VIDEO_TIMESCALE // FPS)
    if (int(info["nb_frames"]), info["time_base"], int(info["duration_ts"])) != (
        expected, f"1/{VIDEO_TIMESCALE}", expected_duration
    ):
        raise ValueError(f"{source.name}: normalized chapter is off the shared frame clock. See {log}")
    result.replace(destination)
    return actual


def render_video(chapter, quality, *, standalone=True):
    receipt = timing(chapter)
    width, height = SIZES[quality]
    video = raw_video(chapter, quality)
    stamp = video.with_suffix(".json")
    scene_entry = ROOT / "src" / "noninferiority_margin" / "scenes.py"
    key = render_source(chapter, quality)
    log = BUILD / "logs" / f"render-{quality}-{chapter}.log"
    if matching_picture(video, key):
        print(f"NI-{chapter} {quality} render cache hit", flush=True)
    else:
        video.parent.mkdir(parents=True, exist_ok=True)
        scratch = BUILD / "manim"
        scratch.mkdir(parents=True, exist_ok=True)
        with TemporaryDirectory(prefix=f"{quality}-{chapter}-", dir=scratch) as temporary:
            run(
                [sys.executable, "-m", "manim", "render", "--renderer", "cairo", "--format", "mp4",
                 "--progress_bar", "none", "--silent", "--disable_caching", "--media_dir", temporary,
                 "-r", f"{width},{height}", "--fps", FPS, "-o", f"NI{chapter}.mp4",
                 scene_entry, f"NI{chapter}"], log=log
            )
            rendered = list(Path(temporary).glob(f"videos/*/*/NI{chapter}.mp4"))
            if len(rendered) != 1:
                raise RuntimeError(f"Unable to locate rendered NI-{chapter} file. See {log}")
            expect = receipt["frames"]
            actual = finish_picture(rendered[0], video, expect, (width, height), log)
        write_json(stamp, {"source": key, "picture_sha256": sha256(video),
                           "manim_frames": actual, "frames": expect})
        print(f"NI-{chapter} {quality} rendered ({expect} frames)", flush=True)
    if quality == "preview" and standalone:
        destination = BUILD / "preview" / f"NI{chapter}.mp4"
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


def write_sidecars(receipts, cues, output, chapter_meta):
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
        index.append(f"| {timestamp(start)} | {receipt['duration']:.2f} s | NI-{chapter} · {title} |")
        metadata.extend(["", "[CHAPTER]", "TIMEBASE=1/30", f"START={chapter_frames - receipt['frames']}",
                         f"END={chapter_frames}", f"title={metadata_value(title)}"])
    for kind in ("srt", "vtt"):
        write_text(output / f"{NAME}.{kind}", subtitle(cues, kind))
    write_text(output / "transcript.md", transcript_text(receipts))
    write_text(output / "chapters.md", "\n".join(index) + "\n")
    write_json(output / "chapters.json", rows)
    write_text(chapter_meta, "\n".join(metadata) + "\n")


def metadata_value(text):
    return re.sub(r"([=;#\\])", r"\\\1", text)


def concat_entry(path):
    """Escape a local filename for ffconcat's quoting rules."""
    value = str(path).replace("'", "'\\''")
    return f"file '{value}'\n"


def caption_font():
    setting = os.environ.get("NI_CAPTION_FONT")
    paths = (
        Path("/System/Library/Fonts/Supplemental/Arial.ttf"),
        Path("/usr/share/fonts/truetype/liberation2/LiberationSans-Regular.ttf"),
        Path("/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf"),
    )
    if setting:
        font = Path(setting).expanduser().resolve()
        if not font.is_file():
            raise ValueError(f"NI_CAPTION_FONT does not exist: {font}")
        return font
    for font in paths:
        if font.is_file():
            return font
    raise RuntimeError("Set NI_CAPTION_FONT to a local sans-serif TrueType font.")


def sha256(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def caption_vertical_layout(lines, height, font):
    step = round(font.size * 1.06)
    ink_height = max(index * step + font.getbbox(line, anchor="mt")[3]
                     for index, line in enumerate(lines))
    # Keep the caption backing above the 5% bottom margin.
    bottom = height - round(height / 4) - round(font.size * 0.20)
    return bottom - ink_height, bottom, step


def caption_tile(lines, size, font):
    from PIL import Image, ImageDraw

    image = Image.new("RGBA", size, (0, 0, 0, 0))
    if not lines:
        return image
    draw = ImageDraw.Draw(image)
    width, height = size
    top, ink_bottom, step = caption_vertical_layout(lines, height, font)
    gutter = round(font.size * 0.46)
    padding = round(font.size * 0.20)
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


def caption_style(size):
    from PIL import ImageFont

    height = size[1]
    return round(height * 0.20 / 2) * 2, ImageFont.truetype(str(caption_font()), round(height * 0.059))


def caption_token_regions(lines, size, font):
    """Locate each word and each digit, sign and decimal mark in the rendered line."""
    width, height = size
    top, _, step = caption_vertical_layout(lines, height, font)
    regions = []
    for row, line in enumerate(lines):
        y = top + row * step
        rows = slice(y, y + font.getbbox(line, anchor="mt")[3] + 1)
        left = (width - font.getlength(line)) / 2
        for match in re.finditer(r"\S+", line):
            word = match.group()
            spans = [(match.start(), match.end(), repr(word))]
            if len(word) > 1 and any(char.isdecimal() for char in word):
                for index, char in enumerate(word, match.start()):
                    if char.isdecimal() or char in "+−±-.,":
                        spans.append((index, index + 1, f"{char!r} in {word!r}"))
            for start, end, name in spans:
                x1 = math.floor(left + font.getlength(line[:start]))
                x2 = math.ceil(left + font.getlength(line[:end]))
                regions.append((name, (rows, slice(max(0, x1), min(width, x2)))))
    return regions


def mismatched_centered_word(lines, expected, observed, font):
    """Identify the changed word when a different line width shifts its neighbors."""
    import numpy as np

    def word_masks(mask, count):
        columns = np.flatnonzero(mask.any(axis=0))
        if not count or len(columns) < count:
            return []
        # The widest blank runs delimit the words in each centered line.
        gaps = np.diff(columns)
        breaks = sorted(np.argsort(gaps)[-(count - 1):] + 1) if count > 1 else []
        return [mask[:, group[0]:group[-1] + 1] for group in np.split(columns, breaks)]

    top, _, step = caption_vertical_layout(lines, expected.shape[0], font)
    weakest, word = 1.0, None
    for row, line in enumerate(lines):
        words = line.split()
        y = top + row * step
        rows = slice(y, y + font.getbbox(line, anchor="mt")[3] + 1)
        targets = word_masks(expected[rows], len(words))
        printed = word_masks(observed[rows], len(words))
        for name, target, visible in zip(words, targets, printed):
            width = min(target.shape[1], visible.shape[1])
            both = np.count_nonzero(target[:, :width] & visible[:, :width])
            score = both / (np.count_nonzero(target) + np.count_nonzero(visible) - both)
            if score < weakest:
                weakest, word = score, repr(name)
    return weakest, word


def burn_captions(source, destination, cues, frames, size, log):
    width, height = size
    tile_height, font = caption_style(size)
    destination.parent.mkdir(parents=True, exist_ok=True)
    temporary_video = destination.with_suffix(".tmp.mp4")
    with TemporaryDirectory(prefix="ni-caption-", dir=destination.parent) as temporary:
        directory = Path(temporary)
        blank = directory / "blank.png"
        caption_tile(None, (width, tile_height), font).save(blank)
        events = {0: blank, frames: blank}
        for index, cue in enumerate(cues):
            tile = directory / f"{index + 1:04d}.png"
            caption_tile(cue["lines"], (width, tile_height), font).save(tile)
            start, end = round(cue["start"] * FPS), round(cue["end"] * FPS)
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


def verify_burned_captions(clean, captioned, cues, frames, size):
    """Identify decoded glyphs on both sides of each transition and at cue and gap midpoints."""
    import av
    import numpy as np

    tile_height, font = caption_style(size)
    samples = {}
    intervals = []
    blank_intervals = 0
    radius = math.ceil(0.35 * FPS)
    previous_end = 0
    for cue_index, cue in enumerate(cues):
        start, end = round(cue["start"] * FPS), round(cue["end"] * FPS)
        if not previous_end <= start < end <= frames:
            raise ValueError(f"Invalid burn-in frame boundaries for {cue['text']!r}.")
        lines = tuple(cue["lines"])
        intervals.append((start, end, lines))
        if previous_end < start:
            samples.setdefault((previous_end + start - 1) // 2, set())
            blank_intervals += 1
        samples.setdefault((start + end - 1) // 2, set()).add(cue_index)
        for boundary in (start, end):
            for number in range(max(0, boundary - radius - 1), min(frames, boundary + radius + 1)):
                samples.setdefault(number, set()).add(cue_index)
        previous_end = end
    if previous_end < frames:
        samples.setdefault((previous_end + frames - 1) // 2, set())
        blank_intervals += 1

    @lru_cache(maxsize=4)
    def reference(lines):
        tile_size = (size[0], tile_height)
        luminance = np.asarray(caption_tile(lines, tile_size, font).convert("L"))
        return luminance, luminance >= 175, caption_token_regions(lines, tile_size, font)

    count = 0
    states = {-1: None, frames: None}
    scores = {}
    local_scores = {}
    with av.open(str(clean)) as clean_movie, av.open(str(captioned)) as cc_movie:
        pairs = zip(clean_movie.decode(video=0), cc_movie.decode(video=0), strict=True)
        for number, (base, burned) in enumerate(pairs):
            for frame in (base, burned):
                if frame.time is None or abs(frame.time - number / FPS) > 0.002:
                    raise ValueError(f"Picture timestamp {frame.time} falls off the frame clock at frame {number}.")
            count += 1
            if number not in samples:
                continue
            original = base.to_ndarray(format="gray")[-tile_height:].astype(np.int16)
            rendered = burned.to_ndarray(format="gray")[-tile_height:]
            # Bright ink newly visible over the clean film, excluding ordinary codec noise.
            brightening = rendered - original
            ink = (rendered >= 175) & (brightening > 45)
            if not np.any(ink):
                states[number] = None
                continue
            best, candidate = -1.0, None
            for index in samples[number]:
                _, expected, _ = reference(intervals[index][2])
                overlap = np.count_nonzero(ink & expected) / np.count_nonzero(ink | expected)
                if overlap > best:
                    best, candidate = overlap, index
            strong_ink = (rendered >= 205) & (brightening > 45)
            if best < 0.80 and np.count_nonzero(ink) <= 12 and np.count_nonzero(strong_ink) <= 2:
                states[number] = None
                continue
            if candidate is None:
                raise ValueError(f"Burned caption differs at frame {number}: unexpected ink in a caption gap.")

            label = intervals[candidate][2]
            luminance, expected, regions = reference(label)
            weakest, token = 1.0, ""
            for name, area in regions:
                visible, target = ink[area], expected[area]
                union = np.count_nonzero(visible | target)
                local = np.count_nonzero(visible & target) / union if union else 0.0
                if local <= weakest:
                    weakest, token = local, name
            # Edges can change with H.264 compression. Check strong foreground
            # and background separately to catch added or erased marks even in
            # otherwise matching words or in the space outside their boxes.
            extra = strong_ink & (luminance < 125)
            missing = (luminance >= 205) & ((rendered < 125) | (brightening < 20))
            mismatch = extra | missing
            if best < 0.80 or weakest < 0.80 or np.count_nonzero(mismatch) > 2:
                if best < 0.80:
                    aligned, word = mismatched_centered_word(label, expected, ink, font)
                    if word and aligned < 0.80:
                        weakest, token = aligned, word
                elif weakest >= 0.80 and not any(np.any(mismatch[area]) for _, area in regions):
                    token = "ink outside the authored words"
                raise ValueError(f"Burned caption differs for cue {candidate + 1} at frame {number}, "
                                 f"near {token} (token overlap {weakest:.1%}, whole cue {best:.1%}).")
            states[number], scores[number], local_scores[number] = label, best, weakest
    if count != frames:
        raise ValueError(f"Incomplete caption verification: {count}/{frames} frames.")

    def transition(boundary, lines, entering):
        found = []
        for number in range(max(0, boundary - radius), min(frames, boundary + radius) + 1):
            before, after = states[number - 1] == lines, states[number] == lines
            if before != after and after == entering:
                found.append(number)
        if len(found) != 1:
            raise ValueError(f"Burned caption differs near frame {boundary}: expected one decoded transition "
                             f"for {' '.join(lines)!r}, found {found}.")
        return found[0]

    matches = []
    for index, (start, end, lines) in enumerate(intervals):
        midpoint = (start + end - 1) // 2
        if states[midpoint] != lines:
            raise ValueError(f"Burned caption differs for cue {index + 1} at frame {midpoint}: "
                             f"expected {' '.join(lines)!r}.")
        # Contiguous identical glyphs have no visible internal transition.
        same_before = index > 0 and intervals[index - 1][1:] == (start, lines)
        same_after = (index + 1 < len(intervals) and intervals[index + 1][0] == end
                      and intervals[index + 1][2] == lines)
        first = None if same_before else transition(start, lines, entering=True)
        stop = None if same_after else transition(end, lines, entering=False)
        if (first is not None and first != start) or (stop is not None and stop != end):
            raise ValueError(f"Burned caption differs for cue {index + 1}: decoded [{first}, {stop}), "
                             f"expected [{start}, {end}).")
        matches.append({"cue": index + 1, "frame": midpoint, "glyph_overlap": round(scores[midpoint], 4),
                        "minimum_token_overlap": round(local_scores[midpoint], 4),
                        "scheduled_start_frame": start, "scheduled_end_frame_exclusive": end,
                        "decoded_start_frame": first, "decoded_end_frame_exclusive": stop})

    # Check gaps and continuity as well, including visually identical adjacent cues.
    index = 0
    for number in sorted(samples):
        while index < len(intervals) and number >= intervals[index][1]:
            index += 1
        expected = intervals[index][2] if index < len(intervals) and number >= intervals[index][0] else None
        if states[number] != expected:
            raise ValueError(f"Burned caption differs at frame {number}.")
    return {"frames": count, "blank_intervals_checked": blank_intervals, "cues": matches}


def delivery_timings():
    order = manifest()
    receipts = [timing(item["id"]) for item in order]
    if any((item["id"], item["title"]) != (receipt["chapter"], receipt["title"])
           for item, receipt in zip(order, receipts, strict=True)):
        raise ValueError("The narration IDs and titles must match the ordered assembly manifest.")
    check_frame_timing(receipts)
    return receipts


def output_for(quality):
    return BUILD / ("deliverables" if quality == "final" else "preview")


@contextmanager
def delivery_lock(quality):
    """Serialize producers and verifiers of the same public package."""
    import fcntl

    lock_path = BUILD / "assembly" / f"{quality}.lock"
    lock_path.parent.mkdir(parents=True, exist_ok=True)
    with lock_path.open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        yield


def checked_renders(receipts, quality):
    """Bind the current source and exact standalone picture to each chapter."""
    renders = []
    for receipt in receipts:
        chapter = receipt["chapter"]
        picture = raw_video(chapter, quality)
        source = render_source(chapter, quality)
        picture_hash = matching_picture(picture, source)
        if not picture_hash:
            raise ValueError(f"NI-{chapter}: {quality} picture is missing or stale. Render it and reassemble.")
        renders.append({"chapter": chapter, "source": source, "picture_sha256": picture_hash})
    return renders


def check_narration_files(receipts):
    for receipt in receipts:
        chapter = receipt["chapter"]
        wav = BUILD / "audio" / f"{chapter}.wav"
        if wav_frames(wav) != receipt["frames"] * FRAME_SAMPLES or sha256(wav) != receipt["audio_sha256"]:
            raise ValueError(f"NI-{chapter} PCM changed after alignment.")


def check_assembly_inputs(receipts, quality, metadata):
    if "chapter_renders" not in metadata:
        raise ValueError("Legacy assembly receipt lacks chapter render signatures. Reassemble the video.")
    if checked_renders(receipts, quality) != metadata["chapter_renders"] or delivery_timings() != receipts:
        raise ValueError("Chapter inputs differ from the assembled edition. Reassemble the video.")
    check_narration_files(receipts)


def replace_link(path, target):
    """Rename a prepared relative symlink into place on the same filesystem."""
    value = os.path.relpath(target, path.parent)
    if path.is_symlink() and path.readlink() == Path(value):
        return
    with TemporaryDirectory(prefix=".ni-link-", dir=path.parent) as scratch:
        link = Path(scratch) / "link"
        link.symlink_to(value)
        os.replace(link, path)


@contextmanager
def staged_edition(quality):
    store = BUILD / "assembly" / quality
    store.mkdir(parents=True, exist_ok=True)
    edition = Path(mkdtemp(prefix="edition-", dir=store))
    try:
        yield edition
    finally:
        # A signal after cutover or a build root reached through an alias must not remove live files.
        if (store / "current").resolve() != edition.resolve():
            shutil.rmtree(edition)


def exchange_legacy_directory(directory, link):
    """Convert an existing nonempty public directory to a link without a visibility gap."""
    import ctypes

    libc = ctypes.CDLL(None, use_errno=True)
    left, right = os.fsencode(directory), os.fsencode(link)
    if sys.platform == "darwin" and hasattr(libc, "renamex_np"):
        # Darwin RENAME_SWAP and Linux RENAME_EXCHANGE both have flag value 2.
        status = libc.renamex_np(left, right, 2)
    elif hasattr(libc, "renameat2"):
        status = libc.renameat2(-100, left, -100, right, 2)  # AT_FDCWD
    else:
        raise OSError("This filesystem needs atomic directory exchange to migrate an existing delivery. "
                      "Use a fresh NI_BUILD_DIR for the new build.")
    if status:
        number = ctypes.get_errno()
        raise OSError(number, f"Cannot atomically migrate {directory}: {os.strerror(number)}")


def publish_edition(quality, edition):
    """Install stable public paths, then expose the entire prepared edition in one rename."""
    output = output_for(quality)
    store = edition.parent
    active = store / "current"
    public_files = active / "files"
    metadata_links = {
        BUILD / "assembly" / f"{quality}.json": "receipt.json",
        BUILD / "assembly" / f"{output.name}-chapters.ffmeta": "chapters.ffmeta",
    }
    if output.is_symlink():
        if output.readlink() != Path(os.path.relpath(public_files, output.parent)):
            raise ValueError(f"Unexpected delivery link at {output}. Select its build root with NI_BUILD_DIR.")
        for path, name in metadata_links.items():
            replace_link(path, active / name)
        replace_link(active, edition)
        return
    if output.exists() and not output.is_dir():
        raise ValueError(f"Expected a directory at {output}.")

    # The first switch also installs the public paths. Keep any legacy files accessible
    # during that change, and put all original paths back if setup or cutover fails.
    had_directory = output.is_dir()
    legacy = Path(mkdtemp(prefix="legacy-", dir=store))
    exchange_path = legacy / "files"
    installed = []
    try:
        for path, name in metadata_links.items():
            if path.is_dir():
                raise ValueError(f"Expected assembly metadata in a file at {path}.")
            if path.is_file():
                shutil.copy2(path, legacy / name)
        if had_directory:
            if any(path.is_symlink() for path in output.rglob("*")):
                # Relative links can change meaning when their parent directory moves.
                shutil.copytree(output, exchange_path)
                exchange_path = legacy / "original"
            exchange_path.symlink_to(os.path.relpath(public_files, output.parent))
            replace_link(active, legacy)
            exchange_legacy_directory(output, exchange_path)
        else:
            replace_link(output, public_files)
        for path, name in metadata_links.items():
            installed.append((path, name))
            replace_link(path, active / name)
        replace_link(active, edition)
    finally:
        if active.resolve() != edition.resolve():
            for path, name in reversed(installed):
                backup = legacy / name
                if backup.is_file():
                    os.replace(backup, path)
                else:
                    path.unlink(missing_ok=True)
            if had_directory and output.is_symlink():
                exchange_legacy_directory(output, exchange_path)
            elif not had_directory and output.is_symlink():
                output.unlink()
            if active.is_symlink() and active.resolve() == legacy.resolve():
                active.unlink()
            shutil.rmtree(legacy)
        elif not had_directory:
            shutil.rmtree(legacy)


def carry_delivery_extras(previous, candidate, quality):
    """Keep independent files and reuse picture-review evidence only for identical exports."""
    if not previous.is_dir():
        return
    primary = {path.name for path in candidate.iterdir()}
    same_delivery = all((previous / name).is_file() and sha256(previous / name) == sha256(candidate / name)
                        for name in primary)
    review_files = {"evidence", "verification.md", "contact-sheet.jpg", "chapter-cuts.jpg"}
    for path in previous.iterdir():
        if path.name in primary or path.name in {"verification.json", "SHA256SUMS"}:
            continue
        if quality == "preview":
            chapter_clip = re.fullmatch(r"NI([0-9]{2})\.mp4", path.name)
            if chapter_clip and chapter_clip[1] not in CHAPTERS:
                continue
        if path.name in review_files and not same_delivery:
            continue
        destination = candidate / path.name
        if path.is_dir():
            shutil.copytree(path, destination)
        else:
            shutil.copy2(path, destination)


def assemble(quality="final", *, verify_output=False, decode=False):
    with delivery_lock(quality):
        assemble_locked(quality, verify_output=verify_output, decode=decode)


def assemble_locked(quality, *, verify_output, decode, include_previews=False):
    receipts = delivery_timings()
    renders = checked_renders(receipts, quality)
    check_narration_files(receipts)
    with staged_edition(quality) as edition:
        files = edition / "files"
        chapter_meta = edition / "chapters.ffmeta"
        cues = list(cue_list(receipts))
        write_sidecars(receipts, cues, files, chapter_meta)
        frames = sum(receipt["frames"] for receipt in receipts)
        log = BUILD / "logs" / f"assembly-{quality}.log"
        clean = files / f"{NAME}.mp4"
        with TemporaryDirectory(prefix="ni-mux-", dir=edition) as temporary:
            concat = Path(temporary) / "picture.ffconcat"
            voice = Path(temporary) / "narration.ffconcat"
            write_text(concat, "ffconcat version 1.0\n" + "".join(
                concat_entry(raw_video(r["chapter"], quality)) + f"duration {r['frames'] / FPS:.9f}\n"
                for r in receipts
            ))
            write_text(voice, "ffconcat version 1.0\n" + "".join(
                concat_entry(BUILD / "audio" / f"{r['chapter']}.wav") for r in receipts
            ))
            mux(["-f", "concat", "-safe", "0", "-i", concat,
                 "-f", "concat", "-safe", "0", "-i", voice], clean,
                audio_filters(frames), logs=log, chapter_meta=chapter_meta)
        captioned = files / f"{NAME}.captioned.mp4"
        burn_captions(clean, captioned, cues, frames, SIZES[quality], log)
        if include_previews:
            for receipt in receipts:
                chapter = receipt["chapter"]
                mux(["-i", raw_video(chapter, quality), "-i", BUILD / "audio" / f"{chapter}.wav"],
                    files / f"NI{chapter}.mp4", audio_filters(receipt["frames"]), logs=log)
        metadata = {
            "chapter_renders": renders,
            "caption_font": {"name": caption_font().name, "sha256": sha256(caption_font())},
            "finalized_captions_sha256": sha256(files / f"{NAME}.srt"),
        }
        write_json(edition / "receipt.json", metadata)
        carry_delivery_extras(output_for(quality), files, quality)
        if verify_output:
            verify_files(files, quality, receipts, metadata, decode=decode)
        check_assembly_inputs(receipts, quality, metadata)
        publish_edition(quality, edition)
    print(f"Narrated and captioned {quality} video assembled in {output_for(quality)}", flush=True)


def check_frame_timing(receipts):
    for receipt in receipts:
        chapter = receipt["chapter"]
        if receipt.get("author_script_sha256") != sha256(ROOT / "narration" / f"{chapter}.json"):
            raise ValueError(f"NI-{chapter}: narration timing is stale. Rebuild audio and render this chapter.")
        previous = 0
        if receipt["duration"] != receipt["frames"] / FPS:
            raise ValueError(f"NI-{chapter}: chapter timing is not frame-quantized.")
        script = narration(chapter)
        if [beat["id"] for beat in script["beats"]] != [beat["id"] for beat in receipt["beats"]]:
            raise ValueError(f"NI-{chapter}: narration beat IDs differ from measured beats.")
        for authored, measured in zip(script["beats"], receipt["beats"]):
            if not previous <= measured["start"] < measured["end"] <= receipt["duration"] + 1e-6:
                raise ValueError(f"NI-{chapter}: invalid start/end for {measured['id']}")
            if authored["cues"] != [cue["text"] for cue in measured["cues"]]:
                raise ValueError(f"NI-{chapter}: caption text differs from narration.")
            previous = measured["start"]
            for cue in measured["cues"]:
                length = cue["end"] - cue["start"]
                safe_shape = len(cue["lines"]) <= MAX_LINES and max(map(len, cue["lines"])) <= MAX_LINE
                if not previous <= cue["start"] < cue["end"] <= measured["end"]:
                    raise ValueError(f"NI-{chapter}: cues overlap or fall outside the beat.")
                if not safe_shape or not 0.9999 <= length <= 6.0001 or len(cue["text"]) / length > MAX_RATE + 0.001:
                    raise ValueError(f"NI-{chapter}: caption bounds failed for {cue['text']!r}")
                if not (abs(cue["start"] - cue["speech_start"]) <= 0.20
                        and abs(cue["end"] - cue["speech_end"]) <= 0.20):
                    raise ValueError(f"NI-{chapter}: caption is out of sync with measured speech.")
                if " ".join(cue["lines"]) != cue["text"]:
                    raise ValueError(f"NI-{chapter}: caption wrapping changed the spoken text.")
                previous = cue["end"]
            hold = measured["end"] - measured["cues"][-1]["speech_end"]
            if hold + 1e-6 < authored.get("hold", 0.3):
                raise ValueError(f"NI-{chapter}: scheduled hold is shorter than authored.")
            previous = measured["end"]


def verify_media(path, receipts, quality):
    metadata = probe(path)
    width, height = SIZES[quality]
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


def audio_alignment(path, receipts, burned_cues):
    """Locate the whole waveform and both speech boundaries for every delivered cue."""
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

    def locate(reference, location):
        reference = reference.astype(float)
        reference -= reference.mean()
        length = len(reference)
        left = max(0, location - allowance)
        right = min(len(final), location + length + allowance)
        area = final[left:right].astype(float)
        energy = reference @ reference
        if energy == 0 or len(area) < length:
            raise ValueError(f"No matchable speech waveform at {location / SAMPLE_RATE:.3f}s.")
        scores = correlate(area, reference, mode="valid", method="fft")
        sums = np.concatenate(([0], np.cumsum(area)))
        squares = np.concatenate(([0], np.cumsum(area * area)))
        centered = squares[length:] - squares[:-length] - (sums[length:] - sums[:-length]) ** 2 / length
        scores /= np.sqrt(np.maximum(centered, 1) * energy)
        peak = int(np.argmax(scores))
        return left + peak - location, float(scores[peak])

    for receipt in receipts:
        chapter = receipt["chapter"]
        cues = [(beat["id"], cue) for beat in receipt["beats"] for cue in beat["cues"]]
        with wave.open(str(BUILD / "audio" / f"{chapter}.wav"), "rb") as source:
            original = np.frombuffer(source.readframes(source.getnframes()), dtype="<i2")
        for index, (beat, cue) in enumerate(cues, 1):
            burned = burned_cues[len(results)]
            first = round(cue["speech_start"] * SAMPLE_RATE)
            last = round(cue["speech_end"] * SAMPLE_RATE)
            shift, similarity = locate(original[first:last], cursor + first)
            check = {"chapter": chapter, "beat": beat, "index": index, "text": cue["text"],
                     "full_correlation": round(similarity, 4), "full_shift_ms": round(shift * 1000 / SAMPLE_RATE, 1)}
            if similarity < 0.75:
                raise ValueError(f"Delivered cue waveform differs from the narration: {check}")
            window = min(snippet, last - first)
            for key, boundary, location in (("start", first, first), ("end", last, last - window)):
                shift, similarity = locate(original[location:location + window], cursor + location)
                delivered = (cursor + boundary + shift) / SAMPLE_RATE
                caption = cursor / SAMPLE_RATE + cue[key]
                milliseconds = (math.floor(caption * 1000 + 1e-7) if key == "start"
                                else math.ceil(caption * 1000 - 1e-7))
                srt_error = milliseconds / 1000 - delivered
                frame_key = "decoded_start_frame" if key == "start" else "decoded_end_frame_exclusive"
                decoded_frame = burned[frame_key]
                burned_error = None if decoded_frame is None else decoded_frame / FPS - delivered
                check.update({f"{key}_correlation": round(similarity, 4),
                              f"delivered_{key}_s": round(delivered, 6),
                              f"{key}_offset_ms": round((caption - delivered) * 1000, 1),
                              f"srt_{key}_offset_ms": round(srt_error * 1000, 1),
                              f"burned_{key}_frame": decoded_frame,
                              f"burned_{key}_offset_ms": None if burned_error is None else round(burned_error * 1000, 1)})
                if similarity < 0.75 or abs(srt_error) > 0.2 or (burned_error is not None and abs(burned_error) > 0.2):
                    raise ValueError(f"Delivered audio alignment check failed: {check}")
            results.append(check)
        cursor += receipt["frames"] * FRAME_SAMPLES
    return results


def verify_picture_order(path, receipts, quality):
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
            with av.open(str(raw_video(chapter, quality))) as individual:
                frames = receipt["frames"]
                for frame in (frames // 4, frames * 3 // 4):
                    start, local = (cursor + frame) / FPS, frame / FPS
                    actual, expected = fingerprint(assembled, start), fingerprint(individual, local)
                    if actual != expected:
                        raise ValueError(f"Assembled picture differs from NI-{chapter} at {start:.3f}s")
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


def verify(quality="final", *, decode=False):
    with delivery_lock(quality):
        receipts = delivery_timings()
        receipt_path = BUILD / "assembly" / f"{quality}.json"
        if not receipt_path.is_file():
            raise ValueError(f"Missing {quality} assembly receipt. Reassemble the video.")
        metadata = read_json(receipt_path)
        check_assembly_inputs(receipts, quality, metadata)
        output = output_for(quality)
        with staged_edition(quality) as edition:
            files = edition / "files"
            shutil.copytree(output, files)
            shutil.copy2(receipt_path, edition / "receipt.json")
            shutil.copy2(BUILD / "assembly" / f"{output.name}-chapters.ffmeta", edition / "chapters.ffmeta")
            verify_files(files, quality, receipts, metadata, decode=decode)
            reports = ("verification.json", "SHA256SUMS")
            if any(not (output / name).is_file() or (output / name).read_bytes() != (files / name).read_bytes()
                   for name in reports):
                publish_edition(quality, edition)


def verify_files(output, quality, receipts, metadata, *, decode):
    check_assembly_inputs(receipts, quality, metadata)
    if sha256(output / f"{NAME}.srt") != metadata["finalized_captions_sha256"]:
        raise ValueError("Captions changed after burn-in. Reassemble the video.")
    cues = list(cue_list(receipts))
    for suffix in ("srt", "vtt"):
        path = output / f"{NAME}.{suffix}"
        if path.read_text(encoding="utf-8") != subtitle(cues, suffix):
            raise ValueError(f"{suffix.upper()} does not match source narration and timing.")
        if probe(path)["streams"][0]["codec_type"] != "subtitle":
            raise ValueError(f"ffprobe could not parse {path.name}")
    if (output / "transcript.md").read_text(encoding="utf-8") != transcript_text(receipts):
        raise ValueError("Transcript differs from the source narration.")
    decoded = {}
    info = {}
    clean = output / f"{NAME}.mp4"
    captioned = output / f"{NAME}.captioned.mp4"
    for path in (clean, captioned):
        info[path.name] = verify_media(path, receipts, quality)
        info[path.name]["format"]["filename"] = str(output_for(quality) / path.name)
        if decode:
            log = BUILD / "logs" / f"decode-{path.name}.log"
            run(
                ["ffmpeg", "-nostdin", "-v", "error", "-xerror", "-i", path,
                 "-map", "0:v:0", "-map", "0:a:0", "-f", "null", "-"], log=log
            )
            decoded[path.name] = "complete decode exit 0"
    audio_fingerprints = [
        run(["ffmpeg", "-v", "error", "-i", path, "-map", "0:a:0",
             "-c:a", "copy", "-f", "hash", "-"], capture=True)
        for path in (clean, captioned)
    ]
    if audio_fingerprints[0] != audio_fingerprints[1]:
        raise ValueError("Clean and captioned exports contain different AAC payloads.")
    if sha256(caption_font()) != metadata["caption_font"]["sha256"]:
        raise ValueError("Use the caption font recorded at assembly to verify the burned glyphs.")
    total_frames = sum(receipt["frames"] for receipt in receipts)
    burned_report = verify_burned_captions(clean, captioned, cues, total_frames, SIZES[quality])
    timing_report = audio_alignment(clean, receipts, burned_report["cues"])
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
    duration = sum(receipt["frames"] for receipt in receipts) / FPS
    report = {
        "duration": duration, "chapter_renders": metadata["chapter_renders"],
        "chapters": len(receipts), "cues": len(cues), "decoded": decoded,
        "spoken_words": spoken_words, "active_speech_wpm": round(60 * spoken_words / active_seconds, 1),
        "whole_film_wpm_with_pauses": round(60 * spoken_words / duration, 1),
        "max_caption_lines": max(len(cue["lines"]) for cue in cues),
        "max_caption_characters_per_line": max(len(line) for cue in cues for line in cue["lines"]),
        "max_caption_characters_per_second": round(
            max(len(cue["text"]) / (cue["end"] - cue["start"]) for cue in cues), 2
        ),
        "captioned_and_clean_audio_fingerprint": audio_fingerprints[0].decode().strip(),
        "voice_settings": sorted({receipt["backend"] for receipt in receipts}),
        "caption_font": metadata["caption_font"],
        "burned_caption_checks": burned_report,
        "all_cue_alignment": timing_report,
        "caption_duration_range_seconds": [
            round(bound(cue["end"] - cue["start"] for cue in cues), 3) for bound in (min, max)
        ],
        "loudness": loudness,
        "chapter_narration_levels": chapter_levels,
        "sampled_picture_order": verify_picture_order(clean, receipts, quality),
        "python": sys.version.split()[0],
        "manim": run([sys.executable, "-m", "manim", "--version"], capture=True).decode().strip(),
        "ffmpeg": tool_version("ffmpeg"),
        "ffprobe": tool_version("ffprobe"),
        "media": info,
    }
    check_assembly_inputs(receipts, quality, metadata)
    write_json(output / "verification.json", report)
    write_checksums(output, standalone_previews=quality == "preview")
    print(
        f"Verified {len(receipts)} chapters, {len(cues)} cues, "
        f"{len(timing_report)} AAC-to-caption alignments and {len(burned_report['cues'])} decoded caption checks, "
        f"runtime {timestamp(report['duration'])}.",
        flush=True,
    )


def write_checksums(output=OUT, *, standalone_previews=False):
    """Refresh the inventory after local review artifacts are added."""
    excluded = {"SHA256SUMS"}
    if standalone_previews:
        # Individual preview clips also have an independent render command.
        excluded.update(f"NI{chapter}.mp4" for chapter in CHAPTERS)
    files = sorted(path for path in output.rglob("*") if path.is_file()
                   and path.relative_to(output).as_posix() not in excluded)
    if not files:
        raise ValueError("No deliverables to checksum. Assemble the final video first.")
    checksums = [f"{sha256(path)}  {path.relative_to(output)}" for path in files]
    write_text(output / "SHA256SUMS", "\n".join(checksums) + "\n")


def audio_options(parser):
    parser.add_argument("--voice", default=os.environ.get("NI_VOICE", "Samantha"))
    parser.add_argument("--rate", type=int, default=137, help="Requested backend speech rate")
    parser.add_argument("--tempo", type=float, default=0.78,
                        help="Pitch-preserving correction for local speech pacing (default .78)")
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
    for stage in (full, validation):
        stage.add_argument("--quality", default="final", choices=SIZES)
    full.add_argument("--decode", action="store_true", help="Decode both complete exports for QA.")
    validation.add_argument("--decode", action="store_true", help="Decode both complete exports for QA.")
    args = parser.parse_args()
    if args.command == "list":
        for item in manifest():
            print(f"NI-{item['id']} · {item['scene']} · {item['title']}")
        return 0
    if args.command in {"audio", "render", "build"}:
        if args.jobs < 1:
            parser.error("--jobs must be positive.")
        if not 0.65 <= args.tempo <= 1.25:
            parser.error("--tempo must be between .65 and 1.25.")
        if not 80 <= args.rate <= 200:
            parser.error("--rate must be between 80 and 200 words per minute.")
        requested = getattr(args, "chapter", None) or CHAPTERS
        numbers = [str(chapter).removeprefix("NI-").zfill(2) for chapter in requested]
        if any(number not in CHAPTERS for number in numbers) or len(set(numbers)) != len(numbers):
            parser.error(f"Choose distinct chapter IDs from {', '.join(CHAPTERS)}.")
        quality = getattr(args, "quality", "final")
        with delivery_lock(quality) if args.command != "audio" else nullcontext():
            with ThreadPoolExecutor(max_workers=args.jobs) as pool:
                # Preview and final share the WAVs and timing receipts.
                with delivery_lock("audio"):
                    list(pool.map(lambda chapter: build_audio(chapter, args), numbers))
                if args.command != "audio":
                    list(pool.map(lambda chapter: render_video(chapter, quality,
                                  standalone=args.command == "render"), numbers))
            if args.command == "build":
                assemble_locked(quality, verify_output=True, decode=args.decode,
                                include_previews=quality == "preview")
    elif args.command == "assemble":
        assemble(args.quality)
    elif args.command == "verify":
        verify(args.quality, decode=args.decode)
    elif args.command == "checksums":
        with delivery_lock("final"):
            write_checksums(output_for("final"))
    return 0


if __name__ == "__main__":
    try:
        sys.exit(cli())
    except (RuntimeError, ValueError, OSError, subprocess.CalledProcessError) as error:
        print(f"Build failed: {error}", file=sys.stderr)
        sys.exit(1)
