#!/usr/bin/env python3
"""Build the local narrated Manim video from measured, sample-aligned cues."""

from __future__ import annotations

import argparse
from array import array
from concurrent.futures import ThreadPoolExecutor
import hashlib
import inspect
import json
import math
import os
from pathlib import Path
import re
import shlex
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory
import wave

if __package__:
    from .release_files import build_lock, staged_delivery
else:
    from release_files import build_lock, staged_delivery

ROOT = Path(__file__).resolve().parents[1]
BUILD = Path(os.environ.get("CA_BUILD_DIR", ROOT / "build")).resolve()
FPS = 30
REQUIRED_CHAPTERS = 5
MIN_RUNTIME_SECONDS = 170
MAX_RUNTIME_SECONDS = 180
SAMPLE_RATE = 48_000
FRAME_SAMPLES = SAMPLE_RATE // FPS
MAX_LINES = 2
MAX_LINE = 42
MAX_RATE = 17
SIZES = {"preview": (854, 480), "final": (1920, 1080)}
NAME = "covariate-adjustment"
OUT = BUILD / "deliverables"
MOVIES = (f"{NAME}.mp4", f"{NAME}.captioned.mp4")
DELIVERY_FILES = (*MOVIES, f"{NAME}.srt", f"{NAME}.vtt",
                  "transcript.md", "chapters.md", "chapters.json")
COMPANIONS = ("COMPANION.md", "LEARNER-PILOT.md")
INPUTS = ".verification-inputs"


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
    r"(?:zero|one|two|three|four|five|six|seven|eight|nine|ten|eleven|twelve|"
    r"thirteen|fourteen|fifteen|sixteen|seventeen|eighteen|nineteen|twenty|"
    r"thirty|forty|fifty|sixty|seventy|eighty|ninety)(?:-[a-z]+)?"
)
COMPOUND_UNIT = r"(?:grams? per deciliter|percentage points?)"
QUANTITY = re.compile(
    rf"(?<!\w)(?:(?:(?:minus|plus|negative|positive) )?"
    rf"(?:[+−-]?\d+(?:[.,]\d+)*|{NUMBER_WORD}(?: (?:hundred|thousand|million))?"
    rf"(?: point {NUMBER_WORD}(?: {NUMBER_WORD}){{0,2}})?)"
    rf"(?: (?:{COMPOUND_UNIT}|g/dl|mmhg|percent|pp|patients|days))?|{COMPOUND_UNIT})(?!\w)",
    flags=re.IGNORECASE,
)


def wrap(text):
    """Keep quantities intact and prefer breaks outside statistical terms."""
    if len(text) <= MAX_LINE:
        return [text]
    protected = [group.span() for group in QUANTITY.finditer(text)]
    terms = [match.span() for match in re.finditer(r"\b(?:standard deviation|confidence interval)\b",
                                                   text, flags=re.IGNORECASE)]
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
        splits_term = any(start < len(left) < end for start, end in terms)
        candidates.append((splits_term, score, left, right))
    if not candidates:
        raise ValueError(f"Caption needs an authored phrase break at {MAX_LINE} characters: {text}")
    _, _, left, right = min(candidates)
    return [left, right]


def authored_texts(cue):
    """Return the spoken and displayed forms of an authored caption cue."""
    if isinstance(cue, str):
        spoken = caption = cue
    elif isinstance(cue, dict) and set(cue) == {"spoken", "caption"}:
        spoken, caption = cue["spoken"], cue["caption"]
    else:
        raise ValueError(f"Expected a cue string or one spoken/caption pair, got {cue!r}.")
    if any(not isinstance(text, str) or not text or text != " ".join(text.split()) for text in (spoken, caption)):
        raise ValueError(f"Empty cue or unintended whitespace: {cue!r}")
    return spoken, caption


def caption_text(measured):
    """Older receipts store a single verbatim string for speech and captions."""
    return measured.get("caption", measured["text"])


def narration(chapter, root=None):
    path = (ROOT if root is None else root) / "narration" / f"{chapter}.json"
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
        if not 0 <= beat.get("hold", 0.3) <= 12:
            raise ValueError(f"{path.name}: invalid hold for {beat['id']}")
        for cue in beat["cues"]:
            _, caption = authored_texts(cue)
            wrap(caption)
    return script


def wav_frames(path):
    with wave.open(str(path), "rb") as source:
        if (source.getnchannels(), source.getsampwidth(), source.getframerate()) != (
            1, 2, SAMPLE_RATE
        ):
            raise ValueError(f"Expected signed 16-bit mono {SAMPLE_RATE} Hz: {path}")
        return source.getnframes()


def file_sha256(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def audio_matches_receipt(path, receipt):
    """A cache key identifies the inputs. The digest identifies the generated WAV."""
    if not receipt.get("wav_sha256") or not isinstance(receipt.get("frames"), int):
        return False
    try:
        return (wav_frames(path) == receipt["frames"] * FRAME_SAMPLES
                and file_sha256(path) == receipt["wav_sha256"])
    except (EOFError, OSError, ValueError, wave.Error):
        return False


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


def spoken_clip(text, temporary, voice, rate, pace, recording, *, caption):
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
    target = min(5.84, max(0.86, len(caption) / MAX_RATE + 0.01))
    speech_seconds = (last - first) / SAMPLE_RATE
    if speech_seconds > 5.88 or speech_seconds < target - 0.14:
        desired = 5.84 if speech_seconds > 5.88 else target
        tempo = min(2.0, max(0.5, base_tempo * speech_seconds / desired))
        pcm = decode_pcm(source, tempo=tempo)
        first, last = speech_bounds(pcm)
    handle = round(0.06 * SAMPLE_RATE)
    sample_start, sample_end = max(0, first - handle), min(len(pcm) // 2, last + handle)
    clip = pcm[2 * sample_start: 2 * sample_end]
    return clip, first - sample_start, last - sample_start


def build_audio(chapter, args):
    script = narration(chapter)
    source = ROOT / "narration" / f"{chapter}.json"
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
        build_audio, decode_pcm, speech_bounds, spoken_clip, authored_texts
    ))
    key = digest([source, *(recordings or [])], algorithm,
                 args.voice, args.rate, args.tempo, os.uname().release, SAMPLE_RATE, FPS)
    try:
        cached = read_json(time_path)
    except (FileNotFoundError, json.JSONDecodeError):
        cached = {}
    if (isinstance(cached, dict) and cached.get("source") == key and cached.get("chapter") == chapter
            and audio_matches_receipt(audio_path, cached)):
        try:
            for beat in cached["beats"]:
                for cue in beat["cues"]:
                    cue["lines"] = wrap(caption_text(cue))
            check_frame_timing([cached])
        except (KeyError, TypeError, ValueError):
            pass  # Regenerate timing that no longer describes the authored speech or captions.
        else:
            if cached != read_json(time_path):
                write_json(time_path, cached)
            print(f"CA-{chapter} audio cache hit", flush=True)
            return cached
    if recordings is None and shutil.which("say") is None:
        raise RuntimeError("Install a local macOS say voice or supply --recordings.")
    pcm = bytearray(silence(0.12))
    timing = []
    clip_index = 0
    with TemporaryDirectory(prefix=f"ca-{chapter}-") as temporary:
        for beat in script["beats"]:
            start_time = len(pcm) / 2 / SAMPLE_RATE
            cues = []
            for authored in beat["cues"]:
                text, caption = authored_texts(authored)
                recording = recordings[clip_index] if recordings else None
                clip, first, last = spoken_clip(
                    text, Path(temporary), args.voice, args.rate, args.tempo, recording, caption=caption
                )
                prefix = len(pcm) // 2
                speech_start = (prefix + first) / SAMPLE_RATE
                speech_end = (prefix + last) / SAMPLE_RATE
                caption_start = speech_start - min(0.065, first / SAMPLE_RATE)
                caption_duration = max(1.0, len(caption) / MAX_RATE, speech_end + 0.045 - caption_start)
                caption_end = caption_start + caption_duration
                if caption_duration > 6.0 or caption_end - speech_end > 0.20:
                    raise ValueError(
                        f"CA-{chapter} {beat['id']}: {caption_duration:.2f} s cue, "
                        f"{caption_end - speech_end:.2f} s offset. Edit phrase: {text}"
                    )
                cues.append(
                    {"start": round(caption_start, 6), "end": round(caption_end, 6),
                     "speech_start": round(speech_start, 6), "speech_end": round(speech_end, 6),
                     "text": text, "lines": wrap(caption), **({"caption": caption} if text != caption else {})}
                )
                pcm.extend(clip)
                gap = 0.08 if text.endswith((".", "!", "?")) else 0.025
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
        raise ValueError(f"CA-{chapter} PCM and ffprobe durations disagree")
    stamp = {"title": script["title"], "chapter": chapter, "source": key, "wav_sha256": file_sha256(audio_path),
             "backend": "recording" if recordings else f"macOS say ({args.voice}, {args.rate} requested wpm; tempo {args.tempo:g})",
             "frames": frames, "duration": frames / FPS, "beats": timing}
    write_json(time_path, stamp)
    print(f"CA-{chapter} audio {frames / FPS:.2f} s ({clip_index} captions)", flush=True)
    return stamp


def manifest(root=None):
    ordered = read_json((ROOT if root is None else root) / "chapters.json")
    if not ordered:
        raise ValueError("The chapter manifest is empty.")
    for index, item in enumerate(ordered, 1):
        if (item["id"], item["scene"]) != (f"{index:02d}", f"CA{index:02d}") or not item["title"]:
            raise ValueError(f"Invalid chapter {index} in the assembly manifest: {item}")
    return ordered


CHAPTERS = tuple(item["id"] for item in manifest())


def timing(chapter, root=None):
    return read_json((BUILD if root is None else root) / "timing" / f"{chapter}.json")


def measured_chapters(root=None):
    receipts = []
    for item in manifest(root):
        receipt = timing(item["id"], root)
        if (receipt["chapter"], receipt["title"]) != (item["id"], item["title"]):
            raise ValueError(f"CA-{item['id']}: timing does not match the ordered chapter manifest.")
        receipts.append(receipt)
    return receipts


def raw_video(chapter, quality):
    return BUILD / "video" / quality / f"CA{chapter}.mp4"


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
    if chapter == "03":
        scene_group = "precision.py"
    elif chapter in {"01", "02"}:
        scene_group = "central.py"
    else:
        scene_group = "implications.py"
    package = ROOT / "src" / "covariate_adjustment"
    sources = [package / name for name in ("scenes.py", "statistics.py", "style.py", scene_group)]
    sources += sorted((ROOT / "data").glob("*.json"))
    return digest([*sources, ROOT / "uv.lock", BUILD / "timing" / f"{chapter}.json"],
                  chapter, width, height, FPS)


def render_marks(chapter, quality):
    return BUILD / "marks" / f"{chapter}-{SIZES[quality][1]}p.json"


def matches_sha256(path, expected):
    try:
        return isinstance(expected, str) and file_sha256(path) == expected
    except OSError:
        return False


def validated_render(chapter, quality):
    """Only a current source and both original output files constitute a cache hit."""
    video = raw_video(chapter, quality)
    try:
        stamp = read_json(video.with_suffix(".json"))
        frames = timing(chapter)["frames"]
        if (not isinstance(stamp, dict) or stamp.get("source") != render_source(chapter, quality)
            or type(stamp.get("frames")) is not int or stamp["frames"] != frames
            or type(stamp.get("manim_frames")) is not int or abs(stamp["manim_frames"] - frames) > 1):
            raise ValueError("missing or stale source/frame receipt")
        if not matches_sha256(video, stamp.get("video_sha256")):
            raise ValueError("picture digest missing or mismatched")
        if not matches_sha256(render_marks(chapter, quality), stamp.get("marks_sha256")):
            raise ValueError("reveal marks digest missing or mismatched")
    except (KeyError, OSError, TypeError, ValueError) as error:
        raise ValueError(
            f"CA-{chapter} {quality} cache is invalid ({error}). "
            f"Run: python scripts/build.py render --quality {quality} {chapter}"
        ) from error
    return stamp


def check_marks(marks, duration):
    if not isinstance(marks, list) or not marks:
        raise ValueError("Expected a nonempty list of render marks.")
    # NarratedScene writes mark times to the nearest millisecond.
    last_mark_time = round(duration, 3)
    for mark in marks:
        if (not isinstance(mark, dict) or not isinstance(mark.get("name"), str) or not mark["name"]
            or type(mark.get("time")) not in (int, float) or not 0 <= mark["time"] <= last_mark_time):
            raise ValueError(f"Invalid render mark for a {duration:g} s chapter: {mark!r}")


NO_RENDER_YET = object()


ARCHIVED_CUTS = {"signposted": 5, "intuition-first": 5, "six-chapter": 6, "6acde80": 7}


def archived_chapter_index(edition):
    return read_json(ROOT / "evidence" / edition / "chapters.json")


def archived_edition(receipts):
    """An older time allowance belongs only to its published chapter manifest."""
    actual = [(row.get("chapter"), row.get("title")) for row in receipts]
    for edition, count in ARCHIVED_CUTS.items():
        if count == len(receipts):
            expected = [(row["chapter"], row["title"]) for row in archived_chapter_index(edition)]
            if actual == expected:
                return edition
    return None


def opening_cue(opening, beat_id, cue_index):
    try:
        beat, = [beat for beat in opening["beats"] if beat["id"] == beat_id]
        cue = beat["cues"][cue_index]
        if not isinstance(cue, dict):
            raise ValueError("Invalid measured cue.")
        return cue
    except (IndexError, KeyError, TypeError, ValueError) as error:
        raise ValueError(f"CA-01 needs one {beat_id!r} beat with a measured cue at index {cue_index}.") from error


def opening_mark(marks, name):
    times = [mark["time"] for mark in marks if mark["name"] == name]
    if len(times) != 1:
        raise ValueError(f"Expected one CA-01 {name} render mark.")
    return times[0]


def opening_estimate_timing(opening, marks, *, beat_id, cue_index, mark_name, speech_limit, visual_limit):
    duration = opening["frames"] / FPS
    speech_end = opening_cue(opening, beat_id, cue_index).get("speech_end")
    if type(speech_end) not in (int, float) or not 0 <= speech_end <= duration:
        raise ValueError(f"Invalid CA-01 {beat_id} speech end: {speech_end!r}")
    if speech_end > speech_limit:
        raise ValueError(f"CA-01 {beat_id} speech finishes at {speech_end:.6f} s, after {speech_limit} s.")
    reveal = None
    if marks is not NO_RENDER_YET:
        reveal = opening_mark(marks, mark_name)
        if reveal > visual_limit:
            raise ValueError(f"CA-01 {mark_name} reveal settles at {reveal:.6f} s, after {visual_limit} s.")
    return {"speech_end_seconds": speech_end, "reveal_seconds": reveal}


RESIDUAL_SEQUENCE = (
    ("treated-recentered", "treated", 0),
    ("control-recentered", "control", 0),
    ("both-arms-recentered", "control", 0),
    ("residual-arm-means", "control", 1),
    ("adjusted-contrast", "adjusted", 0),
)

INTUITION_FIRST_OPENING = (
    ("observed-followup", "followup", 0),
    ("baseline-and-followup", "baseline", 0),
    *RESIDUAL_SEQUENCE,
)

SIGNPOSTED_OPENING = (
    ("observed-followup", "followup", 0),
    ("precision-purpose", "followup", 0),
    ("baseline-and-followup", "baseline", 0),
    ("covariate-adjustment-named", "distance", 1),
    *RESIDUAL_SEQUENCE,
)


OPENING_SEQUENCE = (
    ("equal-baseline-question", "balanced", 0),
    ("equal-baseline-means", "balanced", 0),
    ("observed-arm-means", "observed", 0),
    ("raw-plus-one", "observed", 0),
    ("prespecified-forecast", "forecast", 0),
    ("treated-residuals", "recenter", 0),
    ("control-residuals", "recenter", 1),
    ("both-arms-recentered", "recenter", 1),
    ("within-arm-spread-contracts", "spread", 0),
    ("unchanged-plus-one", "spread", 1),
)


def measured_opening(opening, marks, mapping, first_frame):
    duration = opening["frames"] / FPS
    sequence = {}
    previous_cue = None
    previous_end = 0
    for name, beat, i in mapping:
        cue = opening_cue(opening, beat, i)
        times = [cue.get(key) for key in ("speech_start", "speech_end", "start", "end")]
        if any(type(t) not in (float, int) or not 0 <= t <= duration for t in times):
            raise ValueError(f"CA-01 {name} has an invalid speech or caption time.")
        start, end, caption_start, caption_end = times
        if not caption_start <= start < end <= caption_end or ((beat, i) != previous_cue and start < previous_end):
            raise ValueError(f"CA-01 {name} is out of order in the measured narration.")
        previous_cue, previous_end = (beat, i), end
        reveal = None
        if marks is not NO_RENDER_YET:
            reveal = opening_mark(marks, name)
            if name in first_frame:
                if reveal != 0:
                    raise ValueError(f"CA-01 must show {name} at frame zero.")
            elif not caption_start - 1 / FPS <= reveal <= caption_end + 1 / FPS:
                raise ValueError(f"CA-01 {name} reveal at {reveal:.3f} s falls outside its narration cue.")
        sequence[name] = {"speech_start_seconds": start, "speech_end_seconds": end, "reveal_seconds": reveal}
    return sequence


def opening_recentering(opening, marks, *, archived=False):
    """Preserve the original five-chapter opening checks and report layout."""
    sequence = measured_opening(opening, marks, INTUITION_FIRST_OPENING if archived else SIGNPOSTED_OPENING,
                                {"observed-followup", "precision-purpose"})
    if sequence["adjusted-contrast"]["speech_end_seconds"] > 55:
        raise ValueError("CA-01 must finish speaking the adjusted contrast by 55 s.")
    if marks is not NO_RENDER_YET:
        _, baseline, treated, control, both, means, adjusted = (
            sequence[key]["reveal_seconds"] for key, _, _ in INTUITION_FIRST_OPENING
        )
        if baseline > 15 or adjusted > 55:
            raise ValueError("CA-01 needs both measurements by 15 s and the adjusted contrast by 55 s.")
        if not 0 < baseline < treated < control <= both < means < adjusted:
            raise ValueError("CA-01 must recenter both arms, show their residual means, then show the contrast.")
        if not archived and not baseline < sequence["covariate-adjustment-named"]["reveal_seconds"] < treated:
            raise ValueError("CA-01 must name covariate adjustment during the first patient’s comparison.")
        if both >= sequence["adjusted-contrast"]["speech_start_seconds"]:
            raise ValueError("CA-01 must recenter both arms before speaking the adjusted contrast.")
    return sequence


def equal_baseline_opening(opening, marks):
    sequence = measured_opening(opening, marks, OPENING_SEQUENCE, {"equal-baseline-question", "equal-baseline-means"})
    for name, limit in (("raw-plus-one", 12), ("unchanged-plus-one", 32)):
        event = sequence[name]
        if event["speech_end_seconds"] > limit or (marks is not NO_RENDER_YET and event["reveal_seconds"] > limit):
            raise ValueError(f"CA-01 must show and finish speaking {name} by {limit} s.")
    if marks is not NO_RENDER_YET:
        _, _, means, raw, forecast, treated, control, both, spread, adjusted = (
            sequence[name]["reveal_seconds"] for name, _, _ in OPENING_SEQUENCE
        )
        if not 0 < means <= raw < forecast < treated < control <= both < spread <= adjusted:
            raise ValueError("CA-01 must show the raw contrast, fixed forecast, both arms’ residuals, and unchanged contrast in order.")
    return sequence


def narration_pace(receipts):
    cues = [cue for receipt in receipts for beat in receipt["beats"] for cue in beat["cues"]]
    words = sum(len(cue["text"].split()) for cue in cues)
    active_seconds = sum(cue["speech_end"] - cue["speech_start"] for cue in cues)
    if active_seconds <= 0:
        raise ValueError("No measured speech in this edition.")
    return words, 60 * words / active_seconds


def check_editorial_timing(receipts, marks=NO_RENDER_YET):
    """Apply the installed edition's runtime, opening picture and narration deadlines."""
    if not receipts or not all(isinstance(receipt, dict) for receipt in receipts):
        raise ValueError("Expected chapter timing receipts.")
    if receipts[0].get("chapter") != "01":
        raise ValueError("The first timing receipt must be CA-01.")
    counts = [receipt.get("frames") for receipt in receipts]
    if any(type(count) is not int or count <= 0 for count in counts):
        raise ValueError("Expected a positive integer frame count for every chapter.")
    previous = archived_edition(receipts)
    limit = {"signposted": 300, "intuition-first": 300, "six-chapter": 405, "6acde80": 525}.get(previous, MAX_RUNTIME_SECONDS)
    frames = sum(counts)
    if frames > limit * FPS:
        raise ValueError(f"Film runs {frames / FPS:.3f} s, exceeding {limit // 60}:{limit % 60:02} ({limit} s).")
    if not previous and len(receipts) != REQUIRED_CHAPTERS:
        raise ValueError(f"The current cut requires {REQUIRED_CHAPTERS} chapters, found {len(receipts)}.")
    if previous is None and frames < MIN_RUNTIME_SECONDS * FPS:
        raise ValueError(f"The current cut runs {frames / FPS:.3f} s, below {MIN_RUNTIME_SECONDS} s.")
    if marks is not NO_RENDER_YET:
        check_marks(marks, counts[0] / FPS)
    if previous is None:
        sequence = equal_baseline_opening(receipts[0], marks)
        _, wpm = narration_pace(receipts)
        if not 205 <= wpm <= 225:
            raise ValueError(f"The current cut requires 205–225 active speech WPM, measured {wpm:.2f}.")
        return {"runtime_seconds": frames / FPS, "opening_sequence": sequence}
    if previous in ("signposted", "intuition-first"):
        return {"runtime_seconds": frames / FPS,
                "opening_sequence": opening_recentering(receipts[0], marks, archived=previous == "intuition-first")}
    if previous == "6acde80":
        result = opening_estimate_timing(receipts[0], marks, beat_id="correction", cue_index=1,
                                         mark_name="adjusted-estimate", speech_limit=30, visual_limit=30)
        return {"runtime_seconds": frames / FPS, "opening_speech_end_seconds": result["speech_end_seconds"],
                "opening_reveal_seconds": result["reveal_seconds"]}
    estimates = {
        name: opening_estimate_timing(receipts[0], marks, beat_id=beat, cue_index=-1,
                                      mark_name=f"opening-{name}", speech_limit=20, visual_limit=5)
        for name, beat in (("unadjusted", "opening-raw"), ("adjusted", "opening-adjusted"))
    }
    return {"runtime_seconds": frames / FPS,
            "opening_speech_end_seconds": max(row["speech_end_seconds"] for row in estimates.values()),
            "opening_reveal_seconds": (None if marks is NO_RENDER_YET else
                                       max(row["reveal_seconds"] for row in estimates.values())),
            "opening_estimates": estimates}


def render_video(chapter, quality):
    receipt = timing(chapter)
    width, height = SIZES[quality]
    video = raw_video(chapter, quality)
    stamp = video.with_suffix(".json")
    scene_entry = ROOT / "src" / "covariate_adjustment" / "scenes.py"
    log = BUILD / "logs" / f"render-{quality}-{chapter}.log"
    try:
        record = validated_render(chapter, quality)
    except ValueError:
        record = None
    if record is not None:
        print(f"CA-{chapter} {quality} render cache hit", flush=True)
    else:
        key = render_source(chapter, quality)
        video.parent.mkdir(parents=True, exist_ok=True)
        scratch = BUILD / "manim"
        scratch.mkdir(parents=True, exist_ok=True)
        with TemporaryDirectory(prefix=f"{quality}-{chapter}-", dir=scratch) as temporary:
            # Manim reads this chapter's clock and emits its marks in the same private build.
            work = Path(temporary)
            (work / "timing").mkdir()
            shutil.copyfile(BUILD / "timing" / f"{chapter}.json", work / "timing" / f"{chapter}.json")
            run(
                ["env", f"CA_BUILD_DIR={work}", sys.executable, "-m", "manim",
                 "render", "--renderer", "cairo", "--format", "mp4",
                 "--progress_bar", "none", "--disable_caching", "--media_dir", temporary,
                 "-r", f"{width},{height}", "--fps", FPS, "-o", f"CA{chapter}.mp4",
                 scene_entry, f"CA{chapter}"], log=log
            )
            rendered = list(work.glob(f"videos/*/*/CA{chapter}.mp4"))
            if len(rendered) != 1:
                raise RuntimeError(f"Unable to locate rendered CA-{chapter} file. See {log}")
            info = video_parameters(rendered[0])
            expect = receipt["frames"]
            actual = int(info["nb_frames"])
            if abs(expect - actual) > 1:
                raise ValueError(
                    f"CA-{chapter}: scene emitted {actual} frames. Timing specifies {expect}. See {log}"
                )
            candidate = work / "normalized.mp4"
            if actual < expect:
                # Cairo static wait truncates any fractional frame at a segment boundary.
                run(
                    ["ffmpeg", "-nostdin", "-y", "-v", "warning", "-i", rendered[0],
                     "-vf", "tpad=stop_mode=clone:stop=1", "-frames:v", expect,
                     "-c:v", "libx264", "-pix_fmt", "yuv420p", "-preset", "veryfast",
                     "-crf", "19", candidate], log=log
                )
            elif actual > expect:
                run(
                    ["ffmpeg", "-nostdin", "-y", "-v", "warning", "-i", rendered[0],
                     "-frames:v", expect, "-c:v", "copy", candidate], log=log
                )
            else:
                candidate = rendered[0]
            info = video_parameters(candidate)
            if (int(info["nb_frames"]), info["width"], info["height"], info["r_frame_rate"]) != (
                expect, width, height, f"{FPS}/1"
            ):
                raise ValueError(f"CA-{chapter} emitted unexpected format: {candidate}")
            marks = render_marks(chapter, quality)
            fresh_marks = work / "marks" / marks.name
            try:
                check_marks(read_json(fresh_marks), expect / FPS)
            except (OSError, ValueError) as error:
                raise ValueError(f"CA-{chapter} did not produce valid {quality} reveal marks: {error}") from error
            record = {"source": key, "manim_frames": actual, "frames": expect,
                      "video_sha256": file_sha256(candidate), "marks_sha256": file_sha256(fresh_marks)}
            marks.parent.mkdir(parents=True, exist_ok=True)
            candidate.replace(video)
            fresh_marks.replace(marks)
            write_json(stamp, record)
        print(f"CA-{chapter} {quality} rendered ({expect} frames)", flush=True)
    if quality == "preview":
        destination = BUILD / "preview" / f"CA{chapter}.mp4"
        if not matches_sha256(destination, record.get("preview_sha256")):
            mux(["-i", video, "-i", BUILD / "audio" / f"{chapter}.wav"],
                destination, audio_filters(receipt["frames"]), logs=log)
            record["preview_sha256"] = file_sha256(destination)
            write_json(stamp, record)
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
    spoken = ["# Why adjust for covariates in a randomized trial?", ""]
    chapter_frames = 0
    for receipt in receipts:
        start = chapter_frames / FPS
        spoken.extend([f"## {timestamp(start)} · {receipt['title']}", ""])
        for beat in receipt["beats"]:
            spoken.extend([" ".join(cue["text"] for cue in beat["cues"]), ""])
        chapter_frames += receipt["frames"]
    return "\n".join(spoken)


def chapter_indexes(receipts):
    rows = []
    chapter_frames = 0
    index = ["# Chapter index", "", "| Start | Duration | Chapter |", "|---|---:|---|"]
    metadata = [";FFMETADATA1", "title=Why adjust for covariates in a randomized trial?"]
    for receipt in receipts:
        start = chapter_frames / FPS
        chapter_frames += receipt["frames"]
        title = receipt["title"]
        chapter = receipt["chapter"]
        rows.append({"chapter": chapter, "title": title, "start": start,
                     "end": chapter_frames / FPS, "duration": receipt["duration"]})
        index.append(f"| {timestamp(start)} | {receipt['duration']:.2f} s | CA-{chapter} · {title} |")
        metadata.extend(["", "[CHAPTER]", "TIMEBASE=1/30", f"START={chapter_frames - receipt['frames']}",
                         f"END={chapter_frames}", f"title={metadata_value(title)}"])
    return rows, "\n".join(index) + "\n", "\n".join(metadata) + "\n"


def write_sidecars(output, receipts, cues, chapter_meta):
    rows, index, metadata = chapter_indexes(receipts)
    for kind in ("srt", "vtt"):
        write_text(output / f"{NAME}.{kind}", subtitle(cues, kind))
    write_text(output / "transcript.md", transcript_text(receipts))
    write_text(output / "chapters.md", index)
    write_json(output / "chapters.json", rows)
    write_text(chapter_meta, metadata)


def metadata_value(text):
    return re.sub(r"([=;#\\])", r"\\\1", text)


def concat_entry(path):
    """Escape a local filename for ffconcat's quoting rules."""
    value = str(path).replace("'", "'\\''")
    return f"file '{value}'\n"


def caption_font():
    setting = os.environ.get("CA_CAPTION_FONT")
    paths = (
        Path("/System/Library/Fonts/Supplemental/Arial.ttf"),
        Path("/usr/share/fonts/truetype/liberation2/LiberationSans-Regular.ttf"),
        Path("/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf"),
    )
    if setting:
        font = Path(setting).expanduser().resolve()
        if not font.is_file():
            raise ValueError(f"CA_CAPTION_FONT does not exist: {font}")
        return font
    for font in paths:
        if font.is_file():
            return font
    raise RuntimeError("Set CA_CAPTION_FONT to a local sans-serif TrueType font.")


def caption_tile(lines, size, font):
    from PIL import Image, ImageDraw

    image = Image.new("RGBA", size, (0, 0, 0, 0))
    if not lines:
        return image
    draw = ImageDraw.Draw(image)
    width, height = size
    cap_height = font.getbbox("H")[3] - font.getbbox("H")[1]
    step = round(font.size * 1.09)
    content_height = cap_height + step * (len(lines) - 1)
    bottom = height - round(height * 0.27)
    top = bottom - content_height
    box_width = max(draw.textlength(line, font=font) for line in lines)
    gutter = round(font.size * 0.46)
    if box_width + 2 * gutter > width * 0.90 or top - font.size * 0.22 < 0:
        raise ValueError(f"Caption exceeds safe area: {lines}")
    draw.rounded_rectangle(
        (width / 2 - box_width / 2 - gutter, top - font.size * 0.26,
         width / 2 + box_width / 2 + gutter, bottom + font.size * 0.35),
        radius=round(font.size / 5), fill=(5, 10, 15, 237),
    )
    for index, line in enumerate(lines):
        draw.text(
            (width / 2, top + index * step), line, font=font, anchor="mt",
            fill=(249, 252, 255), stroke_width=1, stroke_fill=(7, 12, 16),
        )
    return image


def burn_captions(source, destination, cues, frames, size, log):
    from PIL import ImageFont

    width, height = size
    tile_height = round(height * 0.193 / 2) * 2
    font = ImageFont.truetype(str(caption_font()), round(height * 0.059))
    destination.parent.mkdir(parents=True, exist_ok=True)
    temporary_video = destination.with_suffix(".tmp.mp4")
    with TemporaryDirectory(prefix="ca-caption-", dir=destination.parent) as temporary:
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


def retain_inputs(output, receipts):
    """Copy the exact references used for this delivery independently of mutable caches."""
    inputs = output / INPUTS
    for directory in ("audio", "timing", "narration", "marks", "renders"):
        (inputs / directory).mkdir(parents=True)
    shutil.copyfile(ROOT / "chapters.json", inputs / "chapters.json")
    for receipt in receipts:
        chapter = receipt["chapter"]
        stamp = validated_render(chapter, "final")
        wav = BUILD / "audio" / f"{chapter}.wav"
        if not audio_matches_receipt(wav, receipt):
            raise ValueError(f"CA-{chapter} PCM changed after alignment.")
        shutil.copyfile(wav, inputs / "audio" / wav.name)
        shutil.copyfile(BUILD / "timing" / f"{chapter}.json", inputs / "timing" / f"{chapter}.json")
        shutil.copyfile(ROOT / "narration" / f"{chapter}.json", inputs / "narration" / f"{chapter}.json")
        marks = render_marks(chapter, "final")
        shutil.copyfile(marks, inputs / "marks" / marks.name)
        write_json(inputs / "renders" / f"{chapter}.json", stamp)
    return inputs


def reference_hashes(inputs):
    return {p.relative_to(inputs).as_posix(): file_sha256(p) for p in sorted(inputs.rglob("*"))
            if p.is_file() and p != inputs / "hashes.json"}


def assemble_candidate(output, receipts, inputs):
    cues = list(cue_list(receipts))
    frames = sum(receipt["frames"] for receipt in receipts)
    log = BUILD / "logs" / "assembly.log"
    with TemporaryDirectory(prefix="ca-mux-", dir=output.parent) as temporary:
        scratch = Path(temporary)
        chapter_meta = scratch / "chapters.ffmeta"
        write_sidecars(output, receipts, cues, chapter_meta)
        concat = scratch / "picture.ffconcat"
        write_text(concat, "ffconcat version 1.0\n" + "".join(
            concat_entry(raw_video(receipt["chapter"], "final"))
            + f"duration {receipt['frames'] / FPS:.9f}\n" for receipt in receipts
        ))
        voice = scratch / "narration.ffconcat"
        write_text(voice, "ffconcat version 1.0\n" + "".join(
            concat_entry(inputs / "audio" / f"{receipt['chapter']}.wav") for receipt in receipts
        ))
        clean = output / f"{NAME}.mp4"
        mux(["-f", "concat", "-safe", "0", "-i", concat,
             "-f", "concat", "-safe", "0", "-i", voice], clean,
            audio_filters(frames), logs=log, chapter_meta=chapter_meta)
    captioned = output / f"{NAME}.captioned.mp4"
    burn_captions(clean, captioned, cues, frames, SIZES["final"], log)


def assemble(*, decode=False):
    receipts = measured_chapters()
    check_frame_timing(receipts)
    check_editorial_timing(receipts)
    managed = (*DELIVERY_FILES, *COMPANIONS, "verification.json", "SHA256SUMS", INPUTS)
    with staged_delivery(OUT, replacing=managed) as candidate:
        inputs = retain_inputs(candidate, receipts)
        opening_marks = render_marks("01", "final").name
        check_editorial_timing(receipts, read_json(inputs / "marks" / opening_marks))
        companion_hashes = {}
        if archived_edition(receipts) != "6acde80":
            for name in COMPANIONS:
                shutil.copyfile(ROOT / name, candidate / name)
                companion_hashes[name] = file_sha256(candidate / name)
        assemble_candidate(candidate, receipts, inputs)
        sealed = {
            "references": reference_hashes(inputs),
            "movies": {name: file_sha256(candidate / name) for name in MOVIES},
        }
        if companion_hashes:
            sealed["companions"] = companion_hashes
        write_json(inputs / "hashes.json", sealed)
        verify_candidate(candidate, decode=decode)
    print(f"Installed verified delivery in {OUT}", flush=True)


def check_frame_timing(receipts, root=None):
    for receipt in receipts:
        chapter = receipt["chapter"]
        previous = 0
        if receipt["duration"] != receipt["frames"] / FPS:
            raise ValueError(f"CA-{chapter}: chapter timing is not frame-quantized.")
        script = narration(chapter, root)
        if script["title"] != receipt["title"]:
            raise ValueError(f"CA-{chapter}: narration title differs from measured timing.")
        if [beat["id"] for beat in script["beats"]] != [beat["id"] for beat in receipt["beats"]]:
            raise ValueError(f"CA-{chapter}: narration beat IDs differ from measured beats.")
        for authored, measured in zip(script["beats"], receipt["beats"]):
            if not previous <= measured["start"] < measured["end"] <= receipt["duration"] + 1e-6:
                raise ValueError(f"CA-{chapter}: invalid start/end for {measured['id']}")
            if ([authored_texts(cue) for cue in authored["cues"]]
                    != [(cue["text"], caption_text(cue)) for cue in measured["cues"]]):
                raise ValueError(f"CA-{chapter}: spoken or caption text differs from the authored cue.")
            previous = measured["start"]
            for cue in measured["cues"]:
                length = cue["end"] - cue["start"]
                safe_shape = len(cue["lines"]) <= MAX_LINES and max(map(len, cue["lines"])) <= MAX_LINE
                if not previous <= cue["start"] < cue["end"] <= measured["end"]:
                    raise ValueError(f"CA-{chapter}: cues overlap or fall outside the beat.")
                if not safe_shape or not 0.9999 <= length <= 6.0001 or len(caption_text(cue)) / length > 17.001:
                    raise ValueError(f"CA-{chapter}: caption bounds failed for {cue['text']!r}")
                if not (abs(cue["start"] - cue["speech_start"]) <= 0.20
                        and abs(cue["end"] - cue["speech_end"]) <= 0.20):
                    raise ValueError(f"CA-{chapter}: caption is out of sync with measured speech.")
                if " ".join(cue["lines"]) != caption_text(cue):
                    raise ValueError(f"CA-{chapter}: caption wrapping changed the displayed text.")
                previous = cue["end"]
            hold = measured["end"] - measured["cues"][-1]["speech_end"]
            if hold + 1e-6 < authored.get("hold", 0.3):
                raise ValueError(f"CA-{chapter}: scheduled hold is shorter than authored.")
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


def audio_alignment(path, receipts, audio_directory):
    """Audit the first, middle and last caption of each chapter against delivered AAC."""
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
        with wave.open(str(audio_directory / f"{chapter}.wav"), "rb") as source:
            original = np.frombuffer(source.readframes(source.getnframes()), dtype="<i2")
        for index in sorted({0, len(cues) // 2, len(cues) - 1}):
            cue = cues[index]
            check = {"chapter": chapter, "index": index + 1, "text": cue["text"]}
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
                check[f"{key}_offset_ms"] = round(boundary_error * 1000, 1)
                check[f"{key}_correlation"] = round(float(similarity), 4)
                if not similarity >= 0.75 or abs(boundary_error) > 0.2:
                    raise ValueError(f"Delivered audio alignment check failed: {check}")
            results.append(check)
        cursor += receipt["frames"] * FRAME_SAMPLES
    return results


def verify_burned_captions(clean, captioned, cues, frames):
    from covariate_adjustment.media_scan import scan_video

    bounds = [(cue["start"], cue["end"]) for cue in cues]
    scan = scan_video(captioned, clean, cues=bounds, fps=FPS)
    if scan["frames_scanned"] != frames:
        raise ValueError(f"Decoded {scan['frames_scanned']} picture frames, expected {frames}.")
    for issue in ("possible_missing_captions", "possible_captions_outside_cues",
                  "possible_caption_intrusions", "possible_clean_content_in_caption_zone"):
        if scan[issue]:
            raise ValueError(f"Burned-caption check failed: {issue} at frame {scan[issue][0]}.")
    return {"frames_scanned": frames, "cues_checked": len(cues),
            "max_changed_pixels_above_caption_zone": scan["max_changed_pixels_above_caption_zone"]}


def verify_candidate(output, *, decode):
    for name in DELIVERY_FILES:
        path = output / name
        if not path.is_file() or path.stat().st_size == 0:
            raise ValueError(f"Missing or empty delivery file: {name}")
    inputs = output / INPUTS
    if not (inputs / "hashes.json").is_file():
        raise ValueError("Delivery lacks retained verification inputs. Run scripts/build.py build --decode.")
    sealed = read_json(inputs / "hashes.json")
    if not isinstance(sealed, dict) or reference_hashes(inputs) != sealed.get("references"):
        raise ValueError("Retained verification inputs differ from the assembled release.")
    receipts = measured_chapters(inputs)
    companions = {}
    if archived_edition(receipts) != "6acde80":
        for name in COMPANIONS:
            if not (output / name).is_file() or (output / name).stat().st_size == 0:
                raise ValueError(f"Missing or empty companion document: {name}")
            companions[name] = file_sha256(output / name)
        if companions != sealed.get("companions"):
            raise ValueError("Companion documents differ from the assembled release.")
    check_frame_timing(receipts, inputs)
    opening = inputs / "marks" / render_marks("01", "final").name
    if file_sha256(opening) != read_json(inputs / "renders" / "01.json")["marks_sha256"]:
        raise ValueError("The opening reveal marks differ from the final picture receipt.")
    editorial = check_editorial_timing(receipts, read_json(opening))
    rows, index, _ = chapter_indexes(receipts)
    if read_json(output / "chapters.json") != rows:
        raise ValueError("chapters.json differs from the measured chapter order or times.")
    if (output / "chapters.md").read_text(encoding="utf-8") != index:
        raise ValueError("chapters.md differs from the measured chapter order or times.")
    for receipt in receipts:
        chapter = receipt["chapter"]
        if not audio_matches_receipt(inputs / "audio" / f"{chapter}.wav", receipt):
            raise ValueError(f"CA-{chapter} PCM changed after alignment.")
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
        info[path.name] = verify_media(path, receipts)
        # The staging path expires after promotion. Keep the portable media name in the record.
        info[path.name]["format"]["filename"] = path.name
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
    frame_count = sum(receipt["frames"] for receipt in receipts)
    caption_check = verify_burned_captions(clean, captioned, cues, frame_count)
    timing_report = audio_alignment(clean, receipts, inputs / "audio")
    if decode:
        analysis = subprocess.run(
            ["ffmpeg", "-nostdin", "-hide_banner", "-i", str(clean), "-vn", "-af",
             "loudnorm=print_format=json", "-f", "null", "-"], cwd=ROOT, check=True,
            stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, text=True,
        ).stderr
        loudness = json.loads(analysis[analysis.rfind("{"): analysis.rfind("}") + 1])
        if not math.isfinite(float(loudness["input_i"])) or float(loudness["input_tp"]) >= 0:
            raise ValueError(f"Final WAV/AAC clipping or silence: {loudness}")
    else:
        loudness = None
    spoken_words, active_wpm = narration_pace(receipts)
    report = {
        "duration": frame_count / FPS,
        "editorial_timing": editorial,
        "verification_inputs_sha256": file_sha256(inputs / "hashes.json"),
        "chapters": len(receipts), "cues": len(cues), "decoded": decoded,
        "spoken_words": spoken_words, "active_speech_wpm": round(active_wpm, 1),
        "max_caption_characters_per_second": round(
            max(len(caption_text(cue)) / (cue["end"] - cue["start"]) for cue in cues), 2
        ),
        "captioned_and_clean_audio_fingerprint": audio_fingerprints[0].decode().strip(),
        "burned_caption_scan": caption_check,
        "voice_settings": sorted({receipt["backend"] for receipt in receipts}),
        "sampled_caption_alignment": timing_report,
        "loudness": loudness,
        "python": sys.version.split()[0],
        "manim": run([sys.executable, "-m", "manim", "--version"], capture=True).decode().strip(),
        "ffmpeg": run(["ffmpeg", "-version"], capture=True).decode().splitlines()[0],
        "ffprobe": run(["ffprobe", "-version"], capture=True).decode().splitlines()[0],
        "media": info,
    }
    hashes = {name: file_sha256(output / name) for name in DELIVERY_FILES}
    hashes.update(companions)
    if {name: hashes[name] for name in MOVIES} != sealed.get("movies"):
        raise ValueError("Movie fingerprints differ from the release bound to the verification inputs.")
    report_text = json.dumps(report, ensure_ascii=False, indent=2) + "\n"
    hashes["verification.json"] = hashlib.sha256(report_text.encode("utf-8")).hexdigest()
    write_text(output / "verification.json", report_text)
    write_text(output / "SHA256SUMS", "".join(f"{hashes[name]}  {name}\n" for name in sorted(hashes)))
    print(
        f"Verified {len(receipts)} chapters, {len(cues)} cues, "
        f"{len(timing_report)} sampled AAC-to-caption alignments, "
        f"runtime {timestamp(report['duration'])}.",
        flush=True,
    )


def verify(*, decode=False):
    with staged_delivery(OUT, replacing=("verification.json", "SHA256SUMS")) as candidate:
        verify_candidate(candidate, decode=decode)


def audio_options(parser):
    parser.add_argument("--voice", default=os.environ.get("CA_VOICE", "Samantha"))
    parser.add_argument("--rate", type=int, default=200, help="Requested backend speech rate (default 200 wpm)")
    parser.add_argument("--tempo", type=float, default=1.10,
                        help="Pitch-preserving correction for local speech pacing (default 1.10)")
    parser.add_argument("--jobs", type=int, default=2, help="Parallel chapters (default 2)")
    parser.add_argument("--recordings", type=Path, help="Directory of chapter/beat-id-NN.wav files")


def cli():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    commands.add_parser("list", help="Print the ordered scene manifest without rendering.")
    aud = commands.add_parser("audio", help="Generate or ingest narration and create timing receipts.")
    ren = commands.add_parser("render", help="Build narration and render chapters at the requested quality.")
    for stage in (aud, ren):
        audio_options(stage)
        stage.add_argument("chapter", nargs="*", metavar="NN", help="Chapter numbers, or none for all")
    ren.add_argument("--quality", default="preview", choices=SIZES)
    commands.add_parser("assemble", help="Mux rendered chapters and create accessibility exports.")
    full = commands.add_parser("build", help="Generate narration, render all chapters, assemble and verify.")
    audio_options(full)
    validation = commands.add_parser("verify", help="Verify assembled media and refresh checksums.")
    full.add_argument("--decode", action="store_true", help="Decode both complete exports for QA.")
    validation.add_argument("--decode", action="store_true", help="Decode both complete exports for QA.")
    args = parser.parse_args()
    if args.command == "list":
        for item in manifest():
            print(f"CA-{item['id']} · {item['scene']} · {item['title']}")
        return 0
    with build_lock(BUILD):
        run_command(args, parser)
    return 0


def run_command(args, parser):
    if args.command in {"audio", "render", "build"}:
        if args.jobs < 1:
            parser.error("--jobs must be positive.")
        if not 0.65 <= args.tempo <= 1.25:
            parser.error("--tempo must be between .65 and 1.25.")
        if not 80 <= args.rate <= 200:
            parser.error("--rate must be between 80 and 200 words per minute.")
        requested = getattr(args, "chapter", None) or CHAPTERS
        numbers = [str(chapter).removeprefix("CA-").zfill(2) for chapter in requested]
        if any(number not in CHAPTERS for number in numbers) or len(set(numbers)) != len(numbers):
            parser.error(f"Choose distinct chapter numbers from {CHAPTERS[0]} through {CHAPTERS[-1]}.")
        with ThreadPoolExecutor(max_workers=args.jobs) as pool:
            list(pool.map(lambda chapter: build_audio(chapter, args), numbers))
            if args.command == "build":
                check_editorial_timing(measured_chapters())
            if args.command != "audio":
                quality = getattr(args, "quality", "final")
                list(pool.map(lambda chapter: render_video(chapter, quality), numbers))
    if args.command in {"assemble", "build"}:
        assemble(decode=getattr(args, "decode", False))
    elif args.command == "verify":
        verify(decode=args.decode)


if __name__ == "__main__":
    try:
        sys.exit(cli())
    except (RuntimeError, ValueError, OSError, subprocess.CalledProcessError) as error:
        print(f"Build failed: {error}", file=sys.stderr)
        sys.exit(1)
