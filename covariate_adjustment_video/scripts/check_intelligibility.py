#!/usr/bin/env python3
"""Optional independent speech check using a local, unprompted Whisper model."""

import argparse
from difflib import SequenceMatcher
import hashlib
from pathlib import Path
import re

import numpy as np

from build import BUILD, NAME, OUT, SAMPLE_RATE, CHAPTERS, write_json, run, timing


def words(text):
    return re.findall(r"[a-z0-9]+", text.lower().replace("’", "'"))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("model", type=Path, help="Path to local Whisper GGML weights")
    parser.add_argument("chapters", nargs="*", help="Chapter numbers, or all available")
    parser.add_argument("--wav", action="store_true", help="Check chapter WAVs before video assembly")
    parser.add_argument("--threads", type=int, default=2)
    args = parser.parse_args()
    try:
        from pywhispercpp.model import Model
    except ModuleNotFoundError:
        parser.error("Use a local environment with pywhispercpp installed for this optional audit.")
    if not args.model.is_file():
        parser.error("Supply a local model file. This script does not download assets.")
    if any(chapter not in CHAPTERS for chapter in args.chapters):
        parser.error(f"Use zero-padded chapter identifiers from {CHAPTERS[0]} to {CHAPTERS[-1]}.")
    available = [chapter for chapter in CHAPTERS if (BUILD / "timing" / f"{chapter}.json").is_file()]
    if not available:
        parser.error("Generate the narration timings before checking speech.")
    model = Model(
        str(args.model.resolve()), n_threads=args.threads, language="en", print_progress=False,
        print_realtime=False, print_timestamps=False, redirect_whispercpp_logs_to=None,
        context_params={"use_gpu": False},
    )
    report = []
    start = 0
    for chapter in available:
        receipt = timing(chapter)
        if not args.chapters or chapter in args.chapters:
            duration = f"{receipt['duration']:.6f}"
            if args.wav:
                source = BUILD / "audio" / f"{chapter}.wav"
                seek = []
            else:
                source = OUT / f"{NAME}.mp4"
                seek = ["-ss", f"{start / SAMPLE_RATE:.6f}", "-t", duration]
            samples = run(["ffmpeg", "-v", "error", *seek, "-i", source,
                           "-vn", "-ac", "1", "-ar", "16000", "-f", "f32le", "-"], capture=True)
            segments = [
                {"start": segment.t0 / 100, "end": segment.t1 / 100, "text": segment.text.strip()}
                for segment in model.transcribe(np.frombuffer(samples, dtype="<f4").copy())
            ]
            transcribed = " ".join(segment["text"] for segment in segments)
            authored = " ".join(cue["text"] for beat in receipt["beats"] for cue in beat["cues"])
            score = SequenceMatcher(None, words(authored), words(transcribed), autojunk=False).ratio()
            report.append({"chapter": chapter, "input": str(source.relative_to(BUILD)),
                           "segments": segments, "recognized": transcribed, "authored": authored,
                           "token_match_ratio": round(score, 4)})
            print(f"CA-{chapter} unprompted token match {score:.1%}", flush=True)
        start += round(receipt["duration"] * SAMPLE_RATE)
    with args.model.open("rb") as stream:
        checksum = hashlib.file_digest(stream, "sha256").hexdigest()
    fingerprint = None
    if not args.wav:
        fingerprint = run(["ffmpeg", "-v", "error", "-i", OUT / f"{NAME}.mp4",
                           "-map", "0:a:0", "-c:a", "copy", "-f", "hash", "-"],
                          capture=True).decode().strip()
    name = "asr-wav.json" if args.wav else "asr-delivered.json"
    output = BUILD / "review" / name
    write_json(output, {"model": args.model.name, "model_sha256": checksum,
                        "audio_fingerprint": fingerprint, "chapters": report})
    print(output)


if __name__ == "__main__":
    main()
