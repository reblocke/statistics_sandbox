# Conflicting trials or conflicting interpretations?

This ten-chapter Manim film follows synthetic sepsis trials that estimate the intention-to-treat difference in 28-day mortality risk, in percentage points. A negative estimate means lower mortality in the group assigned to treatment. The film compares trial estimates with one another and compares their spread with the estimation error expected under a common-effect model.

## Build the film

Run the commands from this directory. The project uses Python 3.11 or 3.12, uv, Manim Community with Cairo and Pango, and FFmpeg with ffprobe, libx264, and AAC. On macOS, the system dependencies are available through Homebrew as `uv python@3.11 cairo pango pkgconf ffmpeg`. On Debian-based Linux, install Python 3.11 or 3.12, `build-essential pkg-config libcairo2-dev libpango1.0-dev ffmpeg`, and uv. The bundled Liberation Sans typeface is licensed under the SIL Open Font License. Equations use Pango glyphs, so the build requires no LaTeX installation. [Font license](fonts/LICENSE_LIBERATION)

| Task | Command |
| --- | --- |
| Sync the pinned environment | `uv sync --locked --python 3.11` |
| Run the math tests without Manim | `PYTHONPATH=src python3 -m unittest discover -s tests -p test_statistics.py -v` |
| Run all tests | `uv run --locked python -m unittest discover -s tests -v` |
| Show the chapter order and scene names | `uv run --locked python scripts/build.py list` |
| Generate and measure narration | `uv run --locked python scripts/build.py audio` |
| Render a narrated chapter preview | `uv run --locked python scripts/build.py render --quality preview 08` |
| Render all narrated previews | `uv run --locked python scripts/build.py render --quality preview` |
| Assemble the full preview | `uv run --locked python scripts/build.py assemble --quality preview` |
| Render, assemble, verify, and decode both final editions | `uv run --locked --offline python scripts/build.py build --jobs 1 --decode` |
| Repeat the final media checks | `uv run --locked python scripts/build.py verify --decode` |
| Generate timecoded review strips and scan the rendered film for caption placement and flashes | `uv run --locked python scripts/review_frames.py --quality final --scan` |
| Include new review artifacts in the checksum list | `uv run --locked python scripts/build.py checksums` |

The built-in narrator uses the installed macOS Samantha voice. After installing the dependencies and voice assets, rendering and assembly run locally. On another platform or with a recorded voice, pass `--recordings DIRECTORY` to `audio`, `render`, or `build`. Supply one WAV per authored cue at `DIRECTORY/NN/beat-id-NN.wav`, where both numbered positions are zero-padded and the cue index starts at 01. Record each cue verbatim. The build measures the input and checks caption length, timing, and reading rate again. A change in voice, speed, or platform can change chapter durations.

The default output location is `build/`. Set `TH_BUILD_DIR` to use another local directory. Each chapter render depends on the source, fixture, font, lockfile, and measured narration. Preview and final outputs have separate caches.

## Source and exports

- `chapters.json` defines the chapter order. `narration/` contains the spoken cues and question holds. Measured audio drives the animation clock, caption files, and chapter offsets.
- `src/trial_heterogeneity/fixtures.json` supplies the canonical numerical examples. `model.py` computes the plotted quantities without Manim. The scene modules contain the visual transformations, and `style.py` supplies the shared geometry and typography.
- `build/deliverables/` contains both MP4 editions, the SRT and WebVTT captions, the transcript, chapter timestamps, verification data, the contact sheet, and SHA-256 checksums.
- `build/preview/` contains the standalone narrated previews. `build/video/final/` contains the standalone final picture tracks. The `build/timing/`, `build/marks/`, `build/logs/`, and `build/review/` directories retain evidence for local review.

## Statistical and production notes

The worked examples assume independent normal trial-level estimates with known sampling variances. The two-sided rule rejects for an unrounded p-value strictly less than 0.05. The direct contrast uses the difference of independent estimates, with variance equal to the sum of their variances. The repeated-trial example uses 500 estimator draws from a fixed normal model with seed `20261211`. The first 16 draws appear in order, without selection. The idealized probability tree uses 80% power at the specified true effect.

The five-trial collections are constructed to hold their estimated common effect, pooled and trial-level precision, and significance counts fixed. Their Cochran Q values use inverse-variance weights and a fitted common estimate. The chi-square reference assumes a common effect, comparable estimands, independent estimates, normality, and known sampling variances. Its upper-tail areas describe variation under those assumptions. Attribution to biology or trial methods is a separate scientific question.

The film shares the companion's dark layout, question holds, frame-aligned narration, and caption-safe area. It uses local copies of compatible production routines and its own environment. The diagnostic notebook examples inform the linked number-line transformations and controlled comparisons. The build uses no notebooks or patient data. [Implementation specification](tickets/00-master.md) · [Verification report](QA.md)
