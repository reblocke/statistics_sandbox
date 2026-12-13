# Conflicting trials or conflicting interpretations?

A five-chapter narrated Manim film for clinical trialists, running about five and a half minutes. Two hypothetical sepsis trials report different verdicts. How far apart are their estimates of the effect on 28-day mortality? The opening puts that question alongside its converse. The film then shows how much variation repeated trials would produce with one underlying effect, and asks what evidence would justify a clinical explanation.

## Build and inspect

Run these commands from this directory. The pinned Python environment uses Python 3.11 or 3.12, Manim Community, Cairo, Pango and FFmpeg with ffprobe, H.264 and AAC. On macOS the Homebrew dependencies are `uv python@3.11 cairo pango pkgconf ffmpeg`. On Debian-based Linux install Python, uv, `build-essential pkg-config libcairo2-dev libpango1.0-dev ffmpeg`. The plots and burned captions use the bundled Liberation Sans 2.00.1 fonts. The Regular and Bold files come from the `fontLiberation` 0.1.0 distribution under the SIL Open Font License 1.1. [Font license](fonts/LICENSE_LIBERATION)

| Task | Command |
| --- | --- |
| Install the pinned Python dependencies | `uv sync --locked --python 3.11` |
| Run the statistical tests with the standard library | `PYTHONPATH=src python3 -m unittest discover -s tests -p test_statistics.py -v` |
| Run all tests | `uv run --locked --offline python -m unittest discover -s tests -v` |
| Render the five narrated previews | `uv run --locked --offline python scripts/build.py render --quality preview` |
| Assemble the preview | `uv run --locked --offline python scripts/build.py assemble --quality preview` |
| Render, assemble, verify and fully decode both 1080p exports | `uv run --locked --offline python scripts/build.py build --jobs 2 --decode` |
| Check the existing exports | `uv run --locked --offline python scripts/build.py verify --decode` |
| Check text clearance at every marked reveal | `uv run --locked --offline python scripts/check_layout.py` |
| Make timecoded strips and scan every final frame | `uv run --locked --offline python scripts/review_frames.py --quality final --scan` |
| Refresh file hashes after review | `uv run --locked --offline python scripts/build.py checksums` |

The default narrator is the installed macOS Samantha voice. Rendering, assembly and verification run locally after dependencies and voice assets are installed. For recorded narration, pass `--recordings DIRECTORY` to `audio`, `render` or `build`. Supply one verbatim WAV per cue at `DIRECTORY/NN/beat-id-NN.wav`, with cue numbering starting at 01. The build measures speech again and checks that the resulting cut meets its timing and caption limits. Voice and platform versions can affect the runtime.

For offline speech recognition, run `python scripts/check_intelligibility.py PATH_TO_LOCAL_GGML_MODEL` in an environment with NumPy and pywhispercpp. The check reads the five chapter markers in the delivered MP4. Append a chapter ID such as `02` to check only that chapter. Use `--wav` to check available chapter recordings before assembly.

The render cache checks each chapter’s inputs and MP4 checksum. Assembly records those chapter checksums and the checksums of both completed editions. Standalone verification checks them against the current files and compares both chapter indexes with the narration timings. Run the full build command above to replace stale or damaged outputs.

## Source and outputs

- [Chapter order](chapters.json) and [narration](narration/) define the five chapters, cue text and holds. Measured speech drives the animation clock, subtitles and embedded chapter markers.
- [Numerical fixtures](src/trial_heterogeneity/fixtures.json) and [statistical functions](src/trial_heterogeneity/model.py) define the examples independently of Manim.
- `build/deliverables/` contains the clean and burned-caption MP4s, SRT, WebVTT, transcript, chapter index and verification files. Videos are local, ignored Git artifacts. `TH_BUILD_DIR` selects another output directory.
- `build/preview/` contains the narrated chapter previews. `build/video/final/` contains the standalone final picture tracks. `build/review/final/` contains the transition strips and frame index.
- The five chapters cover the ten original scene tickets. Both pairs of trial verdicts appear in the opening. Nearly two minutes go to the five-trial dispersion example and its simulated reference distribution. [Original specification](tickets/00-master.md) · [Verification report](QA.md)

## Statistical interpretation

Negative values mean lower mortality with assignment to treatment. All effects are treatment-minus-control risk differences in percentage points. The direct contrasts use independent trial estimates, so their variances add. The individual two-sided tests use unrounded values and a strict 0.05 threshold.

The repeated-trial example shows the first 16 estimator draws from a fixed normal model using seed `20261211`. The standard error measures the spread of repeated estimates. One study’s normal-theory 95% confidence interval extends 1.96 standard errors on either side of its estimate. With 80% power in each of two independent trials, the probability that exactly one rejects is 32%.

The two five-trial collections share a fitted mean, trial and pooled precision, and significance counts. To show how much dispersion this model predicts, the film generates 2,000 collections of five independent normal estimates at a true risk difference of −5 percentage points and a known trial SE of 2.5 points (seed `20261212`). Each collection gets its own fitted mean and contributes one Q value to a density histogram. The overlaid chi-square curve has four degrees of freedom. Its exact upper-tail areas at the two observed Q values are 52.49% and 0.00381%. A rare spread under this model warrants investigating the trials’ methods, precision and populations. Attributing it to a particular cause requires additional evidence.
