# Conflicting trials or conflicting interpretations?

A five-chapter narrated Manim film for clinical trialists, running **4:27.5**. Two hypothetical sepsis trials each estimate five fewer deaths by day 28 per 100 patients assigned to treatment. Only the more precise trial’s confidence interval excludes zero. In a second pair, both trials report nonsignificant results, yet nine percentage points separate their estimates. Which pair gives the journal club a difference worth investigating? Repeating trials with one fixed effect shows how much spread sampling alone can explain.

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
| Check text clearance at marked reveals and simultaneous fades | `uv run --locked --offline python scripts/check_layout.py` |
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
- The five chapters adapt the ten original tickets. Each two-trial example ends with its direct comparison. In the five-trial example the ruler comes from the highlighted trial’s own interval on the forest plot. The verification report maps these scenes to the original tickets. [Original specification](tickets/00-master.md) · [Verification report](QA.md)

## Statistical interpretation

Negative values mean lower mortality with assignment to treatment. All effects are treatment-minus-control risk differences in percentage points. The direct contrasts use independent trial estimates, so their variances add. The individual two-sided tests use unrounded values and a strict 0.05 threshold.

The repeated-trial example shows the first 16 estimator draws from a fixed normal model using seed `20261211`. The population, protocol, sample size and true effect stay fixed. Both rejection boundaries are visible. The first three estimates cross the benefit boundary and the fourth lands between the boundaries. At 80% power per independent trial, the model predicts one significant result in 32% of pairs. The first trial’s 95% interval extends 1.96 standard errors on either side of its estimate. This experiment has an SE of 1.78 percentage points.

The five-trial collections share a fitted mean of −5 percentage points, the same individual interval widths and identical significance counts. An interval supplies the new ruler of 2.5 points per standard error. When the first estimate reaches −11, its distance from the mean is 6 points, or 2.4 SE. The estimates then finish moving. The film generates 2,000 collections of five independent normal estimates with the same known sampling errors and one underlying effect (seed `20261212`). Each collection gets its own fitted mean and contributes one Q value to the histogram. The overlaid chi-square curve has four degrees of freedom. The exact fractions of the model distribution at or above the illustrated Q values are 52.49% and 0.00381%. Unusual spread gives reason to examine the studies’ methods, precision and populations. Attributing it to a particular cause requires additional evidence.
