# Noninferiority: testing what matters

A ten-chapter narrated film for clinicians and trialists. A fixed estimate, a change in untreated risk, and a change in feasible enrollment show why a valid test, historical efficacy, and feasible power answer different questions from the clinical decision to switch. The film then derives an illustrative switching threshold, considers a regulatory efficacy floor, and shows how to plan and report an estimation trial.

All examples are synthetic. The main effect is 1-year mortality with the new strategy minus mortality with the standard strategy, in percentage points. Positive values indicate higher mortality with the new strategy. The [master ticket](tickets/00-master.md) defines the scope and the [verification report](VERIFICATION.md) records the rendered evidence.

## Local build

Run from `noninferiority_margin_video/`. Use Python 3.11, uv, Cairo, Pango, pkg-config, and a build of FFmpeg with ffprobe, libx264, and AAC. On macOS the Homebrew formulae are `python@3.11 uv cairo pango pkgconf ffmpeg`. The film uses Arial through Pango and builds without LaTeX. Where necessary, point `NI_FONT` to a different installed sans-serif family and `NI_CAPTION_FONT` to its TrueType file. Review the raster again after a font change.

| Task | Command |
| --- | --- |
| Install the locked environment | `uv sync --locked --python 3.11` |
| Run pure calculation tests without Manim | `PYTHONPATH=src python3 -m unittest discover -s tests -p test_statistics.py -v` |
| Reproduce the independent base R oracles | `Rscript --vanilla tests/reference_oracles.R` |
| Run all calculation and media tests | `uv run --locked python -m unittest discover -s tests -v` |
| List the chapter order and scene classes | `uv run --locked python scripts/build.py list` |
| Synthesize narration and measure timing | `uv run --locked python scripts/build.py audio` |
| Preview a narrated chapter | `uv run --locked python scripts/build.py render --quality preview 03` |
| Preview all chapters individually | `uv run --locked python scripts/build.py render --quality preview` |
| Assemble an optional 480p whole-film preview | `uv run --locked python scripts/build.py build --quality preview` |
| Build the final film and decode both editions | `uv run --locked python scripts/build.py build --decode` |
| Reverify delivery and regenerate checksums | `uv run --locked python scripts/build.py verify --decode` |
| Check decoded CI and bar geometry | `uv run --locked python scripts/check_geometry.py` |
| Inspect the final sequence and scan each frame | `uv run --locked python scripts/review_frames.py --quality final --scan` |

The supplied narration uses the local macOS Samantha voice used in the companion films. To build with recorded speech, place one WAV per authored cue at `DIRECTORY/NN/beat-id-NN.wav` with each beat's cue numbering starting at 01. Pass `--recordings DIRECTORY` to `audio`, `render`, or `build`. Use `--jobs 1` if the render host benefits from serial execution. Build assets stay under `build/` unless `NI_BUILD_DIR` points elsewhere. After the prerequisites and voice are installed, all production stages run locally. The optional speech review script needs `pywhispercpp` and existing local Whisper model weights. Neither is a build dependency.

## Inputs and outputs

- `src/noninferiority_margin/fixtures.py` defines the opening observed result, exact hypothetical risks, and separate planning assumptions. `calculations.py` uses proportions for binomial variance and explicitly converts to percentage points. Graphics use the calculated values. The authored narration states the corresponding rounded values in spoken form.
- `chapters.json` sets the order. `narration/NN.json` contains the spoken phrases and question holds. The builder measures each phrase and uses the same sample clock for scene cues, chapter start times, captions and the transcript. Replacing speech triggers timing and render regeneration.
- `build/preview/` contains the individually narrated 480p chapters. `build/video/final/` contains ten 1080p picture tracks. The corresponding WAVs, frame-exact timing receipts, reveal timecodes, QA samples and production logs are under `build/audio/`, `build/timing/`, `build/marks/`, `build/review/` and `build/logs/`.
- `build/deliverables/` contains clean and captioned 1080p MP4s, SRT and VTT captions, transcript, chapter boundaries, contact sheet, verification JSON and SHA-256 checksums. Generated media is ignored by Git.

## Method notes

The opening estimate of +2 pp and its 95% interval of +0.5 to +3.5 pp are constructed at the estimator level under a normal model. A one-sided test at .025 uses a strict upper-limit comparison. In the synthetic historical worlds, the risks are exact and the 50% preservation rule is a comparison of point values. The clinical utility calculation uses stipulated additive preferences and counts each outcome once. When the toxicity gain is estimated, inference for net benefit must carry the joint uncertainty.

In the planning example, both anticipated risks are 10% and enrollment is balanced. The fixed variance proxy is .18. The half-width is an anticipated width under the normal approximation. When the anticipated true difference moves while the variance proxy stays fixed, the calculation illustrates how the distance to the margin affects power. In this model true loss at the margin gives power equal to alpha, and larger true losses give still lower power.

For the availability and replacement distinction, see [Tweed et al., BMJ 2024](https://doi.org/10.1136/bmj-2023-078000). For M1, M2, constancy, and assay sensitivity, see FDA's November 2016 guidance, sections II.C–D and III.B. [Non-Inferiority Clinical Trials to Establish Effectiveness](https://www.fda.gov/media/78504/download). The whole-interval interpretation follows the argument in [McCaskey and Rainey, 2015](https://www.carlislerainey.com/papers/meaningful.pdf).
