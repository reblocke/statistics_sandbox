# Why adjust for covariates in a randomized trial?

A narrated animation for clinical trialists. A four-patient hemoglobin example follows the same cohort through all six balanced assignments. Later chapters use separate synthetic examples to explain why prognosis can improve precision and why precision matters when a confidence interval includes zero. See the [verification report](VERIFICATION.md) for the rendered review and evidence.

## Build locally

Run these commands from `covariate_adjustment_video/`. The build uses Python 3.11, uv, Manim Community with Cairo and Pango, and FFmpeg with ffprobe, libx264 and AAC. Install the system dependencies before syncing the project. On macOS with Homebrew, the corresponding formulae are `uv python@3.11 cairo pango pkgconf ffmpeg`. Install Arial and STIX Two Text and make them visible to Pango on the render host. Pango typesets both labels and equations. For burned-in captions, set `CA_CAPTION_FONT` to an installed sans-serif TrueType font if the build cannot find its platform default.

| Task | Command |
| --- | --- |
| Install the locked project environment | `uv sync --locked --python 3.11` |
| Run statistical and production tests | `uv run --locked python -m unittest discover -s tests -v` |
| List chapters and scene classes | `uv run --locked python scripts/build.py list` |
| Generate and measure audio | `uv run --locked python scripts/build.py audio` |
| Preview chapter 04 with narration | `uv run --locked python scripts/build.py render --quality preview 04` |
| Preview all chapters with narration | `uv run --locked python scripts/build.py render --quality preview` |
| Render, assemble, validate and decode the final exports | `uv run --locked python scripts/build.py build --decode` |
| Recheck the final exports | `uv run --locked python scripts/build.py verify --decode` |
| Extract and scan the narrated previews for visual review | `uv run --locked python scripts/review_frames.py --quality preview --scan` |
| Extract and scan the captioned final for visual review | `uv run --locked python scripts/review_frames.py --quality final --scan` |

Generated assets and receipts default to `build/`. Set `CA_BUILD_DIR` to use a different local directory. The render and audio stages reuse validated cached assets when inputs and settings match. After dependencies and voice assets are installed, production uses local tools. The supplied narration uses the installed macOS Samantha voice. For recorded speech, pass `--recordings DIRECTORY` with one WAV per authored cue at `DIRECTORY/NN/beat-id-NN.wav`, where the cue index starts at 01. See `scripts/build.py <command> --help` for options. A native voice from a different OS release can change cue timing, so use the regenerated alignment receipts when rebuilding visuals.

For optional speech recognition, run `python scripts/check_intelligibility.py /path/to/local-model.bin` in a separate environment with `pywhispercpp==1.5.1`. The recognition receipt records the local model checksum, the delivered AAC checksum and the unprompted transcript.

## Source and exports

- `chapters.json` defines the order and chapter titles. `narration/NN.json` defines the spoken phrases, reveal anchors and question holds. The actual audio lengths determine the caption, scene and chapter clocks.
- `data/trial.json` supplies the hemoglobin example. The additional fixtures and seed live in `data/`. The pure functions in `src/covariate_adjustment/statistics.py` produce the numbers and plotted coordinates. Numeric tests use separately calculated expectations.
- `build/deliverables/` contains the clean and captioned editions, SRT and WebVTT, the exact narration transcript, chapter timestamps, verification data and checksums. `build/preview/` contains narrated standalone previews. `build/video/final/` contains the individually rendered final picture tracks. `build/timing/`, `build/marks/`, `build/logs/` and `build/review/` contain production and review evidence.

## Statistical notes

Let the four patients and both of their potential outcomes be fixed. Assign exactly two to treatment with each pair equally likely. Under consistency, no interference and complete outcome ascertainment, each arm mean is unbiased for its corresponding cohort mean potential outcome. The difference of the two arm means is therefore unbiased for the cohort average assignment effect. This calculation allows different effects for different patients.

Every baseline-score contrast in the balanced design has an equally likely reversal. The fixed scores trade arms, so the two contrasts sum to zero. Under complete randomization with fixed unequal arm sizes, both score means still have the same expectation. The reversal argument applies to the balanced case. For a fixed score and fixed multiplier, the correction has zero expectation in either design.

For the raw estimator U and the baseline contrast D, the variance of U − bD is Var(U) + b² Var(D) − 2b Cov(U,D). If Var(D) > 0, the variance-minimizing multiplier across possible assignments is Cov(U,D) / Var(D). This is an oracle quantity in the synthetic example. The chart number in that example is randomized within five matched profiles before assignment. Each profile appears once with each chart number. This construction gives the chart-number contrast exactly zero covariance with the unadjusted estimation error over the 252 equiprobable assignments.

Chapter 10 uses the idealized continuous-outcome, balanced, constant-additive setting with an appropriately scaled predictor. Removing a fraction R² of within-arm variation leaves a relative estimator variance of approximately 1 − R². Standard error scales by its square root at fixed sample size. Equivalent sample size scales by its reciprocal. Chapter 12 supplies independent hypothetical risk-difference confidence intervals.

For fitted regression and trial-analysis safeguards, see [Lin, 2013](https://doi.org/10.1214/12-AOAS583) and the [FDA covariate-adjustment guidance](https://www.fda.gov/regulatory-information/search-fda-guidance-documents/adjusting-covariates-randomized-clinical-trials-drugs-and-biological-products). The [implementation tickets](tickets/00-master.md) document the requested examples and acceptance criteria.
