# Why adjust for covariates in a randomized trial?

This narrated film for clinical trialists opens with a transfusion trial in which the unadjusted and adjusted hemoglobin estimates have opposite signs. The same four patients illustrate why a prespecified correction can preserve the average estimate across randomizations, how it can improve precision, and how it can move an individual estimate farther from the truth. The closing chapters apply the argument to a sepsis trial and show what a narrower mortality interval can tell a clinician. All patient examples are synthetic. [Production specification](tickets/00-master.md) · [Verification report](VERIFICATION.md)

## Watch the film

The film runs **8 minutes 6 seconds**. Both editions use the same narration. [Clean movie](build/deliverables/covariate-adjustment.mp4) · [Movie with burned captions](build/deliverables/covariate-adjustment.captioned.mp4) · [Transcript](build/deliverables/transcript.md) · [Chapter times](build/deliverables/chapters.md)

## Reproduce the build

Run the commands from this directory. The tested environment uses Python 3.11, uv, Manim Community with Cairo and Pango, and FFmpeg with ffprobe, libx264 and AAC. On macOS, the Homebrew formulae are `uv python@3.11 cairo pango pkgconf ffmpeg`. Install Arial and STIX Two Text and make them visible to Pango. Set `CA_CAPTION_FONT` to an installed sans-serif TrueType font if needed.

| Task | Command |
|---|---|
| Install the locked environment | `uv sync --locked --python 3.11` |
| Run numerical and production tests | `uv run --locked python -m unittest discover -s tests -v` |
| List the current chapters | `uv run --locked python scripts/build.py list` |
| Generate and measure narration | `uv run --locked python scripts/build.py audio` |
| Render narrated previews of the mathematical argument | `uv run --locked python scripts/build.py render --quality preview 01 02 03 04` |
| Render all narrated previews | `uv run --locked python scripts/build.py render --quality preview` |
| Render, assemble and check both final movies | `uv run --locked python scripts/build.py build --decode` |
| Recheck the delivery | `uv run --locked python scripts/build.py verify --decode` |
| Review ordered frames and scan the final picture | `uv run --locked python scripts/review_frames.py --quality final --scan` |
| Check file hashes from the delivery directory | `shasum -a 256 -c SHA256SUMS` |

Set `CA_BUILD_DIR` to stage an independent build. The default is `build/`. The supplied narration uses the installed macOS Samantha voice. To use recorded narration, pass `--recordings DIRECTORY` with one WAV per authored cue at `DIRECTORY/NN/beat-id-NN.wav`. The cue index starts at 01. The builder measures the speech, schedules reveals and captions against that clock, and binds each cached chapter WAV to its timing receipt. Rebuilding with another voice or OS version can change the runtime.

For an optional offline speech-recognition audit, run `python scripts/check_intelligibility.py /path/to/local-model.bin` in an environment with `pywhispercpp==1.5.1`. The receipt identifies the model and delivered audio by checksum.

## Sources and outputs

- `chapters.json` sets the production order. `narration/NN.json` contains the spoken cues and reading holds. `data/trial.json` and `data/illustrations.json` supply the synthetic fixtures.
- `build/deliverables/` contains both MP4s, SRT, WebVTT, the spoken transcript, chapter indexes in Markdown and JSON, the machine verification report and the checksum manifest.
- `build/preview/` contains narrated chapter previews. The measured timings, reveal marks, command logs and ordered frame samples live under `build/timing/`, `build/marks/`, `build/logs/` and `build/review/`.

## Interpreting the examples

For the fixed four-person cohort, the six balanced allocations have equal probability. Under complete ascertainment, consistency and no interference, random assignment makes the observed difference in means unbiased for the cohort average assignment effect. A fixed baseline forecast contrast has expectation zero over assignments. Subtracting a fixed multiple preserves the expected estimate even with heterogeneous treatment effects. Reversing the arm labels demonstrates the cancellation for equal arm sizes.

The variance of the adjusted estimate is Var(U) + b² Var(D) − 2b Cov(U,D), where U is the observed difference, D is the baseline forecast difference and b is a fixed multiplier. The six allocations show why the association and scale matter. The clinical examples use risk differences. A model fitted to outcomes in the trial needs inference appropriate to its estimator and the randomization design. [Lin on regression adjustment](https://doi.org/10.1214/12-AOAS583) · [FDA guidance on covariates in randomized trials](https://www.fda.gov/regulatory-information/search-fda-guidance-documents/adjusting-covariates-randomized-clinical-trials-drugs-and-biological-products)
