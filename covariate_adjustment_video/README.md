# Why adjust for covariates in a randomized trial?

This narrated film for clinical trialists opens with a transfusion trial in which the unadjusted and adjusted hemoglobin estimates have opposite signs. The same four patients illustrate why a prespecified correction can preserve the average estimate across randomizations, how it can improve precision, and how it can move an individual estimate farther from the truth. The closing chapters apply the argument to a sepsis trial and show what a narrower mortality interval can tell a clinician. All patient examples are synthetic. [Production specification](tickets/00-master.md) · [Verification report](VERIFICATION.md)

## Watch the film

The six chapters run **6:35.367**. Both movies use the same narration. The transcript, chapter times and subtitles are also available in a checkout without generated media. [Clean movie](build/deliverables/covariate-adjustment.mp4) · [Movie with burned captions](build/deliverables/covariate-adjustment.captioned.mp4) · [Transcript](evidence/six-chapter/transcript.md) · [Chapter times](evidence/six-chapter/chapters.md) · [SRT](evidence/six-chapter/covariate-adjustment.srt) · [WebVTT](evidence/six-chapter/covariate-adjustment.vtt)

The written companion derives the continuous-outcome example with 1,000 versus 2,000 participants. The optional physician pilot includes seven questions and a facilitator’s scoring key. [Sample-size companion](COMPANION.md) · [Physician pilot](LEARNER-PILOT.md)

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

Both `build` and `assemble` verify a complete candidate before replacing `build/deliverables/`. `build --decode` also decodes both full movies before installation. Writers share a lock per build directory. Replacing an existing delivery uses a same-filesystem atomic directory exchange on macOS or Linux. If that operation fails, the previous release stays installed.

The six-chapter film must fit within 6:45. Both signed opening estimates must appear by 0:05 and be spoken with their units by 0:20. `verification.json` records the measured runtime and each opening reveal and speech time. Each delivery keeps its reference recordings, scripts, measured timings and render marks under `.verification-inputs/`. Include that directory when copying a delivery for verification. A delivery made by the earlier builder needs one `build --decode` to create these references. The first render after the upgrade regenerates chapter caches whose stamps lack picture or mark hashes.

To audit one chapter in the delivered film, append its number to the speech-audit command, for example `02`. The audit reads that chapter’s start and end from the movie. With no chapter numbers, it checks the entire film. Add `--wav` to check individual working recordings before assembly.

## Sources and outputs

- `chapters.json` sets the production order. `narration/NN.json` contains the spoken cues and reading holds. `data/trial.json` and `data/illustrations.json` supply the synthetic fixtures.
- `build/deliverables/` contains both MP4s, SRT, WebVTT, the spoken transcript, chapter indexes in Markdown and JSON, the two companion documents, the machine verification report and the checksum manifest.
- `build/preview/` contains narrated chapter previews. The measured timings, reveal marks, command logs and ordered frame samples live under `build/timing/`, `build/marks/`, `build/logs/` and `build/review/`.

## Replay the review

The six-chapter verification report links the movie hashes to the narration, visual review and playback checks. The earlier 8:05.700 edition and its verification inputs are preserved locally under `build/editions/8m05/deliverables/`. [Six-chapter verification](VERIFICATION.md) · [Previous film](build/editions/8m05/deliverables/covariate-adjustment.captioned.mp4) · [Previous verification](VERIFICATION-8m05.md) · [Earlier evidence](evidence/6acde80/README.md)

Run these commands from this directory to generate new measurements in `build/review/replay/`. Set `CA_BUILD_DIR` consistently when using a separate build directory. Reveal and speech comparisons read the installed release’s own timings. The original `6acde80` captioned film predates retained inputs and can also be checked using its matching build caches. The joined preview uses the first four rendered chapter previews.

| Check | Command | Result |
|---|---|---|
| Enumerate all six assignments independently | `uv run --locked python scripts/replay_review.py arithmetic` | Exact means, variances and the draws moved farther from the truth |
| Check the selected reveals | `uv run --locked python scripts/replay_review.py reveals` | Settled animation times, authored cues, decoded picture times and a contact sheet per chapter |
| Compare all delivered speech cues with their source WAVs | `uv run --locked python scripts/replay_review.py audio` | Cue-level RMS-envelope correlations and measured lags on a 5 ms grid |
| Play the clean film through at native speed | `uv run --locked python scripts/replay_review.py playback` | Elapsed decoding time, the movie hash and one picture every three seconds |
| Join chapters 01–04 after rendering their previews | `uv run --locked python scripts/replay_review.py prototype` | Narrated `first-four.mp4` and `first-four.captioned.mp4` |

The full-picture scan and optional offline speech-recognition commands are listed under [Reproduce the build](#reproduce-the-build). A viewer assessing a different film should identify its media hashes in the new review.

## Interpreting the examples

For the fixed four-person cohort, the six balanced allocations have equal probability. Under complete ascertainment, consistency and no interference, random assignment makes the observed difference in means unbiased for the cohort average assignment effect. A fixed baseline forecast contrast has expectation zero over assignments. Subtracting a fixed multiple preserves the expected estimate even with heterogeneous treatment effects. Reversing the arm labels demonstrates the cancellation for equal arm sizes.

The variance of the adjusted estimate is Var(U) + b² Var(D) − 2b Cov(U,D), where U is the observed difference, D is the baseline forecast difference and b is a fixed multiplier. The six allocations show why the association and scale matter. The clinical examples use risk differences. A model fitted to outcomes in the trial needs inference appropriate to its estimator and the randomization design. [Lin on regression adjustment](https://doi.org/10.1214/12-AOAS583) · [FDA guidance on covariates in randomized trials](https://www.fda.gov/regulatory-information/search-fda-guidance-documents/adjusting-covariates-randomized-clinical-trials-drugs-and-biological-products)
