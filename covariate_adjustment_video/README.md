# Why adjust for covariates in a randomized trial?

Can measurements already in the chart give us a more precise treatment estimate from the same randomized patients? Four patients in a worked transfusion trial have exactly the same average baseline hemoglobin in each arm. Subtracting individual forecasts leaves the arm contrast at +1 g/dL while bringing patients closer together within both arms. The film follows those forecasts through all six random assignments and returns to hemoglobin to ask whether a separate trial can rule out a mean rise of 1 g/dL. All examples are synthetic. [Production specification](tickets/00-master.md) · [Verification report](VERIFICATION.md)

## Watch the film

The five chapters run **2:54.967**. [Clean movie](build/deliverables/covariate-adjustment.mp4) · [Movie with burned captions](build/deliverables/covariate-adjustment.captioned.mp4) · [Transcript](evidence/equal-baseline/transcript.md) · [Chapter times](evidence/equal-baseline/chapters.md) · [SRT](evidence/equal-baseline/covariate-adjustment.srt) · [WebVTT](evidence/equal-baseline/covariate-adjustment.vtt)

The companion explains the fixed-score result, its boundary for trial-fitted models and the illustrative 1,000-versus-2,000 sample-size comparison. The physician pilot includes teach-back questions on equal arm means, the choice of hemoglobin, and what the closing confidence interval can rule out, with a facilitator’s scoring key. [Statistical companion](COMPANION.md) · [Physician pilot](LEARNER-PILOT.md)

## Reproduce the build

Run the commands from this directory. The tested environment uses Python 3.11, uv, Manim Community with Cairo and Pango, and FFmpeg with ffprobe, libx264 and AAC. On macOS, the Homebrew formulae are `uv python@3.11 cairo pango pkgconf ffmpeg`. Install Arial and STIX Two Text and make them visible to Pango. Set `CA_CAPTION_FONT` to an installed sans-serif TrueType font if needed.

| Task | Command |
|---|---|
| Install the locked environment | `uv sync --locked --python 3.11` |
| Run numerical and production tests | `uv run --locked python -m unittest discover -s tests -v` |
| List the current chapters | `uv run --locked python scripts/build.py list` |
| Generate and measure narration | `uv run --locked python scripts/build.py audio` |
| Render narrated previews of the mathematical argument | `uv run --locked python scripts/build.py render --quality preview --jobs 1 01 02 03` |
| Render all narrated previews | `uv run --locked python scripts/build.py render --quality preview --jobs 1` |
| Render, assemble and check both final movies | `uv run --locked python scripts/build.py build --jobs 1 --decode` |
| Recheck the delivery | `uv run --locked python scripts/build.py verify --decode` |
| Review ordered frames and scan the final picture | `uv run --locked python scripts/review_frames.py --quality final --scan` |
| Check file hashes from the delivery directory | `shasum -a 256 -c SHA256SUMS` |

Set `CA_BUILD_DIR` to stage an independent build. The default is `build/`. The supplied narration uses the installed macOS Samantha voice. To use recorded narration, pass `--recordings DIRECTORY` with one WAV per authored cue at `DIRECTORY/NN/beat-id-NN.wav`. The cue index starts at 01. The builder measures the speech, schedules reveals and captions against that clock, and binds each cached chapter WAV to its timing receipt. Rebuilding with another voice or OS version can change the runtime.

For an optional offline speech-recognition audit, run `python scripts/check_intelligibility.py /path/to/local-model.bin` in an environment with `pywhispercpp==1.5.1`. The receipt identifies the model and delivered audio by checksum.

Both `build` and `assemble` verify a complete candidate before replacing `build/deliverables/`. `build --decode` also decodes both full movies before installation. Writers share a lock per build directory. Replacing an existing delivery uses a same-filesystem atomic directory exchange on macOS or Linux. If that operation fails, the previous release stays installed.

The target is 170–180 seconds at 205–225 active spoken words per minute. From the first frame the two baseline means are equal. The raw +1 g/dL contrast is due by 12 seconds, and its persistence after adjustment by 32 seconds. A cue can be a string or an object containing a verbatim `spoken` string and an equivalent written `caption` (for example, a number and its unit). The transcript and audio audit use the spoken words. The subtitle reading-rate and layout checks use the written caption. Each delivery keeps its reference recordings, scripts, measured timings and render marks under `.verification-inputs/`. Include that directory when copying a delivery for verification. A delivery made by the earlier builder needs one `build --decode` to create these references. The first render after the upgrade regenerates chapter caches whose stamps lack picture or mark hashes.

To audit one chapter in the delivered film, append its number to the speech-audit command, for example `02`. The audit reads that chapter’s start and end from the movie. With no chapter numbers, it checks the entire film. Add `--wav` to check individual working recordings before assembly.

## Sources and outputs

- `chapters.json` sets the production order. `narration/NN.json` contains the spoken cues and reading holds. `data/trial.json` and `data/illustrations.json` supply the synthetic fixtures.
- `build/deliverables/` contains both MP4s, SRT, WebVTT, the spoken transcript, chapter indexes in Markdown and JSON, the two companion documents, the machine verification report and the checksum manifest.
- `build/preview/` contains narrated chapter previews. The measured timings, reveal marks, command logs and ordered frame samples live under `build/timing/`, `build/marks/`, `build/logs/` and `build/review/`.

## Replay the review

The previous releases retain their own verification records. [Current verification](VERIFICATION.md) · [Previous 4:33.967 film](build/editions/signposted-4m33/deliverables/covariate-adjustment.captioned.mp4) · [4:33.967 verification](VERIFICATION-signposted.md) · [Earlier 4:33.300 film](build/editions/4m33/deliverables/covariate-adjustment.captioned.mp4) · [4:33 verification](VERIFICATION-4m33.md) · [6:35 film](build/editions/6m35/deliverables/covariate-adjustment.captioned.mp4) · [6:35 verification](VERIFICATION-6m35.md) · [8:05 film](build/editions/8m05/deliverables/covariate-adjustment.captioned.mp4) · [8:05 verification](VERIFICATION-8m05.md)

Run these commands from this directory to generate new measurements in `build/review/replay/`. Set `CA_BUILD_DIR` consistently when using a separate build directory. Reveal and speech comparisons read the installed release’s own timings. The original `6acde80` captioned film predates retained inputs and can also be checked using its matching build caches. The joined preview uses the first three narrated chapter previews.

| Check | Command | Result |
|---|---|---|
| Enumerate all six assignments independently | `uv run --locked python scripts/replay_review.py arithmetic` | Exact means, variances and the draws moved farther from the truth |
| Check the selected reveals | `uv run --locked python scripts/replay_review.py reveals` | Settled animation times, authored cues, decoded picture times and a contact sheet per chapter |
| Measure patient ranges, six estimates, the variance split, enrollment bars and closing intervals from the final picture (requires local Tesseract) | `uv run --locked python evidence/equal-baseline/check_geometry.py build --output build/review/clinical-geometry.json` | Patient and treatment-effect scales, relative variance and SE, both CI endpoints and printed values |
| Compare all delivered speech cues with their source WAVs | `uv run --locked python scripts/replay_review.py audio` | Cue-level RMS-envelope correlations and measured lags on a 5 ms grid |
| Play the clean film through at native speed | `uv run --locked python scripts/replay_review.py playback` | Elapsed decoding time, the movie hash and one picture every three seconds |
| Join chapters 01–03 after rendering their previews | `uv run --locked python scripts/replay_review.py prototype` | Narrated `first-three.mp4` and `first-three.captioned.mp4` |

The full-picture scan and optional offline speech-recognition commands are listed under [Reproduce the build](#reproduce-the-build). A viewer assessing a different film should identify its media hashes in the new review.

## Interpreting the examples

For the fixed four-person cohort, the six balanced allocations have equal probability. Under complete ascertainment, consistency and no interference, random assignment makes the observed difference in means unbiased for the cohort average assignment effect. A fixed baseline forecast contrast has expectation zero over assignments. Subtracting a fixed multiple preserves the expected estimate even with heterogeneous treatment effects. Reversing the arm labels demonstrates the cancellation for equal arm sizes.

The variance of the adjusted estimate is Var(U) + b² Var(D) − 2b Cov(U,D), where U is the observed difference, D is the baseline forecast difference and b is a fixed multiplier. The six allocations show why the association and scale matter. The sepsis example estimates a marginal mortality risk difference. The closing transfusion trial estimates a difference in mean hemoglobin at 24 hours. A model fitted to outcomes in the trial needs inference appropriate to its estimator and the randomization design. [Lin on regression adjustment](https://doi.org/10.1214/12-AOAS583) · [FDA guidance on covariates in randomized trials](https://www.fda.gov/regulatory-information/search-fda-guidance-documents/adjusting-covariates-randomized-clinical-trials-drugs-and-biological-products)
