# Covariate adjustment video verification

## Scientific and teaching review

The numerical oracles were checked independently of the display calculations. The toy trial has six equally probable allocations. The forecast contrasts cancel exactly, both estimator means equal +1.0 g/dL and the assignment variances are 5/12 and 1/30 (g/dL)². The adjusted estimate is farther from the truth in AC and BD and unchanged in AD and BC. Tests also cover heterogeneous individual effects, fixed unequal arm sizes, arbitrary and permuted scores, and ineffective or harmful multipliers.

| Skeptical trialist’s question | Where the video answers it |
| --- | --- |
| Why does the forecast contrast average to zero? | CA-05 reverses the two arm labels, exchanges the means and changes the sign. Every pair of balanced assignments has equal probability. |
| Why can an inaccurate forecast preserve unbiasedness? | CA-05 changes every patient's score, recomputes all six contrasts and finds the same pairwise cancellation. CA-06 shows the adjusted expectation as the original expectation minus zero and states the fixed-score and fixed-multiplier conditions. |
| Why can irrelevant adjustment hurt? | CA-07 uses a chart-number contrast with zero covariance with the unadjusted estimation error by construction. Subtracting a nonzero multiple creates extra spread. A badly scaled prognosis correction can also increase variance. |
| Why does the comparison still need randomization? | CA-04 and CA-09 retain measured outcomes from both assigned arms. CA-06 scopes the mean argument to repeated assignments of the fixed cohort and states the assumptions. CA-11 shows why the randomized design supports the causal comparison and what additional work fitted adjustment requires. |
| Why does precision matter when both intervals include zero? | CA-12 fixes the estimate at zero. The wider interval contains clinically important benefit and harm under the hypothetical thresholds. The narrower one excludes both thresholds and leaves smaller effects compatible with the data. |

The reviewers read the thirteen tickets and inspected the specified cells in the two diagnostic notebooks. The production uses linked positions and signed arrows to show changes on a fixed scale, and it reveals calculations one step at a time. The diagnostic notebook environments and external data were outside the build.

## Implementation decisions

- Cairo and Pango render the video and typeset its equations. Mathematical subscripts use positioned letters. The native picture is 16:9 with the lower portion reserved for captions.
- The voice is installed macOS Samantha. The builder measures each authored phrase at the sample level, uses pitch-preserving pacing, and regenerates the visual clock, subtitle files and transcript from those receipts. The supplied recording interface supports a different voice.
- The larger illustration enumerates all 252 balanced assignments from ten fixed patients. Each of five prognostic profiles appears with each chart number. The seed `20261211` fixes the within-profile order. The resulting chart-score covariance is zero exactly. The graphics mark the forecast coefficient as an oracle and distinguish reusing it for the chart score.
- Chapter 10 uses equally weighted, illustrative quantile dots on a common scale. The two null-centered intervals in CA-12 are supplied independently in the synthetic fixtures.
- The educational review considered the intended critical care audience and inspected actual decoded frames in scene order. A study of learner comprehension and a human listening-panel assessment remain outside this verification.

## Chapter review

Each row lists a chapter-local duration and its main review evidence. Standalone narrated previews live in `build/preview/`. Final picture tracks and corresponding timing receipts live in `build/video/final/` and `build/timing/`. The representative images and ordered sequences live in `build/review/`.

| Chapter | Seconds | Content and revisions checked |
| --- | ---: | --- |
| CA-01 | 43.500 | Both randomized arms appear in both timelines. The baseline node first appears after the question and sits before randomization. Preview review prompted more inset space in the nodes and a question that leaves the baseline reveal open. |
| CA-02 | 62.933 | The four follow-up values persist through the linked-baseline step. The four computed residuals are ±0.05 g/dL on the same vertical span as the observed values. An intentional dissolve replaces the separate vignette with trial cards. |
| CA-03 | 69.767 | The three settled allocations show baseline contrasts of −1, 0 and +1 g/dL. Each arm contains two patients and the cards return to AB/CD before the trial outcomes appear. |
| CA-04 | 89.400 | The two observed means are 8.20 and 8.30 g/dL. The residual means are +0.95 and +0.05. The arrow goes from −1.0 to −0.1 on the treatment-minus-control axis, giving the adjusted estimate +0.9. Sequential fades replace crowded transitions found in the prototype. |
| CA-05 | 93.700 | The six signed baseline contrasts and the six unitless substitutes pair and cancel. The weights stay at 1/6. The final prototype revision shortened the table labels and replaced the numeral morph with discrete readable states. |
| CA-06 | 93.200 | The cohort, complete follow-up, consistency and no interference stay explicit. The proof uses the expectation over assignments and develops the substitution term by term. The prototype review corrected a missing subscript glyph and crowded equations. |
| CA-07 | 96.100 | Both 252-allocation clouds use the same axes. The two traced corrections move in opposite directions. Variances are 0.843 without correction, 0.049 at the forecast oracle scale, 3.225 at triple scale and 1.637 using the chart number at the same forecast scale. Review kept the adjusted cloud visible longer and preserved screen position across representations. |
| CA-08 | 130.767 | The first numeric potential-outcome reveal is clearly identified as synthetic. Each allocation shows only its observed outcomes in the card view. Six points per estimator share one scale with stacked repeats. The preview review separated the headings and spread labels and moved the truth label clear of the table. |
| CA-09 | 87.367 | The observed arm risks remain visible. The same subtraction takes −1 pp minus +5 pp to −6 pp, on a signed risk-difference scale. The baseline model predicts 28-day outcome risk. |
| CA-10 | 81.967 | The variance ratios are 1, 0.75 and 0.50, and the standard-error ratios are 1, 0.866 and 0.707. The intervals share a center and the idealized enrollment bars share a scale. Preview review clarified the ratio header and anchored the growing bar at its baseline. |
| CA-11 | 86.633 | The two identification pathways, fixed-score proof and fitted-model boundary are distinct. Both the narration and the picture cover pre-randomization inputs, prespecification, a common estimand and appropriate uncertainty. |
| CA-12 | 80.000 | Both intervals sit at zero. The endpoints, important-effect thresholds and benefit/harm signs are distinct. The final statements remain stable for more than four seconds after speech. |

## Reproduction record

The tested host was arm64 macOS 27.0.1 with uv 0.13.6, Python 3.11.18, Manim Community 0.19.0, FFmpeg 9.0.2 and ffprobe 9.0.2. The locked project environment passed its offline environment check. The test command ran 22 statistical and media tests with exit code 0.

```sh
uv sync --locked --python 3.11
uv sync --locked --offline --check --python 3.11
uv run --locked python -m unittest discover -s tests -v
uv run --locked python scripts/build.py list
uv run --locked python scripts/build.py render --quality preview --jobs 1
uv run --locked python scripts/build.py build --jobs 2 --decode
uv run --locked python scripts/review_frames.py --quality preview --scan
uv run --locked python scripts/review_frames.py --quality final --scan
```

The individual render, assembly and decode commands and exit codes are retained in `build/logs/`. Aggregate runs are logged in `build/final-build.log`, `build/verified-rebuild.log`, `build/final-preview.log`, `build/revised-preview.log`, `build/preview-visual-review.log`, `build/final-delivery-visual-review.log` and `build/test-final.log`. The delivery rebuild took 9:00.83 with the nine unchanged picture tracks cached. The generated chapter index gives the precise start times used in both MP4s.

## Final delivery and acceptance gates

- [x] **G1 Statistical.** The exact oracles, edge cases and synthetic extensions passed. Rendered signs, units, estimates and uncertainty displays were checked against the fixtures and spoken script.
- [x] **G2 Pedagogical.** The chapter review and skeptical-reader questions above cover the limits of the argument. All thirteen question pauses and the closing hold survive assembly.
- [x] **G3 Engineering.** The pinned environment, 22 tests, twelve standalone preview renders, twelve final renders, reproducible assembly and complete decodes passed. The source commit excludes generated media, caches and voice assets.
- [x] **G4 Visual.** Review covered all twelve preview and final chapters, including 576 ordered samples from the delivered captioned MP4 and one native representative image per chapter. The comparison scanned all 30,460 frames of both editions in presentation order. It found zero isolated flashes, caption intrusions, and missing captions inside stable cue windows. The nine low-luminance frames, at 101.833–102.100 seconds, match the intentional dissolve from the CA-02 vignette to the trial cohort. Caption glyphs, labels, tick marks and arithmetic were inspected at 1080p.
- [x] **G5 Audio and accessibility.** The 221 SRT and WebVTT cues match the spoken source and the transcript. Maximum line length is 42 characters and maximum reading rate is 17.0 characters per second. First, middle and last cues from every chapter yielded 36 sampled onset/offset pairs. The largest absolute timing error was 94.7 ms and the lowest waveform correlation was 0.9988. The delivered voice measures 137.4 active words per minute, −18.10 LUFS integrated and −2.53 dBTP true peak. Both editions carry identical AAC packets.
- [x] **G6 Delivery.** Both MP4s contain 30,460 H.264 frames at 1920×1080 and 30 fps with AAC narration and 12 ordered chapter markers. Both streams start at zero and each lasts 16:55.333. The transcript, chapter index, subtitles and machine verification report are in `build/deliverables/`. All eight files listed in `SHA256SUMS` passed `shasum -a 256 -c SHA256SUMS`.

The first assembled-audio review flagged ambiguous diction in CA-03, CA-06 and CA-12. Those cues were rewritten, resynthesized and rerendered, and the burned captions were placed slightly higher. The delivery receipts in `build/review/asr-delivered.json`, `caption-boundaries.png` and `delivered-silence-scan.log` use the replacement audio. Offline recognition recovered the revised phrases and the checked signs and magnitudes. The model was `ggml-base.en-q5_1.bin` with `pywhispercpp` 1.5.1. Recognition scores depend on transcription conventions such as spelling out numbers. The waveform review independently checked speech timing against the caption boundaries.
