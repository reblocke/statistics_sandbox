# Verification report

**Conflicting trials or conflicting interpretations?** runs **11:21.667** in ten chapters. The 1,446-word narration and the holds for the reasoning questions set the runtime. The held questions last 2.64–3.14 seconds after speech. The final title remains for 4.31 seconds after speech.

## Scientific review

The film describes constructed examples with independent normal estimates and known sampling variances. The math tests check numerical estimates, interval endpoints, tail areas, probability branches, seed order, density normalization and axis limits against independently calculated values. Chapter 02 uses the exact cutoff `5 / z(.975)`. It displays upper endpoints −0.0217 and +0.0175 percentage points, rounded from the canonical calculation, and applies a strict two-sided p < 0.05 rule before rounding. The fixture is tracked in `src/trial_heterogeneity/fixtures.json`.

A separate agent reviewed the script, measured audio timeline and rendered previews from the perspective of a skeptical critical-care trialist. It independently checked the direct intervals, replication probabilities and chi-square tails. That review was an AI simulation of the reader perspective. Human clinician signoff was outside this production run.

- **Same estimates, different decisions.** At 00:40 the two estimates align at −5 percentage points despite different p-values. Around 01:22–01:39 the full axis stays fixed and a labeled magnification shows the interval endpoint crossing zero.
- **Expected variation in replication.** Around 02:34–02:53 the first 16 of 500 draws, normalized density, one-SE ruler and one trial's CI show distinct quantities. At 03:55 and 04:04 the tree distinguishes 32% of all pairs from 20% conditional on the first trial rejecting.
- **Compare effects directly.** Around 05:12 B−A is 0 with a 95% CI of [−7.07, +7.07] percentage points. At 06:04 D−C is +9 with a CI of [+2.07, +15.93], despite two nonsignificant trials and overlapping individual intervals.
- **Use precision to judge the spread.** At 07:55 the collections retain the same vote counts, fitted mean, and trial-level and pooled precision. Around 08:40–09:07 their Q values are 3.2 and 25.6. The upper-tail areas under the common-effect model are 52.49% and 0.00381%.
- **Evidence before explanation.** Around 09:45–09:53 the diamonds and circles separate the underlying effects from estimation errors. At 10:53–11:02 three appraisal questions connect the statistical argument to comparable treatment questions, credible uncertainty, and independent biological hypotheses.

## Production decisions and repairs

- The bookend chapter layouts and geometric number lines follow the companion film. Liberation Sans provides compatible type metrics, with locally bundled regular and bold fonts. Production uses the local Samantha voice and pauses measured from audio.
- The precision sweep gained a labeled endpoint inset at the same time as the full forest axis. The direct comparisons now clear the previous axis before drawing the contrast axis. Guide lines pass behind legible interval labels. The standard-error ruler sits outside the five forest rows.
- In the dispersion chapter, the paired forest panels retain equal scales, and the squared-distance bars have a separate text column. The density label and fitted references have separate space. The second tail stays at its literal scale and the film reports its area numerically.
- The latent-effect chapter keeps the two worlds on matched scales. The right panel's label changes after the truth and estimate marks move together. Removing the diamonds and error segments reveals the confidence intervals at the same estimate locations.
- Manim's default version check appeared in early preview logs. The runner now uses `--silent` to suppress that check. The final command ran with uv in offline mode. A brief local storage shortage interrupted two preview attempts. Subsequent renders used the same working files after space became available.

## Environment and commands

The build host was arm64 macOS 27.0.1. It used Python 3.11.18, uv 0.13.6, Manim Community 0.19.0, Pango 1.58.2, Cairo 1.18.6, and FFmpeg and ffprobe 9.0.2. The repeated-trial simulation used seed `20261211`. The local voice was Samantha with a requested rate of 137 words per minute and pitch-preserving timing adjustment. The measured rates are 142.4 words per minute during speech and 127.3 across the whole film.

From the project directory, the primary checks use these commands.

```sh
uv sync --locked --offline --python 3.11
PYTHONPATH=src python3 -m unittest discover -s tests -p test_statistics.py -v
uv run --locked --offline python -m unittest discover -s tests -v
uv run --locked --offline python scripts/build.py render --quality preview --jobs 1
uv run --locked --offline python scripts/build.py assemble --quality preview
uv run --locked --offline python scripts/build.py build --jobs 2 --decode
uv run --locked --offline python scripts/review_frames.py --quality final --scan
uv run --locked --offline python scripts/build.py checksums
```

Install the dependencies and local voice first if they are missing. The silent picture tracks render independently. The build assembles the measured chapter WAVs, then creates a separate edition with burned-in captions. The two editions share an identical AAC narration payload.

## Chapter evidence

| Ticket | Start | Duration | Checked in the render |
| --- | ---: | ---: | --- |
| TH-01 | 00:00.000 | 62.80 s | Same −5 pp centers with different decisions and interval widths. |
| TH-02 | 01:02.800 | 61.47 s | The inset and numerical readout preserve the unrounded threshold crossing on a fixed main scale. |
| TH-03 | 02:04.267 | 62.20 s | Sixteen original draw positions, all 500 draws in the density histogram, and one CI on a separate row. |
| TH-04 | 03:06.467 | 68.50 s | Both rejection tails, four joint outcomes, 32% discordance, and the conditional 20% branch. |
| TH-05 | 04:14.967 | 73.87 s | Independent variances add. The B−A interval straddles zero on the contrast scale. |
| TH-06 | 05:28.833 | 67.47 s | The overlap marker and direct D−C interval are separate displays. |
| TH-07 | 06:36.300 | 65.73 s | The fitted line and the SE ruler define the reference and scale for the departures. |
| TH-08 | 07:42.033 | 102.23 s | Translated intervals, same pooled precision and votes, squared standardized distances, and continuous reference tails. |
| TH-09 | 09:24.267 | 60.03 s | Diamonds and circles move together. The observed estimates and intervals remain when the latent marks disappear. |
| TH-10 | 10:24.300 | 57.37 s | The opening example returns before the three appraisal questions and the final title hold. |

The initial clean and captioned exports played in order through 11:21.67 in a local browser. That review exposed a TH-05 collision between the equality label and the B−A result. The first repair separated the two labels. A packet comparison for that repair passed for all 18,234 frames outside TH-05 and found the same AAC payload. The receipt is `playback-revision.json`.

## Layout follow-up

The follow-up checked settled views and the middle of transitions in all ten chapters. At about 04:38 the B−A callout covered part of Trial B’s interval readout. At 05:12 the contrast’s zero guide crossed the formula. At 07:55 and again at 09:12 the paired forest guides crossed the fit readouts. The revised plots reserve space for each label. The trial-repeat card, probability tree root, final forest-row verdict and standard-error ruler also gained clearance.

Several fades briefly drew both texts in the same space. The new labels enter after the departing labels fade, including the switch from observed intervals to possible causes at 10:09. The two geometry tests fail against the original source and pass with the repair. Review of the rebuilt captioned film sampled nine settled frames and three frames around each of 17 transitions. Both revised MP4s decode in full and retain the original AAC payload. The SRT, WebVTT, transcript and chapter index are byte-identical to the original exports. The deliverables include the comparison crops in `layout-before-after.jpg` and the sampled times in `layout-audit.json`.

The independent code review found two open build checks. Standalone `assemble` can accept a stale measured timeline after a narration pause edit. Standalone `verify` accepted the clean MP4 at the captioned path in a scratch test. This revision used the complete build and a separate paired scan of the actual rendered captions.

## Acceptance results

| Gate | Result | Evidence |
| --- | --- | --- |
| G1 Statistical | Pass | Ten standard-library numeric tests passed, and the rendered values, axes, confidence intervals and direct comparisons agree with the fixtures. |
| G2 Pedagogy and scope | Pass | Independent simulated clinical-trialist review supported all five objectives above. The film keeps the interpretation conditional on the assumed model. |
| G3 Engineering | Pass | The locked environment synced offline. All 24 numeric, production and layout tests passed. All ten standalone previews and final picture tracks rendered, and the complete preview assembled. The final build matched 20 decoded picture samples to the corresponding standalone final scenes. |
| G4 Visuals | Pass | Timed strips and close-ups cover settled layouts and transitions. The full scan of 20,450 captioned frames found no isolated flashes, caption intrusion, missing captions, stray captions or body content in the caption area. Ten low-luma frames are the intended closing fade at approximately 11:14.3. |
| G5 Audio and accessibility | Pass | The 160 verbatim cues match the transcript, with at most two 42-character lines, 1.395–5.795 seconds per cue, and 16.78 characters per second at the fastest. The largest start or end offset among 30 sampled cues was 60 ms. Final audio measured −18.00 LUFS and −3.21 dBTP. The unprompted offline reading of the delivered AAC recovered the key quantities and conclusions. Literal token agreement averaged 95.5%. A second pass recovered “eighty in a hundred”. The recognizer misparsed “A and B” once in the TH-06 recap. The trial labels appear in the caption and on screen. |
| G6 Delivery | Pass | Both MP4s fully decoded with exit 0. Each has 20,450 frames of 1920×1080 H.264 at 30 fps, the same 48 kHz AAC narration, and matching audio and video durations of 11:21.667. Ten embedded chapter markers match the supplied chapter index. FFprobe parsed both caption formats. The local checksum inventory covers the exports and review receipts. |

The machine-readable AV checks are in `verification.json`, the whole-film scan is in `sequence-scan.json`, and the delivered speech check is in `asr-delivered.json`. The chapter strips and sample index are in `build/review/final/`, and command transcripts are in `build/logs/`. The user-facing contact sheet and chapter index are in `build/deliverables/`.
