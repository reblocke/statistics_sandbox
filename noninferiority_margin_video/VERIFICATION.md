# Video verification

## Statistical checks

The production code uses three synthetic fixtures. The pure Python tests verify all three without importing Manim. A separate base R calculation uses normal quantiles and tail areas, numerical root inversion, integer minimality checks and integrated sampling densities. Both runs exited successfully. See `tests/test_statistics.py`, `tests/reference_oracles.R` and `build/logs/qa-tests.log`.

| Example | Independently verified results |
| --- | --- |
| Observed trial estimate | Estimate +2 pp and 95% CI [+0.5, +3.5] pp. The one-sided p-values at margins 3, 3.5, 5 and 8 pp are .0956671, .025, .0000442877 and approximately 2.26 × 10⁻¹⁵. Only the last two meet the strict rule. The nominal two-sided zero comparison gives p=.00896764. |
| Historical risks | Changing untreated risk from 20% to 13% leaves the active risks at 10% and 12% and the switch at +2 deaths and 15 fewer nonfatal toxicities per 100. Retention changes from 80% to one third. A 50% retention rule allows 5 pp in the first world and 1.5 pp in the second. |
| Utility illustration | The stipulated exchange rate converts the two fixed toxicity reductions to break-even mortality increases of 3 and 1 pp. With the first gain known, subtracting mortality loss yields an estimate of +1 death-equivalent unit per 100 and an interval of [−0.5, +2.5]. |
| Planning | At 250, 1,000 and 4,000 per arm the anticipated half-widths are 5.26, 2.63 and 1.31 pp and the margins for 90% power are 8.70, 4.35 and 2.17 pp. At 1,000 per arm the rejection cutoff on the estimator axis is +1.7194 pp. Integrating to that cutoff gives .90. At a 5 pp margin, anticipating a 2 pp loss increases the requirement from 757 to 2,102 per arm. A 2.5 pp half-width requires 1,107 per arm. NI with margins of 5 and 2.5 pp requires 757 and 3,027 per arm at true difference zero. |

The R calculation gives an upper limit of `3.4999999999999996` at exact mathematical equality. A 10⁻¹² pp comparison tolerance prevents a false pass. The tests show that margins on opposite sides of equality can have identical printed values and different verdicts. They also check sign reversal, the strict claim regions, invalid inputs, unstable historical fractions, and power at or above the margin.

## Teaching review

An independent review challenged the argument against the specifications, the final spoken source, and the decoded previews. Each chapter uses the specified synthetic scope. The final frame checks use the same claims as the review.

| Skeptical trialist’s question | Evidence in the film |
| --- | --- |
| How can a valid test answer a question of little consequence? | NI-01 moves the tested boundaries while leaving the data fixed. NI-02 shows why ruling out zero can support a scientific explanation and why a burdensome procedure can require a specified benefit. NI-03 shows that nominal evidence of higher mortality and a passed NI rule can coexist. |
| Why does the historical fraction fail as the switching threshold? | NI-04 keeps the active risks, toxicity, and preferences fixed. The untreated bar moves, giving opposite verdicts under the illustrative rule. The ending restores untreated care as a distinct option if it is feasible. |
| What can enrollment justify? | NI-05 shows the sampling distribution, anticipated half-width, estimator cutoff and power margin as distinct quantities. Changing enrollment changes both design quantities. The closing design diagram stops the inference from precision to acceptable loss. |
| What could justify a clinical or regulatory threshold? | NI-06 uses hypothetical preferences and a known toxicity reduction to derive a break-even value. It carries joint uncertainty into net benefit when the gain is uncertain. NI-07 explains how an efficacy floor can protect access and efficacy under historical transport and assay sensitivity assumptions, with separately evaluated safety. |
| How do whole-interval claims and precision-based design work? | NI-08 checks four strict claims and grounds their interpretation in confidence-set coverage. NI-09 shows how enrollment affects anticipated half-width and compares two design objectives. NI-10 keeps the estimate and interval fixed while revising the conclusion, then asks which compensating benefits the trial established. |

## Implementation decisions

- The project uses Manim Community and Cairo for vector animation, Pango and Arial for type, and FFmpeg for encoding. It adapts the companion production conventions into a self-contained build with no dependency on another checkout. The diagnostic notebook cells were read at the pinned repository revision for their question-first, fixed-number-line and linked comparison techniques. The video uses newly drawn marks and requires no notebook execution.
- Local macOS Samantha provides narration in the companion voice. Authored cues and measured PCM drive the picture, captions and transcript. The build uses an original dry narration track, without music. It retries silent synthesis locally and keeps an import route for per-cue recordings.
- All three domains have their own context labels and axes. The historical counterexample uses paired 0–25% charts and a fixed 50% point rule. The planning plot gives the mass to the left of an estimate cutoff, with the reverse-engineered margin drawn separately. The regulatory diagram omits numeric amounts so it cannot be read as a recommendation for a particular retention fraction.
- The narration adapts the ticket drafts to spoken phrases, adds brief questions before the key reveals and closes with a concrete estimation instruction. Chapter lengths follow measured speech and intentional holds.

## Chapter review and revisions

The table uses film-wide chapter starts and chapter-local timestamps for the reviewed moments. Each chapter has a narrated standalone preview under `build/preview/`, a 1080p picture track under `build/video/final/` and an independently measured WAV and cue receipt under `build/audio/` and `build/timing/`.

| Chapter | Start | Length (s) | Review evidence and revision |
| --- | ---: | ---: | --- |
| NI-01 | 00:00.000 | 60.600 | The chart holds +2.0 [+0.5,+3.5] pp in place across the +3/+5/+8 candidates and the prediction pause. The verdicts appear around 00:36. The first review separated the tick values from the axis title. |
| NI-02 | 01:00.600 | 64.900 | Around 00:31 the meaningful superiority null includes differences of −3 pp or higher. A different schematic interval clears −3. The loss claim shades values below its chosen boundary, and the equivalence claim shows both stipulated bounds. Preview review corrected the shading direction and moved the schematic labels clear of the guides. |
| NI-03 | 02:05.500 | 64.133 | Around 00:24 the two verdicts describe the same interval. The margin then passes through +3, +8 and exact +3.5. Review moved the margin label clear of the verdict panels, clarified nominal evidence, and made the spoken reason for failing at +3 explicit. |
| NI-04 | 03:09.633 | 86.500 | Around 00:34 the untreated bar alone changes among the three treatments. Around 01:03 both worlds show the different point-rule results. Review held the active geometry and swapped numerals with fades, widened the groups and separated the two summary lines. The closing now explicitly considers going without treatment as a real option. |
| NI-05 | 04:36.133 | 96.933 | Around 00:36 the shaded sampling mass ends at the estimate cutoff, to the left of the margin. The 250 and 4,000 cases settle around 00:44 and 00:51. Around 01:13 the anticipated loss is +2 pp with a 3 pp gap and 2,102 per arm. Review corrected the stale assumed-effect label and gave the curve, cutoff and margin separate space. |
| NI-06 | 06:13.067 | 79.600 | Around 00:30 three sets of five toxicity marks become three diamonds representing preference-equivalent units. The observed CI crosses the +3 pp break-even line around 00:39; the net gain interval spans zero. Review grouped the utility estimate and interval into a separate row and exposed joint uncertainty and covariance at the close. |
| NI-07 | 07:32.667 | 77.733 | The availability and switching decisions precede M1 and M2 at about 00:26–34. The historical conditions and separate safety evidence precede the question about the floor. Review constrained the decision cards and stopped the guides clear of their labels. |
| NI-08 | 08:50.400 | 66.867 | Around 00:17–27 the same CI falls wholly inside the first two truth regions and crosses the latter two. The interval remains visible through the coverage explanation. Review shortened the conclusion for the two stronger claims. |
| NI-09 | 09:57.267 | 87.800 | Around 00:24–36 a fixed-scale curve and interval glyphs put 2.63 pp at 1,000 per arm and 1.31 pp at 4,000. Around 00:46 the two sizing objectives show 1,107, 757 and 3,027 per arm. Review separated the column labels, turned the sizing comparison into two panels, and clarified the spoken phrasing of halving. |
| NI-10 | 11:25.067 | 59.933 | The estimate and confidence interval stay fixed when the abstract conclusion changes around 00:18. The close first becomes fully visible at about 00:49 and stays for 11.1 s, including the ending speech. Review contained both conclusions within the same panel. |

## Reproduction and playback checks

The tested host was arm64 macOS 27.0.1 with Python 3.11.18, uv 0.13.6, Manim Community 0.19.0, FFmpeg and ffprobe 9.0.2, and R 4.6.1. The environment check and the 13 pure Python calculation tests, R reference run, and 24-test full suite exited 0. The first preview exposed a module name collision with Python's standard library and an intermittent local voice backend failure during low disk space. The calculation module was renamed, the voice builder now bounds and logs retries, and the audio job completed. Both editions of the first full assembly decoded successfully. Full-size inspection exposed further spacing issues in the historical and planning charts, which prompted a picture-only rebuild using the same narration and frame clock.

```sh
uv sync --locked --offline --python 3.11 --check
PYTHONPATH=src python3 -m unittest discover -s tests -p test_statistics.py -v
Rscript --vanilla tests/reference_oracles.R
uv run --locked --offline --python 3.11 python -m unittest discover -s tests -v
uv run --locked --offline --python 3.11 python scripts/build.py render --quality preview
uv run --locked --offline --python 3.11 python scripts/build.py render --quality final
uv run --locked --offline --python 3.11 python scripts/build.py assemble
uv run --locked --offline --python 3.11 python scripts/build.py verify --decode
uv run --locked --offline --python 3.11 python scripts/check_geometry.py
uv run --locked --offline --python 3.11 python scripts/review_frames.py --quality final --scan
```

The film runs 12:25, 15 seconds longer than the nominal storyboard. Its 1,590 spoken words average 140.8 words/min during detected speech and 128.1 including question holds and other pauses. There are 200 captions, each with one or two lines and up to 42 characters per line. Reading rate stays at or below 17 characters/s and cue durations are 1.125–5.125 s.

An unprompted local Whisper base.en Q5_1 transcription sweep recognized the numerical values and directions, including M1 and M2 and the revised phrase about cutting width in half. The waveform audit compared the delivered AAC with the validated PCM at every cue. The largest absolute error was 111 ms for SRT timing and 116.7 ms for the frame-rounded burn clock. Minimum full-cue correlation was .9981. The integrated loudness was −18.09 LUFS with a −3.06 dBTP true peak. See `build/review/asr-audit.json` and `build/review/all-cue-aac-alignment.json`.

## Final acceptance gates

| Gate | Result | Final evidence |
| --- | --- | --- |
| G1 Statistical | Pass | Python and independently inverted base R oracles passed. The decoded geometry checker sampled 23 frames from the revised clean assembly. The maximum apparent movement of the fixed marks at the 480p equivalent was 0.048 px in NI-01, 0.104 px in NI-03 and 0.444 px in NI-04. The moving untreated bar and the estimate cutoff moved to their expected positions. |
| G2 Pedagogy | Pass | The independent reviewer inspected every narrated chapter preview and the reported 1080p checkpoints. The argument starts with the relevance question, then isolates historical efficacy and enrollment, and ends with a justified threshold, a regulatory case, and concrete estimation-first reporting. Ten timed question holds lasted 2.650–3.200 s from the end of the question to the next speech. |
| G3 Engineering | Pass | All ten chapters rendered separately at 480p and 1080p. The final Manim picture tracks sum to 22,350 frames with zero frame-count adjustments. The builder checked current source hashes, audio hashes, chapter order and matched two decoded frames per chapter to the standalone renders. The locked environment ran offline with system font and encoder prerequisites. |
| G4 Visual | Pass | A complete accelerated FFplay run of the final clean film exited 0. The visual review inspected the picture in sequence using 378 decoded samples of the final captioned film, including reveals and motion, and reviewed both sides of all nine cuts. The 22,350-frame scan reported zero flash candidates, missing or stray captions, or caption intrusions. Direct inspection of the revised 1080p historical table, planning diagram and regulatory comparison confirmed the spacing fixes. |
| G5 Audio and accessibility | Pass | Both final editions have the audited AAC payload and identical timing for all 34,923 audio packets. The SRT, VTT, transcript and chapter JSON are byte-identical to the audited versions. All 200 cues passed the waveform check and both editions passed local playback checks. The audio and video each measure exactly 745.000 s. |
| G6 Delivery | Pass | Both MP4s decoded end to end with exit 0. ffprobe measured 1920×1080 H.264 at 30 fps, 48 kHz mono AAC and ten ordered chapter markers in both editions. Captions, transcript, timecodes, contact sheets, verification receipts and a checked SHA-256 inventory accompany the MP4s. |

## Review scope and files

The local review found no unresolved production defect in these checks. Narration intelligibility was assessed by offline recognition and waveform comparison. This is a synthetic teaching film with a local review, so the results describe the artifact and the stated normal-model examples. Human listening and learner comprehension were outside the measured checks.

The review copy is under `build/deliverables/` from the project root. `noninferiority-margin.mp4` is the clean narrated edition, and `noninferiority-margin.captioned.mp4` has open captions. `contact-sheet.jpg` shows a frame per chapter. `chapter-cuts.jpg` shows both sides of each chapter cut. The per-reveal frame sheets are under `build/review/final/`, and `build/logs/revised-build.log` and `build/logs/final-sequence.log` record the final execution. The separately renderable chapters' preview MP4s and final picture tracks are under `build/preview/` and `build/video/final/`.
