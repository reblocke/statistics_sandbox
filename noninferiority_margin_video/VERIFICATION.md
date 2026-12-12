# Review of the six-minute noninferiority film

The review copy runs **5:50.100**, down from 12:25.000 in commit `c12518f`. The cut removes 6:34.900 (53.0%) and reduces the narration from 1,590 to 743 words. It follows a clinician reading one fictional abstract. The first frame shows the estimated mortality difference, its confidence interval and the prespecified margin. The speaker finishes stating the noninferiority result and the estimate of two more deaths per 100 by 0:09.38. The explanation that 3.5 falls below five ends at 0:15.14.

## What changed in the film

| Start | Chapter | What the viewer can check |
|---|---|---|
| 0:00.000 | What did the trial rule out? | The written comparison of the upper confidence limit with the protocol margin appears at 0:10.3. A separate cue explains why the whole interval favors standard care on survival. |
| 0:44.167 | What would make the loss acceptable? | Fifteen assumed serious nonfatal toxicities avoided per 100 form three groups of five. At 1:06.7 a solid patient break-even line appears at +3 alongside the dashed +5 protocol line. The trial interval crosses +3. The conclusion is conditional on this patient's preferences and the assumed toxicity benefit. |
| 2:00.200 | Change only untreated mortality | The untreated risk falls from 20% to 13%. The risks with standard and new treatment stay at 10% and 12%. The viewer predicts the result before the two historical allowances appear together at 3:08.6. The same loss of two points meets one rule and fails the other. |
| 3:22.700 | Why historical efficacy can matter | The chart stays in the second world. For someone unable to take standard treatment, the new treatment prevents one death per 100 compared with going untreated in this example. The narration explains historical applicability, the trial's ability to detect efficacy differences, and the need for safety evidence. |
| 4:03.833 | What can enrollment tell us? | Quadrupling enrollment from 1,000 to 4,000 per arm halves both distances on one fixed scale. The speaker explains the change in power and precision while the chart gives exact rounded values. The chapter ends with how to report feasible precision and its assumptions. |
| 5:25.967 | What should the abstract say? | The revised abstract leads with the estimate and interval. Five extra deaths per 100 fall outside the interval, while three remain compatible. The last question asks whether the trial established the toxicity benefit. |

The six chapters form the sole default build. The former hypothesis taxonomy, statistical boundary cases and precision-design derivations remain available in the original tickets and calculation tests. Most of the time saved came from removing repeated exposition and combining the two planning chapters. The two prediction pauses last 2.64 and 2.66 seconds from the end of the spoken question to the next utterance.

## Scientific checks

The pure Python suite and a separate base R calculation cover three different examples. R computes quantiles and tail areas, inverts the design equations numerically, and checks sample-size minimality. The threshold decisions use full precision. The displayed figures are rounded to match their context. All clinical outcomes and preferences in the film are synthetic.

| Example | Results reproduced independently |
|---|---|
| Fictional observed trial | The one-year risk difference is new minus standard. The estimate is +2 percentage points (pp) and the 95% CI is [+0.5, +3.5]. The strict one-sided comparison at .025 gives p=.00004429 at +5, .095667 at +3 and .025 at the exact +3.5 boundary. Only +5 of these three meets the rule. The whole interval favors standard care for survival. |
| Exact historical worlds | Moving only untreated mortality from 20% to 13% changes retained efficacy from 8/10 to 1/3. A 50% retention rule permits losses of 5 and 1.5 pp. The active-treatment difference remains +2 deaths and 15 fewer serious nonfatal toxicities per 100. These are point comparisons under known risks. |
| Illustrative patient trade-off | At the stipulated exchange of five toxicities per death, 15 avoided per 100 yields a break-even increase of +3 pp. Conditional on that known gain, the net-benefit estimate is +1 death-equivalent per 100 with interval [−0.5, +2.5]. A measured toxicity benefit would require joint uncertainty in mortality and toxicity. |
| Separate balanced trial design | With both true risks at 10%, the anticipated 95% interval half-width changes from 2.629568 to 1.314784 pp. The margin that gives 90% noninferiority power changes from 4.348949 to 2.174475 pp. Each halves before rounding. The assumed risks, fixed variance .18, one-sided .025 level and normal approximation apply to this planning example. |

## Prototypes and revisions

The first 757-word narration pass ran about 5:35. The six shorter sections already contained the intended argument, so the revision gave the longer sentences more speaking time and retained the two question holds. The final version uses the companion film's local Samantha voice and a pitch-preserving tempo adjustment. One complete sentence or closely related thought supplies each caption. The frame clock comes from the measured speech.

The review used narrated 480p prototypes for the opening, patient threshold, historical reversal and enrollment demonstration. A separate reviewer read them as a trial abstract and inspected the actual encoded frames. The reviews led to these changes.

- Moved the numerical explanation of the opening result directly after the two extra deaths. In the previous film the spoken declaration that the criterion was met started at 2:21.685.
- Combined the spoken conversion from 15 toxicities to a three-point threshold. The groups of five and their three replacement symbols remain visible. The solid and dashed threshold labels have separate space above the fixed interval.
- Separated the historical table's labels, World A and World B. Only the untreated bar and its historical comparison braces animate. Complete text labels fade, so the numerals remain readable during the change. Moved the prediction into the comparison panel. Fitted the regulatory question inside its card.
- Kept precise numbers on the planning chart, spoke approximate magnitudes and asked whether recruiting more patients changed their preferences. The first render exposed an annotation below the safe area. A later preview exposed an enrollment count touching the power label. The revised chart gives the annotation and count separate space.

## Engineering review

| Reproduced defect in the old builder | Repair and executed regression |
|---|---|
| A one-frame pad changed the joined timing base. | Every normalized chapter uses the common 1/90,000 MP4 clock. Decoded 29-frame repaired clips were joined with 30-frame controls in both orders. Expected times and picture values were checked across each join. |
| Trimming H.264 packets with reordered B-frames could discard the penultimate picture. | The repair trims in presentation order. Real 31-frame clips were reduced to 30 and joined before and after an untreated control. The tests checked the retained images and presentation times. |
| Standalone assembly accepted stale pause receipts. | Each timing receipt records the authored script hash, including pause and hold settings. Assembly and verification reject a legacy receipt or changed pause. A fresh audio run measures the new gap. |
| A clean file could pass as the captioned copy. | Verification compares decoded subtitle ink to expected glyphs and checks caption gaps. Substitution of the clean file failed both ordinary verification and full-decode verification on a genuine four-cue export. The checksum list stayed intact after rejection. |
| A caption could be present at its midpoint and still arrive late. | An independent reviewer reproduced a 300 ms delay. The verifier now identifies the first and last frames of each visible caption, including a direct change between two different captions. The test correctly identified frames [16, 76) and rejected both [7, 67) and [25, 85). A reviewer reran all three cases against the repair. |

The locked project builds independently with Python 3.11, Manim Community 0.19, Cairo/Pango and FFmpeg. The production path uses local fonts and the existing local voice or supplied WAV recordings. The optional speech recognizer only participates in review. The repository's build and audit commands are in the [README](README.md).

## Final media checks

Both editions contain 10,503 H.264 pictures at 1920×1080 and 30 fps, six ordered chapter markers and 48 kHz mono AAC. Audio and video each measure 350.100 s. The clean and captioned editions have identical AAC payloads. Both decoded in full with FFmpeg's exit-on-error setting.

- **Picture.** The frame reviewer produced 212 ordered samples from the captioned film, covering each cue, scene reveals and all five chapter cuts. A separate reviewer inspected 18 frames per edition, including the prediction pauses and the historical table at 3:17. The paired scan decoded every frame and flagged zero blanks, isolated flashes, missing or stray captions, or intrusions into either text region. [Frame samples](build/deliverables/evidence/frame-samples.json) · [All five cuts](build/deliverables/chapter-cuts.jpg) · [Sequence scan](build/deliverables/evidence/sequence-scan.json)
- **Figure geometry.** Measurements at 27 landmarks in the clean film compared the trial interval, protocol and patient lines, historical bars and planning endpoints with their expected positions. The largest positioning discrepancy was 1.524 pixels on a 480p-equivalent scale, within the 3.2-pixel tolerance. The historical active bars showed at most 0.444 pixels of apparent displacement. Both planning lines shortened through intermediate frames, and their origins and shared axis moved 0.0 pixels. [Decoded measurements](build/deliverables/evidence/geometry-final.json)
- **Speech and captions.** Each of the 72 captions has at most two lines, 42 characters per line and 15.97 characters per second. Durations range from 1.725 to 5.885 s. All 144 visible caption boundaries matched their intended frames, and the verifier checked all 73 intervening or exterior gaps. Relative to the delivered speech, the largest SRT boundary offset was 60.3 ms and the largest burned-caption boundary offset was 66.7 ms. The lowest full-cue AAC-to-source waveform correlation was .9989. Loudness was −18.03 LUFS with a −2.94 dBTP true peak. The speaker averaged 136.0 words per minute during speech and 127.3 across the film with pauses. [Media and cue measurements](build/deliverables/verification.json)
- **Intelligibility.** Unprompted local recognition of the delivered AAC recovered all critical numbers, directions and conditions. It transcribed the planning question's opening as “If patients changed” across the chapter and recovered “Have patients changed” when given the individual cue. It also rendered “patients” as “patience” and “distance is” as “distances.” The authored subtitles and transcript carry the intended words. Human voice naturalness and learning by clinician viewers have yet to be evaluated. [Whole-film speech check](build/deliverables/evidence/asr-delivered.json) · [Isolated cue check](build/deliverables/evidence/asr-planning-cues.json)

The tested environment was arm64 macOS 27.0.1 with Python 3.11.18, uv 0.13.6, Manim Community 0.19.0, FFmpeg/ffprobe 9.0.2 and R 4.6.1. All six source-matched standalone chapters rendered at 480p and 1080p. The final picture tracks matched their measured frame counts without a one-frame repair. The assembled clean film matched the independently rendered chapters at two decoded locations per chapter. The 27-test run included 13 pure statistics tests. [Environment check](build/deliverables/evidence/environment.log) · [Python tests](build/deliverables/evidence/python-tests.log) · [Independent R calculations](build/deliverables/evidence/reference-oracles.log)

## Six acceptance gates

| Gate | Result | Acceptance evidence |
|---|---|---|
| G1 · Statistical | Passed | The independent R and pure Python checks agree on the observed interval, the historical reversal, the patient threshold and both planning distances. Measurements in the final picture agree with the expected marks. |
| G2 · Pedagogy | Passed | The reviewer checked the prototypes and both assembled editions. The film gives the apparent contradiction in the first ten seconds, preserves the two prediction pauses, changes the comparator for the regulatory question and closes on the missing toxicity evidence. [Timing and disclosures](build/deliverables/evidence/edit-timing.json) · [Prediction pauses](build/deliverables/evidence/question-pauses.json) |
| G3 · Engineering | Passed | The locked environment, 27 tests, 12 chapter renders and six-chapter assembly passed. The original four review defects and the delayed-caption counterexample have executed regressions. |
| G4 · Visual | Passed | The headless FFplay test of the entire captioned movie at 1× used SDL software output and exited zero after 356.063 wall-clock seconds. The played file's hash matches the handoff copy. Reviewers separately inspected decoded pictures, the two counterexamples, opening and closing, and each cut. All 10,503 frames passed the sequence scan. [Final playback](build/deliverables/evidence/normal-speed-playback.json) · [Prototype playback](build/deliverables/evidence/prototype-playback.json) |
| G5 · Audio and accessibility | Passed | Both editions have the same narration. The SRT, VTT and transcript match the authored and measured cues. All 72 cues passed the waveform and decoded-glyph checks, including boundary timing. |
| G6 · Delivery | Passed | Both MP4s decoded in full. The local handoff includes the ordered chapter index, captions, transcript, both contact sheets, verification receipts and SHA-256 inventory. [Chapter index](build/deliverables/chapters.md) · [Inventory](build/deliverables/SHA256SUMS) |

The local review found no outstanding defect in the delivered picture, timing or numerical examples. The ASR limitations above remain relevant to a human listening review. The source is on the local review branch, and the prior build is preserved outside the active project build directory.
