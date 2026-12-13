# Verification of the trial heterogeneity explainer

The journal-club cut runs **4:20.000**. It contains 529 spoken words in five chapters. The preceding cut ran 5:34. This revision removes 1:14 (22%) by finishing each two-trial comparison in place, measuring a departure on the five-trial forest itself, and returning to the original pair at the end.

## What changed on screen

| Start | Chapter | Original tickets | Teaching and review points |
| --- | --- | --- | --- |
| 0:00.000 | The journal-club claim | TH-01, TH-10 setup | One significant and one nonsignificant verdict lead a colleague to propose that the treatment worked differently. The claim is on screen at 0:11 and its connecting arrow is labeled “Assumption” at 0:17. The last question asks viewers how far apart the estimates might be. |
| 0:29.000 | Compare the trial effects | TH-01, TH-02, TH-05, TH-06 | A and B align at −5 percentage points. Widening B’s interval across zero changes its verdict. Each example ends with its own direct comparison. For C and D, the arrow’s origin moves from the null to the estimate from C. Both direct intervals include uncertainty from both trials. |
| 1:16.267 | Repeating a trial with one fixed effect | TH-03, TH-04 | New independent trials have the same population, protocol, sample size and underlying effect. The fourth dot falls inside the two-sided nonrejection region. The model predicts the frequency of discordant pairs. The first simulated trial’s own interval then supplies the standard-error ruler. |
| 2:14.600 | How much spread would sampling predict? | TH-07, TH-08 | Five intervals move on a common scale. The outer estimate pauses at −11 so its own interval can calibrate a six-point departure. B reaches −13 before its five standardized departures are squared and summed. Repeated five-trial forests each supply one point to the reference distribution. The histogram appears before the exact curve and frequencies. |
| 3:46.133 | What needs explaining? | TH-09, TH-10 | The opening diagram returns. The different verdicts in A and B follow from different precision at identical observed effects. The repaired argument compares observed spread with expected sampling variation. The closing distinguishes evidence for excess spread from evidence for a particular clinical cause. |

The 4:20 budget allowed time to inspect the crossing, the confidence intervals and the upper tails. The film contains five independently renderable chapters. The ten original tickets supplied the learning objectives. Their longer chapter boundaries, separate unequal-precision and latent-effect examples, and spoken calculation of a heterogeneity statistic were superseded by the approved cut.

## Independent numerical checks

All trial-level data are synthetic. Each effect is an intention-to-treat difference in 28-day sepsis mortality in percentage points. Negative values favor assignment to treatment. Trials are independent and standard errors are known in the normal model. NumPy and SciPy calculations using the fixtures reproduced the results below.

- B minus A is 0 with a 95% interval of [−7.07, 7.07]. D minus C is +9.0 with a 95% interval of [2.07, 15.93]. C and D each have a two-sided p-value of 0.07186.
- With a true effect of −5 and an SE of 1.7847, the critical estimates are ±3.49796. Seed 20261211 gives −5.83, −4.91, −5.47 and −3.25 for the first four trials. The first trial’s interval is [−9.33, −2.33]. The two-sided power rounds to 80% (0.80000096). The two independent ways to get one rejection each have probability 0.16 to display precision. The pictured 16 draws illustrate repeated trials. The pair probability comes from the model.
- Both five-trial collections have three significant benefits, two nonrejections, a fitted mean of −5 and a trial SE of 2.5. Those features persist throughout the motion. The first B estimate pauses at −11. Its six-point departure spans 2.4 of its own standard errors. The endpoint is −13. Its eight-point departure spans 3.2 SE and contributes 10.24 to the final Q.
- Independently centering each of 2,000 five-trial draws on its own fitted mean reproduced every Q. The 32 unit-width density bars integrate to 1. At Q = 3.2 and 25.6 the exact χ² reference with four degrees of freedom gives upper-tail probabilities of 52.49309468% and 0.00380987%. In this seeded simulation 1,030 and one collection respectively reached those values. The “four in 100,000” narration uses the exact reference.

## Reproducing the cut

Run the commands in the project README from this directory. The standalone statistical tests use only Python's standard library. The production build measures the narration, renders each chapter at its measured length, assembles both editions, and verifies their streams, chapter order, subtitles and decoded frames. Source, timing, recorded-audio and rendered-picture fingerprints protect the render and assembly caches. The bundled fonts and local narration permit an offline build with the pinned dependencies already installed. [Build instructions](README.md)

## What the learner review established

An independent AI reviewer took the role of a skeptical clinical trialist. The reviewer recorded a first impression after only the opening 25 seconds, then examined the captioned film in order at normal pacing. The reviewer used on-device speech recognition to check the delivered audio at the opening, C/D comparison, forest ruler and close. The review tested interpretation from the film alone.

| Question | What the reviewer recovered |
| --- | --- |
| What claim is the film examining? | By 0:25 the reviewer identified the unsupported step from different significance verdicts to a different treatment effect. They recognized severity and treatment timing as attempts to explain that assumption. |
| What do A/B and C/D show? | The reviewer gave the zero A/B difference and its uncertainty. For C/D they asked about D minus C, recovered +9 points and its interval, and explained why two nonsignificant verdicts can conceal evidence of a difference. |
| What happens when a fixed trial is repeated? | The reviewer distinguished the 20% chance that the next independent trial misses significance from the 32% chance that exactly one trial in a pair is significant. They identified the fourth draw and the SE of 1.78 points. |
| What do matching votes and averages conceal? | The reviewer scaled distances using the individual trial SEs, distinguished the fitted-mean comparison from the tests against zero, and interpreted both frequencies as conditional on the common-effect model. |
| What would support a clinical explanation? | The reviewer identified comparability, bias, understated uncertainty and genuine effect differences as possibilities. A claim about severity would require independent evidence that severity modifies the treatment effect. Such evidence can matter even when a common effect fits. |

The reviewer flagged a gap between the intermediate departure of 2.4 SE and the first final squared term of 10.24. The revision adds a 2.1-second hold on the outer trial’s final distance. Reviewing the delivered 4:20 file, the same reviewer could read the eight-point gap, 3.2 SE and squared contribution of 10.24 at 2:51–2:54 and distinguish them from the intermediate value. They also confirmed that the five moving dots reach the equation before the numerals appear and that the captions clear the plots and closing callback. Human learner comprehension and listening comfort remain unmeasured.

## Acceptance gates

| Gate | Result | Evidence from this cut |
| --- | --- | --- |
| G1 · Statistical accuracy | Pass | Thirteen standard-library statistical tests passed. Independent NumPy and SciPy calculations reproduced the intervals, critical values, fitted means, every simulated Q and both exact tails. |
| G2 · Teaching and scope | Pass | The independent first-time reviewer identified the challenged inference by 0:25 and answered all five transfer questions. Their observation about the changing outer distance led to the additional hold and the final squared-term readout. |
| G3 · Reproducible build | Pass | The locked environment check and all 46 tests passed. All five chapter previews and final picture tracks matched their input fingerprints. Isolated command-line checks detected 21 deliberate failures, including stale timing, damaged pictures and missing chapter indexes. Interrupting a caption burn preserved the prior package. |
| G4 · Visuals | Pass | All 50 authored reveals fit the safe area. Geometry checks found zero overlapping text boxes at those reveals or in simultaneous text dissolves. Review included 204 timecoded samples, native 1080p details and 640 × 360 views. All 7,800 frames were scanned. Seven low-luminance frames at 3:55.63–3:55.83 retained the turquoise connector and the question’s caption while the old text cleared. Native inspection confirmed the deliberate transition. The scan found zero isolated flashes, missing or stray captions, or plot elements in the caption band. Both editions played to the end at 1× without seeking. Dropped frames reported by the local player were captioned 6, clean 7. |
| G5 · Narration and accessibility | Pass | Both editions carry the same 48 kHz AAC. All 56 cues matched the authored speech and transcript. Measured AAC offsets were at most 60 ms at onset and 45 ms at offset. Frame rounding put the largest burned-caption offset at 66.7 ms. The minimum boundary correlation was 0.999. All 56 caption midpoints and 57 blank-gap midpoints passed. The smallest glyph-mask agreement was 0.99632. |
| G6 · Delivery | Pass | Both 1920 × 1080 H.264/AAC editions fully decoded at 30 frames/s. The delivery includes SRT, WebVTT, transcript, chapter start times and durations, contact sheet, verification receipts and checksums. Both movies contain the five matching chapter markers. |

The captions use at most two lines of 42 characters. Cue durations range from 1.735 to 5.495 seconds, with a maximum of 16.68 characters per second. The local macOS Samantha narration measured 140.5 words per minute during active speech and -18.02 LUFS integrated, with a true peak of -2.53 dBTP. Offline, unprompted recognition of the delivered audio matched 95.9%, 91.2%, 95.4%, 96.2%, 100.0% of tokens by chapter. The recognizer recovered the clinically important numbers and occasionally transcribed an ordinary word differently, including “width.” The local browser playback check was muted. It establishes continuous playback, while the speech checks use the encoded audio.

The visual review caught an overlapping precision label, crowded forest and density labels, and two closing-scale labels that met in the middle. A subsequent pass through the actual movie caught simultaneous incoming and outgoing text in shared positions. At 1:46, 2:34 and 4:09 the revised frames clear the old letters before the new ones appear. Each targeted check measured the unique bright pixels of both labels in 46 consecutive frames. The strongest simultaneous signal fell from 0.43–0.47 of full brightness in the prototype to 0.000 in the delivered cut.

The production environment used Python 3.11.18, Manim Community v0.19.0, FFmpeg 9.0.2 and the bundled Liberation Sans fonts. The build, narration, review media and speech recognition ran locally. The media files are ignored Git artifacts under `build/deliverables/`.

| Edition | SHA-256 |
| --- | --- |
| Clean narrated MP4 | `ca43948a0b9aae7d696cf422e82f0ef5d6476ab2c8dd559c3ddba5d4c376848c` |
| Burned-caption MP4 | `78eec1f85313c17c89be16ffde1be2c83a80810ad6334513d065de03c422f6a6` |
