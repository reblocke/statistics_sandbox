# Verification of the 5:40 trial heterogeneity explainer

The film runs **5:40.000** in five chapters. It replaces an 11:21.667 cut, a 50.1% reduction. The local Samantha voice speaks 729 words at 142.3 words/min during speech. The change in runtime comes from merging the paired examples, removing the probability tree and per-row arithmetic, and shortening repeated explanations and holds. The three counterexamples retain their original data and inferential assumptions.

## Scientific and visual review

| Film time | Original tickets | Finding in the final render |
| --- | --- | --- |
| 0:00–0:42 | TH-01/02 | Both estimates open at −5 percentage points. Widening B’s interval moves its endpoint across zero while its dot stays fixed. The final labels and p-values occupy separate rows. |
| 0:42–1:39 | TH-05/06 | Both C and D have p = 0.072. Their individual intervals overlap. On the direct comparison axis D−C is +9 points with a 95% CI of [2.07, 15.93]. B−A is 0 with a CI of [−7.07, 7.07]. The values sit in a separate column from the intervals and zero line. |
| 1:39–2:31 | TH-03/04 | The first 16 seeded estimates vary around one true effect. The one-standard-error ruler belongs to the sampling distribution. A separate study interval extends about two standard errors either side of its estimate. The 32% result shows both ways that exactly one independent trial can reject at 80% power. |
| 2:31–4:38 | TH-07/08 | B’s estimates and intervals move together. Each collection retains three rejections for benefit, two nonrejections, a fitted mean of −5 points, a trial SE of 2.5 points and a fitted-mean SE of 1.12 points. The largest departures are 1.2 and 3.2 SEs. Q values of 3.2 and 25.6 have respective upper-tail areas of 52.5% and 0.00381% under the stated model. The two percentage labels, their explanations and the caption have separate space. |
| 4:38–5:40 | TH-09/10 | A separate hypothetical example shows underlying effects as diamonds, estimates as dots and signed estimation error as the connector. Moving a row preserves its error. The hidden quantities fade before the clinical appraisal. The close leaves the causes of excess dispersion open and allows independent biological evidence to motivate hypotheses. |

The independent clinical-trialist review was AI-simulated. It prompted a motivating question in the first ten seconds, an on-screen calculation for 32%, a spoken explanation of the four degrees of freedom, and an explicit introduction to the separate closing example. A second review inspected the direct contrasts, power calculation, Q readouts and closing-example label on the captioned 1080p export. The film uses synthetic trials throughout. Human audience comprehension was not measured.

## Code review repairs

1. **Stale timing.** Each measured narration receipt now includes the SHA-256 digest of its authored source. Standalone assembly and verification reject receipts after a hold or an internal question pause changes, including edits that shorten the interval. They also reject older receipts without the digest. The normal build remeasures the changed chapter.
2. **Missing burned captions.** Verification decodes both pictures and checks the visible caption pixels at all 81 cue midpoints and 82 blank-gap midpoints. Substituting the delivered clean MP4 for the captioned MP4 failed at 0:02.333. An FFmpeg regression covers 82 cues and 83 gaps. The separate full-frame scan checks the transition boundaries and the actual caption lettering. The final line breaks keep “collection B” and the full denominator “a hundred thousand” together.

Seven isolated command-line negative checks exercised these errors against copies of the delivery inputs. The approved outputs passed the same verifier. The cases and exit statuses are in `negative-checks.json`.

## Six acceptance gates

| Gate | Result | Evidence |
| --- | --- | --- |
| G1 · Statistics | Pass | Ten standard-library tests check the original numerical fixtures, threshold boundary, contrast variance, deterministic draws, power, weights and Q. Independent SciPy calculations reproduced the plotted intervals, both Q values and their upper tails of 52.49309% and 0.00380987%. |
| G2 · Pedagogy | Simulated review passed | The table maps all ten original scene tickets to the five-chapter cut. The three counterexamples build to a graded assessment of compatibility under a common-effect model. The closing example distinguishes dispersion from its possible causes. |
| G3 · Engineering | Pass | All 29 tests passed using Python 3.11.18 and Manim Community v0.19.0. All five standalone narrated previews, the assembled preview, final chapter tracks and both final MP4s built locally. Ten decoded picture samples matched the intended standalone chapters. |
| G4 · Visuals | Pass | The review strips cover 212 timed reveals, transitions and caption samples. The final scan examined 10,200 consecutive frames. It found no missing or stray captions, chart content in the caption band, intrusion from captions into the figures, or isolated flashes. The 9 low-luma frames at 5:33.8 occur during the fade into the closing title. Both exports played from start to finish at normal speed in a local browser, with zero seeks and zero dropped frames. |
| G5 · Audio and accessibility | Pass | All 81 cues match the script, SRT, WebVTT and transcript. The longest line is 42 characters, with a maximum of two lines, 16.54 characters/s and 1.715–5.695 s per cue. The rendered lettering matched the authored lines in all 81 cues (minimum Dice overlap coefficient 0.99634). Both edges of all 81 cues were checked against the delivered AAC. The worst absolute offsets were 60 ms for the sidecars and 61.7 ms on the 30 fps picture. Narration measured −18.03 LUFS integrated and −3.23 dBTP. |
| G6 · Delivery | Pass | Both MP4s fully decoded with exit 0 at 1920×1080, 30 fps, H.264 and identical 48 kHz AAC. The five embedded chapter markers match the index. FFprobe parsed both subtitle formats and the delivery hashes verified. |

Offline speech recognition confused the singular words “diamond” and “dot” in an early render. The closing now names the diamonds and dots in separate sentences. The unprompted check of the final AAC used local English Whisper weights. The recognizer recovered the five-percent cutoff, the nine-point contrast, 32%, both Q values and their natural-frequency interpretation, and the labels “diamonds” and “dots.” Literal token agreement ranged from 87.8% to 97.8% across chapters. The recognizer sometimes changes punctuation, number formatting and word inflections. The authored words are available in both subtitle files and the transcript.

The exports and their checksums are in `build/deliverables/`. That directory also contains `verification.json`, `sequence-scan.json`, `asr-delivered.json`, `negative-checks.json`, `playback.json` and the contact sheet. The timecoded strips and their frame index are in `build/review/final/`. The README contains the build and verification commands. The locked environment check also passed.
