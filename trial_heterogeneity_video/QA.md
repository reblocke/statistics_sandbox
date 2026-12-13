# Verification of the trial heterogeneity explainer

The five-chapter film runs **5:34.000** and contains **653 spoken words**. This is 51.0% shorter than the original 11:21.67. The previous cut ran 5:40 and used 729 words. This revision moves both counterexamples into the first minute and gives the dispersion example 1:58.33. At the existing narrator speed, the worked comparisons and prediction pauses put the cut four seconds over the 5:30 target and six seconds below the limit.

## Scope and chapter timings

| Film time | Original tickets | What the viewer sees |
| --- | --- | --- |
| 0:00–1:05 | TH-01, TH-02, TH-06 setup | Trial verdicts and two possible clinical explanations appear before the estimates. A and B line up at −5 points. Widening B’s interval changes its verdict. C and D both have p = 0.072, yet their estimates are nine points apart by 0:56. |
| 1:05–2:08 | TH-03, TH-04 | The same protocol produces 16 estimates around one fixed effect. Each dot represents an entire trial. A one-standard-error ruler sits on the sampling distribution. A separate row shows the first trial’s 95% interval. The 32% calculation gives the chance of exactly one rejection in a pair of independent trials with 80% power each. |
| 2:08–2:53 | TH-05, TH-06 | Moving the start of an arrow from zero to trial C changes the comparison. The interval for D minus C is [2.07, 15.93] points. For B minus A it is [−7.07, 7.07] points. Both intervals use the uncertainty of both independent trials. |
| 2:53–4:51 | TH-07, TH-08 | B’s estimates spread apart with their intervals while the vote count, pooled effect, trial SE and fitted-mean SE stay visible. Equal four-point departures illustrate the role of precision. Two new sets of five independent trials each contribute one Q value. The simulated histogram appears before the exact model curve and both upper-tail frequencies. |
| 4:51–5:34 | TH-09, TH-10 | A separate example moves underlying effects while preserving each estimation error. Hiding the effects leaves estimates and intervals. The close returns to illness severity and treatment timing, considers bias and underestimated uncertainty, and asks what independent evidence supports the proposed cause. |

## Numerical checks

All examples use synthetic trial-level estimates of the intention-to-treat effect on 28-day mortality. The scale is treatment minus control in percentage points. A negative difference favors treatment. The trial estimates are independent and their standard errors are known in the examples.

- Independent NumPy and SciPy calculations reproduced the two contrast intervals and both fitted means of −5 points. Each collection has three rejections for benefit, a trial SE of 2.5 points and a fitted-mean SE of 1.1180 points. The forest animation preserves these features throughout the transition.
- With the generating effect fixed at −5 and SE at 2.5, seed `20261212` produces 2,000 independent five-trial sets. The first two fitted means are −3.630 and −7.250. Their Q values are 4.393 and 3.049. An independent calculation using the within-set means matched all 2,000 fitted means and Q values. The unit-width density bars integrate to 1 on the displayed scale of 0–32.
- For Q = 3.2 and 25.6, the exact upper tails of χ² with four degrees of freedom are 52.49309% and 0.00380987%. Those are the source of the spoken frequencies “about half” and “about four in a hundred thousand.” In the seeded simulation, 1,030 of 2,000 sets reached the first value and one reached the second. The simulation illustrates the expected spread. The exact model supplies the rare-tail frequency.

## Independent clinical interpretation

An independent AI reviewer took the role of a skeptical clinical trialist. The reviewer inspected decoded frames from all five chapters in sequence, sampled the motions and used on-device speech recognition on the exported audio before answering. Human listening comfort and comprehension were unmeasured.

| Transfer question | What the reviewer could explain from the film |
| --- | --- |
| Do the different A/B verdicts establish conflict? | At 0:22–0:39, both dots stay at −5. At 2:42–2:51, the zero observed gap comes with an interval wide enough to include clinically important differences. |
| Are C and D concordant because both are nonsignificant? | At 0:51–1:04 their estimates point in opposite directions. At 2:20–2:40 the direct +9-point contrast and its interval give the relevant comparison. |
| Why can an identical protocol produce different results? | At 1:05–2:07 new patients and independent randomization produce different trial estimates. The standard error quantifies this variation. The 32% result describes exactly one rejection in an independent pair at 80% power per trial. |
| How would you recognize more spread than sampling predicts? | At 3:30–3:51 each departure is measured from the fitted mean in its own SE units. At 4:30–4:50 the model frequently reaches A’s Q and very rarely reaches B’s. The interpretation depends on comparable questions and credible SEs. |
| When is a biological explanation justified? | At 4:52–5:20 the observed intervals leave the cause open. A biological explanation needs independent evidence that the proposed factor changes the effect. Such evidence can also matter when one common effect fits. |

The reviewer identified a risk in the paused tail figure. The adjacent “2,000 simulated collections” heading could make the rare percentage look like a count from the simulation. The revised figure labels the histogram’s sample size and identifies the exact model as the source beside each probability. The reviewer revisited 4:28–4:46 in the final MP4 and could distinguish the histogram, exact curve and both probabilities at 1920×1080 and 640×360. The audio track matched the first reviewed export byte for byte.

## Production corrections

- The opening now shows the reported verdicts before revealing either pair of estimates. Prediction pauses precede each answer. The direct comparison waits until viewers have seen how far repeated estimates can move around a fixed effect.
- Two headings in the simulation prototype crowded adjoining labels. The shared chapter title also crowded its context line in three chapters. Both spacings were changed. The geometry check runs against the measured narration clock, and a regression test checks the opening title against the context and divider.
- At 1:52 the label for the first trial’s interval and its left end cap were inspected at native HD resolution. They remain distinct, with 16 pixels of horizontal clearance in the layout. The two tail readouts at 4:42 occupy separate columns. The right tail stays on the original scale.
- The four-point example names the more precise estimate in the audio and reveals each SE count on its own cue. Four captions now break between complete sentences at the same cue times.

## Six acceptance gates

| Gate | Result | Evidence from the final delivery |
| --- | --- | --- |
| G1 · Statistics | Pass | All 12 standard-library statistical tests passed. Independent normal and chi-square calculations reproduced the contrasts, the forest invariants, both tails and the 2,000 within-set Q values. |
| G2 · Pedagogy and scope | Simulated review passed | The reviewer answered all five transfer questions and rechecked the revised tail figure in the captioned export. The five chapters cover the ten original tickets. |
| G3 · Engineering | Pass | The locked offline environment check and all 41 tests passed (Python 3.11.18, Manim Community v0.19.0, FFmpeg 9.0.2). All five narrated previews, both preview editions and both HD editions built locally. Ten decoded HD picture samples matched the intended chapter tracks. All 21 deliberately invalid command-line inputs were rejected in an isolated copy. |
| G4 · Visuals | Pass | The layout check found no text intersections at 48 marked reveals. The timecoded strips cover 222 samples. All 10,020 frames were scanned for missing or stray captions, figure content in the caption band, caption intrusions and isolated flashes. None were detected. The 9 low-luma frames beginning at 329.13 s occur in the closing-title fade. Both HD editions played at 1× to the end in a muted local browser with zero seeks or dropped frames. Speech checks used the decoded AAC. |
| G5 · Narration and accessibility | Pass | The two editions have identical 48 kHz AAC narration. All 71 sidecar cues match the script and transcript. Onset and offset checks against the AAC were within 60 ms for both sidecar and burned captions. All 71 cue midpoints and 72 blank-gap midpoints passed. The visible text matched each cue (minimum glyph Dice 0.99592). The longest line has 42 characters, with up to two lines per cue, 16.02 characters/s maximum and cue durations of 1.245–5.935 s. Narration measured -17.96 LUFS integrated and -3.04 dBTP. |
| G6 · Delivery | Pass | Both 1920×1080, 30 fps H.264/AAC editions decoded to completion. Five embedded chapter markers match the index and both subtitle formats parsed. The SHA-256 checks passed for every listed delivery file, including both MP4s, subtitles, transcript, chapter files, contact sheet and verification receipts. |

The isolated regression checks covered shortened holds and pauses, stale chapter pictures, incorrect chapter indexes and a replacement picture stream carrying the same AAC. Interrupting the caption burn preserved the previous package. Selecting chapter 02 alone yielded the same speech transcript as the full-film check at 1:05.

The installed Samantha voice used the preceding cut’s settings (137 requested words/min and tempo 0.84). Active speech measured 139.1 words/min. Unprompted on-device recognition recovered the directions of effect, 32%, both Q values and the rare-tail frequency. Literal token agreement ranged from 90.7% to 100.0%. It occasionally merged a trial letter with an adjoining word. The trial labels and the full spoken text are also available on screen and in the sidecars.

The project’s `README.md` gives the rebuild and review commands. The local `build/deliverables/` folder contains `SHA256SUMS`, `verification.json`, `sequence-scan.json`, `layout-check.txt`, `asr-delivered.json`, `negative-checks.json` and `playback.json`. The timecoded strips and sample index are in `build/review/final/`.
