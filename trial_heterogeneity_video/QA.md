# Verification of the trial heterogeneity explainer

The narrated film runs **4:27.467** across five chapters, with 554 spoken words. Both trial results appear on frame one, about 30 seconds earlier than in the preceding cut. The colleague first proposes a clinical explanation at 0:19. The revision adds 7.5 seconds while preserving the pauses for comparing estimates, measuring dispersion and reading the tails.

## Chapter guide

| Start | Chapter | Original tickets | What the viewer sees |
| --- | --- | --- | --- |
| 0:00.000 | Two sepsis trials at journal club | TH-01, TH-10 setup | A and B both estimate five fewer deaths per 100 treated. Their complete intervals are visible before the significance labels. Only A’s interval excludes zero. A colleague then asks whether sicker patients in A benefited more. |
| 0:28.600 | Which pair needs an explanation? | TH-01, TH-02, TH-05, TH-06 | The opening plot stays in place for B minus A. A second pair is introduced at 0:39. Despite matching nonsignificant verdicts, C estimates 4.5 fewer deaths and D estimates 4.5 more per 100. The direct interval shows why that gap merits investigation. |
| 1:16.767 | Repeating a trial with one fixed effect | TH-03, TH-04 | The question about a fixed effect leads into independent repetitions. Trial four misses significance. The first trial’s interval supplies a standard-error ruler. |
| 2:15.100 | How much spread would sampling predict? | TH-07, TH-08 | Two collections of five trials match in votes, average and precision. The upper limit of trial 3 is labeled −0.1 percentage points. As the estimates in B separate, the outer trial’s interval calibrates its distance from the mean. Repeating the experiment supplies the reference distribution. |
| 3:48.267 | What needs explaining? | TH-09, TH-10 | Returning to the actual pairs separates a change in an estimate from a change in how unusual the gap appears. The requested statement about chance begins at 4:10.74. The last line is “Establish the phenomenon before explaining it.” |

The two observed intervals stay visible while a highlight traces each width. This replaces the earlier replay that temporarily assigned A’s precision to B. The five-chapter cut groups the original ten objectives and omits separate unequal-precision and latent-effect demonstrations.

## Scientific checks

All examples use synthetic data. Effects are intention-to-treat risk differences in 28-day mortality, calculated as treatment minus control in percentage points. The trials are independent and the normal model uses known standard errors. The two direct comparisons use the sum of the trials’ variances.

| Pair | Individual results | Direct comparison and interpretation |
| --- | --- | --- |
| A and B | Both −5.0. The 95% intervals are [−8.9, −1.1] and [−10.9, +0.9]. | B minus A is 0.0, with a 95% interval of [−7.1, +7.1]. Precision explains the different verdicts. Differences in the underlying effects remain compatible with the data. |
| C and D | −4.5 and +4.5. Their 95% intervals are [−9.4, +0.4] and [−0.4, +9.4]. | D minus C is +9.0, with a 95% interval of [+2.1, +15.9]. A common effect fits this pair poorly. Attributing the gap to treatment timing would require separate evidence. |

With 80% power per independent trial, the model gives a 32% probability of exactly one significant result in a pair. Both five-trial collections average −5 points, contain three significant benefits and have individual standard errors of 2.5 points. The extreme estimate in B pauses 2.4 standard errors from the mean before ultimately reaching 3.2, contributing 10.24 to Q. NumPy and SciPy reproduced the direct intervals, all 2,000 simulated Q values and the exact model frequencies. For Q values of 3.2 and 25.6, the respective frequencies of at least that much spread are 52.4931% and 0.00381%.

## What the rendered review changed

An independent AI reviewer viewed the first 25 seconds before reviewing the rest of the narrated film. From the opening alone they recovered the outcome, both estimates, the different verdicts and why a colleague raised severity. They selected C/D for investigation using the direct interval and explained the repeated-trial and five-trial examples using their sampling models.

The review identified a confidence limit that visually met zero, crowded labels in the closing graphic, and a wording error about uncertainty. The corrected frames highlight the upper limits in row 3 of both forests and print their value. The closing distinguishes bias, which can shift estimates, from understated uncertainty, which makes the same observed gap appear rarer. The two labels under the closing continuum have 216 pixels of separation at 1080p. A final adjustment kept the clinical question visible while the closing summary appeared. The reviewer checked this transition in the delivered picture and verified the closing narration against the encoded speech. Human learner comprehension and listening comfort have not been measured.

## Acceptance gates

| Gate | Result | Evidence |
| --- | --- | --- |
| G1 · Statistical accuracy | Pass | All 13 standard-library statistical tests passed. Independent calculations reproduced the displayed intervals, five-trial dispersion and conditional tail frequencies. |
| G2 · Teaching and scope | Pass | The first-time reviewer explained both pairs, ordinary variation across independent repetitions, excess dispersion among five trials and why a clinical explanation needs its own evidence. They rechecked the corrected closing transition in the delivered movie. |
| G3 · Reproducible build | Pass | The locked environment and all 47 tests passed. Both assemblies matched the current picture fingerprints for all five chapters. Isolated copies detected 21 deliberate production failures. Interrupting the caption burn preserved the prior package. |
| G4 · Visuals | Pass | The geometry check found zero text collisions at 47 reveals and through simultaneous text fades. Review covered 198 timecoded samples, native 1080p and 390-pixel-wide views. Across all 8,024 frames, the scan found no dark gaps, isolated flashes, or plot marks in the caption band. Seven targeted text replacements showed no simultaneous old and new lettering. |
| G5 · Narration and captions | Pass | Both editions contain identical 48 kHz AAC. All 56 cues match the script. The largest measured AAC onset and offset discrepancies were 60 and 45 ms. The largest burned-caption discrepancy was 66.7 ms. All 56 cue midpoints and 57 blank-gap midpoints passed. |
| G6 · Delivery | Pass | Both 1920 × 1080 H.264 editions fully decoded at 30 frames/s and played to the end at 1× without seeking. Five embedded chapters match the chapter index. SRT, WebVTT, transcript, chapter times, contact sheet and SHA-256 inventory accompany the films. |

The local Samantha voice measured 141.4 words per minute during speech, −17.99 LUFS integrated and −2.54 dBTP true peak. Each caption fits in two lines of at most 42 characters. Cues last 1.735–5.785 seconds and reach 16.79 characters per second. Offline recognition of the encoded audio matched 89.6% to 100% of tokens across chapters. The recognizer sometimes joined trial letters with adjacent words in the opening. It recovered every word of the closing chapter. Both editions played without dropped frames in the muted browser check. The audio checks used the encoded narration.

## Reproduction and local files

The pinned build used Python 3.11.18, Manim Community 0.19.0 and FFmpeg 9.0.2. Run `uv run --locked --offline python scripts/build.py build --jobs 2 --decode` from this directory, then use the layout and frame-review commands in the README. The measured narration drives both movies, the captions, transcript and chapters. Final media and machine-readable receipts are in `build/deliverables/`. [Build instructions](README.md)

| Local edition | SHA-256 |
| --- | --- |
| Clean narrated MP4 | `c8a8191c5c10850cd4c02c8b6232174da103b6055a2f031d4278370c47c2d817` |
| Burned-caption MP4 | `11babd6a69fb3822e203cf1488c919339318de032b988d4b0a617e946f9c82d9` |
