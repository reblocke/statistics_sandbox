# Verification of the question-led covariate adjustment film

The five chapters run **4:33.967**, 0.667 seconds longer than the preserved **4:33.300** edition. The film has 554 narrated words and 65 caption cues. Both movies carry the same narration. [Release record](evidence/signposted/release.json) · [Matched frames from the two editions](evidence/signposted/edition-comparison.jpg) · [Previous edition’s verification](VERIFICATION-4m33.md)

| Start | Chapter |
|---|---|
| 0:00.000 | Can the same patients give a more precise estimate? |
| 0:54.933 | Could a bad forecast bias the comparison? |
| 1:32.233 | If the average stays right, what gets more precise? |
| 2:44.733 | How many more patients would we need for that precision? |
| 3:56.533 | Could mean hemoglobin rise by 1 g/dL? |

## Opening and pacing

The trialist’s question and the four observed outcomes appear on frame zero. The picture identifies hemoglobin as a worked transfusion example. Baseline and follow-up are visible together at 14.500 s. The film names covariate adjustment as the first patient’s trajectory moves. The signed residual means precede the +0.90 g/dL contrast, which appears at 49.967 s. The voice completes it at 53.580 s. In all, 58 settled picture states were checked against the spoken cues. [Opening pictures with captions](evidence/signposted/opening.jpg) · [Spoken cues and picture timing](evidence/signposted/reveal-timing.json)

The first joined preview revealed two headings that briefly turned into scrambled letters during transitions. The revised opening changes to the intact method name as patient A moves. The bias question stays readable while the outcomes disappear. The full-frame scan also found nine near-black frames between the patient table and the six assignments. Keeping the question visible until the plot heading appears removed that interruption. The original and revised first-three prototypes were replayed at normal speed. The final review also examined the four cuts and the closing inference with the sound off. [First prototype playback](evidence/signposted/prototype-before-playback.json) · [Revised prototype playback](evidence/signposted/prototype-playback.json) · [Transition frames before and after](evidence/signposted/table-transition.jpg) · [Editorial review](evidence/signposted/editorial.md)

## Statistical and visual checks

The exact enumeration of all six assignments gives an average of +1.00 g/dL under each of the three fixed adjustment rules. Their variances are 5/12, 1/30 and 53/30 (g/dL)². The once-adjusted AC and BD estimates move farther from the truth. Tracking the dots and spread indicator through three animations checked the rendered motion against those estimates. [Independent arithmetic](evidence/signposted/statistical-oracle.json) · [Six-assignment motion measurements](evidence/signposted/decoded-transition-1080p.json)

In the balanced continuous-outcome illustration, R² = 0.50 leaves half the treatment-estimate variance and √0.50 ≈ 0.707 of its standard error. The two bars start at 1.00. Only the adjusted bar shortens at fixed enrollment. Increasing only unadjusted enrollment from 1,000 to 2,000 then matches its width. The equal-enrollment ratio label clears when enrollment starts changing. The written comparison also checks R² = 0.75, standard-error ratio 0.50 and an unadjusted enrollment of 4,000. [Three enrollment states](evidence/signposted/matching-precision.jpg) · [Measurements from decoded clinical plots](evidence/signposted/clinical-geometry.json) · [Statistical companion](evidence/signposted/COMPANION.md)

The sepsis arm forecasts differ by 35% − 30% = +5 percentage points. Observed risks differ by 29% − 30% = −1 point, giving a fixed-score estimate of −6 points. This chapter identifies the marginal 28-day mortality risk difference, prespecification and uncertainty appropriate to the estimator and design. [Independent arithmetic](evidence/signposted/statistical-oracle.json) · [Transcript](evidence/signposted/transcript.md)

The final trial compares liberal and restrictive transfusion at 24 hours. Both estimates are zero. Its unadjusted 95% interval [−1.20, +1.20] g/dL contains the prespecified +1.00 rise. The adjusted interval [−0.85, +0.85] excludes rises of that size, while smaller rises, decreases within the interval and zero remain compatible. In the first preview the zero label touched the threshold label. Shortening the zero label and centering the threshold text separates them in the final muted picture. [Wide and contracted intervals](evidence/signposted/closing-intervals.jpg) · [Measurements from decoded clinical plots](evidence/signposted/clinical-geometry.json)

## Sound, captions and delivery

Both 1920 × 1080, 30 fps H.264 movies decoded completely. Native-rate playback covered 8,219 frames and saved 92 ordered pictures. The all-frame scan found 0 changed pixels above the caption band and no flagged flashes, blanks or caption intrusions. [Native playback](evidence/signposted/playback.json) · [All-frame scan](evidence/signposted/sequence-scan.json) · [Independent viewing notes](evidence/signposted/observed-frames.json)

All 65 delivered speech windows matched their source recordings with maximum absolute lag of 0 ms on a 5 ms grid. The greatest absolute difference at the sampled subtitle boundaries was 45 ms. The maximum caption rate was 16.72 characters/s. Integrated loudness was -17.99 LUFS and true peak was -3.10 dBTP. Whole-chapter speech-recognition token agreement by chapter was 97.2%, 96.0%, 97.7%, 91.6%, 75.4%. [Waveform comparisons](evidence/signposted/final-all-cues.json) · [Recognition and authored transcript](evidence/signposted/asr-delivered.json) · [Media properties](evidence/signposted/verification.json)

In the first sound check, the recognizer twice rendered “five-point forecast gap” as “5.4 cast gap.” The final narration says “The forecast gap is five points. Subtract five from minus one.” The whole-chapter recognizer also misheard “hemoglobin” and cut off the final sentence in chapter 5. In separate unprompted excerpts of the delivered AAC it recovered the sepsis subtraction, the full 24-hour hemoglobin question, the +0.85 upper limit and the statement about smaller rises, zero and decreases. [Before the voice edit](evidence/signposted/before-phrase-asr.json) · [Final clinical speech excerpts](evidence/signposted/asr-key-phrases.json)

Two local builds produced identical hashes for all ten delivery files. Both were validated again at their installed paths. All 60 automated tests passed. The three previous editions passed their own decode, checksum, arithmetic and reveal checks. [Delivery checksums](evidence/signposted/delivery.sha256) · [Reproduction and test results](evidence/signposted/qualification.txt) · [Archive checks](evidence/signposted/archive-checks.json)

- [ ] Physician teach-back and human listening assessment. The pilot includes the purpose of the opening hemoglobin example and the interpretation of the final trial. Audience retention and comprehension require viewer observations. [Pilot and scoring key](evidence/signposted/LEARNER-PILOT.md)
