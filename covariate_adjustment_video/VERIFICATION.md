# Verification of the equal-baseline film

The five-chapter film runs **2:54.967** at 1×. It contains 579 spoken words in 45 cues and 5,249 frames. The measured active speaking rate is **221.2 words per minute**. Source commit `d6a806906151af283763a0a999fa90542b5bf6dd` identifies the production source. Both versions of the current movie use the same AAC stream. [Release identity](evidence/equal-baseline/release.json) · [Delivery checksums](evidence/equal-baseline/delivery.sha256)

| Chapter | Viewer’s question | Seconds |
|---|---|---:|
| 01 | Can precision improve when both groups start alike? | 0.000–31.300 |
| 02 | Why can we subtract a forecast gap? | 31.300–51.767 |
| 03 | How much do the six estimates vary? | 51.767–85.467 |
| 04 | How does explained variance change precision? | 85.467–141.333 |
| 05 | Could either analysis rule out a 1 g/dL rise? | 141.333–174.967 |

## Statistical checks

- Both arms have a mean baseline forecast of 7.75 g/dL. The outcome means are 8.75 and 7.75. The residual means are 1.00 and 0.00. The treated range shrinks from 1.3 to 0.2 g/dL and the usual-care range from 0.9 to 0.4. Independent measurements of the two rulers in the delivered picture confirm the same horizontal scale. [Decoded measurements](evidence/equal-baseline/geometry.json) · [Opening frames](evidence/equal-baseline/opening.jpg)
- Across the six equally probable assignments, the exact treatment-estimate variances are 5/12 and 1/30 (g/dL)², giving standard errors of 0.64550 and 0.18257 g/dL. Both means are +1.00 g/dL. AD stays fixed. AC moves from +0.8 to +1.3, farther from +1. The companion gives the separate one-draw variance estimates of 5/8 and 1/20 and the boundary for designs that enforce balance in every draw. [Independent enumeration](evidence/equal-baseline/statistical-oracle.json) · [Companion](evidence/equal-baseline/COMPANION.md)
- In the separate continuous-outcome planning model, the remaining 50% of within-arm variance leaves 50% of the treatment-estimate variance at fixed enrollment. The SE ratio is √0.50. The adjusted and unadjusted SEs match at 1,000 and 2,000 patients respectively. At 75% explained, the SE ratio is 0.50 and the corresponding unadjusted enrollment is 4,000. Pixel measurements verified both parts of the variance bar, the residual copy and the SE bar during recruitment. [Variance and enrollment frames](evidence/equal-baseline/variance.jpg) · [Decoded measurements](evidence/equal-baseline/geometry.json)
- For the hypothetical sepsis trial, 35% − 30% gives a +5 percentage point forecast difference. The observed difference is 29% − 30% = −1 point. Subtracting the forecast difference gives −6 points on the marginal 28-day risk-difference scale. A second picture review caught the prior planning table behind the sepsis data. The final cut clears that table, and the decoded sepsis states were checked for leftover labels. [Sepsis transition](evidence/equal-baseline/sepsis-transition.jpg) The separate transfusion trial has two zero estimates. The wide two-sided 95% interval includes +1.00 g/dL. The adjusted interval excludes rises of that size and allows −0.85 to +0.85, including zero. The endpoint labels, point centers and +1.00 reference were read from the final frames. [Statistical checks](evidence/equal-baseline/statistical-oracle.json) · [Closing frames](evidence/equal-baseline/closing.jpg)

## Picture, pace and speech

The equal baseline means appear on the first frame. The raw +1.00 appears at 7.067 s. The adjusted +1.00 is identified at 28.267 s, with its cue ending at 30.380 s. All 51 marked reveals were matched to their cues and decoded pictures. [Reveal timing](evidence/equal-baseline/reveal-timing.json)

The new opening takes 31.30 seconds at 1×. The previous opening takes 34.33 seconds at 1.6×. At those playback rates their active speech measures 214.7 and 202.7 words per minute, respectively. Native-speed playback covered the joined narrated prototype and the complete corrected film. [Pace comparison](evidence/equal-baseline/pace-comparison.json) · [Prototype playback](evidence/equal-baseline/prototype-playback.json) · [Final playback](evidence/equal-baseline/playback.json)

Review of the first render exposed an ambiguous use of “distance,” a title that briefly broke into overlapping letters, and an enrollment display that answered its question early. The revised cue says “above or below.” Labels change as intact words. The enrollment ruler stays at its 1,000-patient reference throughout the question, then moves with the answer. The corrected 1080p check measured all 136 frames in the question. [Before and after](evidence/equal-baseline/revisions.jpg) · [Independent viewing notes](evidence/equal-baseline/editorial.md)

All 5,249 frames of the clean and captioned pictures were compared. Captions allow two lines of up to 42 characters, 1–6 seconds per cue and at most 17 characters per second. Written quantities and concise phrases are checked against the authored caption text, and the transcript preserves the spoken wording. The maximum audio-envelope lag across all 45 cues was 0 ms. The two encodes share identical audio, with a true peak of -2.89 dBTP. Unprompted offline speech recognition produced chapter token-match scores of 0.847–0.956. The recognizer can mishear decimals, units and group letters. [Media checks](evidence/equal-baseline/verification.json) · [All-frame scan](evidence/equal-baseline/sequence-scan.json) · [All-cue synchronization](evidence/equal-baseline/final-all-cues.json) · [Delivered speech recognition](evidence/equal-baseline/asr-delivered.json) · [Clinical excerpts](evidence/equal-baseline/key-phrases.json)

## Reproducibility and audience evaluation

Two local builds produced the same ten delivery-file checksums, including both 1080p/30 H.264 movies. Each delivery passed a fresh decode and checksum check at its installed path. The two 4:33 editions and the 6:35 and 8:05 editions retained their original checksums and passed their own arithmetic and reveal replays. The complete suite passed 65 tests. [Qualification commands](evidence/equal-baseline/qualification.txt) · [Archive checks](evidence/equal-baseline/archive-checks.json) · [Previous 4:33.967 report](VERIFICATION-signposted.md)

The physician pilot is prepared for three to five trial readers. No physician took the pilot as part of this release. Human comprehension and preference for the faster cadence remain unmeasured. [Pilot and scoring key](evidence/equal-baseline/LEARNER-PILOT.md)
