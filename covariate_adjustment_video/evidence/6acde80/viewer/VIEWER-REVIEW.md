# Independent clinical viewer review

The 8:05.700 captioned film presents the adjusted estimate by 0:29.58. The first four chapters keep the same patients and carry the same scale across the precision and overadjustment examples. The final chapter asks which clinically important effects the intervals can exclude. The narrower interval remains compatible with smaller benefit, harm and zero effect.

## Pictures and clinical interpretation

| Film time | Observed in the delivered picture and captions |
|---|---|
| 0:09–0:36 | The observed hemoglobin contrast is −0.1 g/dL. At 0:25.25 the arrow spans the −1.0 forecast to the −0.1 observed contrast and reads +0.9 g/dL. Both randomized arm means return to the picture. |
| 0:55–1:59 | Reversing the treated pair swaps the group forecast means. The three reverse pairs cancel. The fixed multiplier, the role of random assignment and the assumptions for the mean assignment effect appear in sequence. |
| 2:14–3:49 | The potential outcome picture establishes the known +1.0 truth. The AB draw moves nearer. The AC draw crosses the truth from +0.8 to +1.3 at 3:04.45, with its numeric label clear of the truth guide. Each row has six equally likely positions, including ties. The two means coincide. At 3:44 only the unadjusted row displays its SD of 0.65. At 3:49 the adjusted row gains its SD of 0.18 g/dL. Each caption names the row being discussed. |
| 3:57–4:29 | The old dot positions and numeric axis persist across the chapter cut. Tripling the correction spreads the adjusted estimates to SD 1.33 g/dL. The mean remains +1.0. |
| 5:07–5:35 | The sepsis table shows the +5 percentage point forecast gap and −1 observed gap in separate rows. At 5:29.95 the leftward change reads −6 percentage points. Its arm symbols, column headings and mortality contrasts remain legible together. |
| 5:59–6:51 | The same fixed rule applies in two draws. Under outcome fitting, each draw can yield its own coefficients. The protocol example identifies baseline predictors, the marginal 28-day risk difference and uncertainty appropriate for the estimator and design. |
| 6:55–8:05 | The film identifies a separate mortality trial. Its two point estimates are zero. The ±5-deaths-per-100 thresholds appear before the intervals of [−6, +6] and [−4.2, +4.2]. Both sides of each interval and the clinical thresholds remain visible with the question and answer. |

## Media evidence

The final captioned MP4 has SHA-256 `3060df386a71641b21fe45c3a816f215cd74a6ca755cf9ec10c9e0aef2935ce7`. FFprobe reported 14,571 H.264 pictures at 1920 × 1080 and 30 fps, with matching 485.700-second video and 48 kHz AAC streams. The seven embedded chapter starts agreed with the chapter index.

`film_samples.py` decoded original picture timestamps in chapter order. The 66 labeled frames in `final-01.jpg` through `final-07.jpg` have companion JSON files with requested and observed timestamps. `chapter-cuts.jpg` shows the frame immediately before and at each of the six cuts, then another frame half a second later. The reviewed titles, callouts and captions occupy separate areas. `standard-deviations.jpg` shows two frames from the final burn at 3:44 and 3:49. The first caption keeps “standard deviation” on one line, and the second keeps “zero point one eight grams per deciliter” together. All 107 subtitle cues avoid isolated one-word lines.

`check-track.py` decoded the delivered AAC at its original duration and compared each of the 107 complete speech windows with its corresponding source WAV. All had a best offset of 0 ms on a 5 ms search grid, and the lowest RMS-envelope correlation was 0.99777. `final-all-cues.json` records the cue-level values. The encoded audio fingerprint `b6b5b1d4067ae1fb40e9c1caaeff2e09ca5bc933cc639aedb567959eae0fe662` matched the clean film used for the unprompted speech-recognition check in `../asr-delivered.json`. Its transcript recovered the sign reversal, worsening draw, three SDs, mortality arithmetic and both interval endpoints. It also recovered the revised stacked-dot wording, the two revised SD sentences and “threshold for harm.”

The review used rendered pictures, decoded audio comparisons and speech recognition. Human listening and comprehension testing with clinical trialists remain unverified.
