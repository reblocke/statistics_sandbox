# Covariate adjustment film · editorial review

The final 06:35.367 cut opens with two estimates from the same four patients, −0.1 and +0.9 g/dL. At 00:42.800 the arrow shows where the positive estimate comes from. The transfusion group finished 0.1 g/dL lower than usual care after starting 1.0 g/dL lower.

## Questions for a first-time viewer

| Question | Answer visible in the final film |
| --- | --- |
| Why can an inaccurate forecast preserve the mean treatment estimate? | At 01:00.700 the patient values stay with their cards as the arms swap. The original −1 is labeled as the first draw. The arbitrary scores likewise give −3 and +3 points in equally likely reverses. At 01:38.933 the film defines expectation as the average over all six assignments. With a fixed score and multiplier, the correction averages to zero. |
| How do four patients produce one dot? | At 02:33.733 each patient has two potential outcomes. Assigning A and B to transfusion leaves one observable value per patient. At 02:52.133 the arm means, 8.20 and 8.30 g/dL, give the first unadjusted dot at −0.10. |
| Can adjustment make one estimate worse? | At 03:20.533 the A/C estimate moves from +0.8 to +1.3 g/dL, past the true +1.0. Its absolute error grows from 0.2 to 0.3. Independently enumerating the six assignments from the displayed patient values reproduces the standard deviations of 0.65 unadjusted, 0.18 adjusted and 1.33 with triple correction. All three means are +1.0 g/dL. |
| What does −6 mean in sepsis? | With 100 patients per arm, 29 versus 30 deaths give an observed treatment-minus-control risk difference of −1 percentage point. The forecasts differ by +5 points. At 05:04.833 the leftward arrow gives the adjusted estimate of −6 points. |
| What can the final mortality trial exclude? | The planning diagram keeps the target across all randomized patients and explains why fitting weights to outcomes calls for an interval justified for that estimator and design. The separate hypothetical trial centers both estimates at zero. The 95% interval from −6 to +6 deaths per 100 includes both prespecified thresholds of ±5. The adjusted interval from −4.2 to +4.2 excludes both thresholds. The closing caption retains smaller benefits, smaller harms and zero. |

## Chapter cuts

| Cut | Visual continuity | Low-level audio gap |
| --- | --- | ---: |
| 00:18.600 | The four observed values stay in their treatment arms as the arm means appear. | 0.56 s |
| 00:48.433 | The baseline cards and A/B forecast gap stay in place for the reversal question. | 0.56 s |
| 02:26.733 | The same A–D cards receive the two potential outcomes. | 0.62 s |
| 04:17.567 | A new heading identifies the sepsis trial and its 28-day mortality outcome. | 0.56 s |
| 05:18.867 | The completed sepsis estimate gives way to a labeled return to analysis planning before outcomes. | 0.56 s |

The first staged film instructed viewers to follow the sepsis arrow while only its endpoints were visible. In the corrected film the line is moving at 04:58.900 and the arrow reaches −1 by 04:59.367 during that instruction. The −6 label appears with the arithmetic in the next cue.

## Review evidence

I inspected locally decoded pictures, including native-size views of the equation and clinical graphics. Captions stayed in a separate band in the sampled pictures. The final subtitle file has 87 cues, each at most two lines and 42 characters per line. Audio gaps in the table use 20 ms blocks with RMS below −45 dBFS. The final mono AAC measured −17.9 LUFS integrated and −3.0 dB true peak.

On-device speech recognition recovered the signed estimates, the sepsis subtraction and both mortality intervals from the identical AAC payload in the first staged cut. It rendered the opening words “hemoglobin difference” as “hemoglobin indifference.” The caption spells the phrase correctly. Direct listening and a physician comprehension pilot remain untested.

| Reviewed file or payload | SHA-256 |
| --- | --- |
| Initial joined preview, `prototype-native-05dafa3dfc37/first-four.captioned.mp4` | `05dafa3dfc37a679a070df433073506f31bc29f550b2ffd5d402737a9ceef009` |
| Revised joined preview, `prototype-native-89b7b24ab164/first-four.captioned.mp4` | `89b7b24ab164bdbd039addbb67b6cf8e0e8bc7cf3af5c0050a11d528154c5a9c` |
| First staged cut, `staged-captioned.mp4` | `37668ad61d4fb3387a4d520b429e4f17a932b64fc2dac4c8a889e3f717b8c87f` |
| Final `covariate-adjustment.captioned.mp4`, reviewed as `corrected-captioned.mp4` | `7f633252a5eb92595a747fb627d5ac96feaab17162d2ea1fc380c4a7d694a7e5` |
| Final AAC packet payload | `a073a7c8b2b72f76da09c24fbb5fbfac58f7486f1ad949655ae27f17d0af2bad` |

The index records 190 inspected pictures across the four files, including 44 from the corrected release. [Time-indexed frames](observed-frames.json)
