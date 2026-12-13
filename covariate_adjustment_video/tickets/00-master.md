# Why adjust for covariates in a randomized trial?

This specification governs the six-chapter film for critical care trialists and fellows. The twelve individual tickets retain the original storyboard. The six current chapter titles and their order are in the [chapter manifest](../chapters.json).

## Editorial sequence

Aim for 6:30 at the existing speaking pace, with a 6:45 ceiling. Show the two estimates from the same trial by 0:05 and finish saying both signed values and their units by 0:20. Give the viewer time to predict the baseline gap, reverse an assignment and work out the mean after subtracting a zero-average correction.

| Chapter | Target start | What to show |
|---|---:|---|
| 01 | 0:00 | Open with the same hypothetical trial yielding −0.1 and +0.9 g/dL. Label both estimates and keep both groups visible. Ask how incorporating baseline information can change the sign. |
| 02 | 0:18 | Reveal follow-up hemoglobin, then baseline measurements on the same four patients. Draw the signed distance from the fixed usual-care forecast gap of −1.0 to the observed gap of −0.1. |
| 03 | 0:45 | Keep forecasts attached to patients when assignment reverses. Move equally likely opposite gaps to zero. Repeat with arbitrary fixed scores in their own units. Carry that zero into the expectation of the adjusted estimator. |
| 04 | 2:20 | Reveal both outcomes in the hypothetical cohort, then hide the outcome each assignment would conceal. Carry the treated pairs into six equally likely estimates on one axis. Follow AB closer to the truth and AC farther away. Compare both standard deviations and briefly triple the correction on the same scale. |
| 05 | 4:15 | Reuse the forecast-to-observed arrow in sepsis. Keep 29% and 30% observed mortality visible. The +5 percentage-point forecast difference and −1-point observed difference give −6 points. |
| 06 | 5:15 | Explain why a model fitted to trial outcomes needs its own justification. Keep the marginal mortality contrast and design-appropriate interval. Close on a separate randomized trial with two zero estimates, 95% intervals of ±6 and ±4.2, and clinical thresholds of ±5 deaths per 100. |

Reserve the narrowing distribution for treatment-effect estimates across assignments. Give every treated pair its own dot, including at tied estimates. Keep patient outcomes and forecasts on patient cards and retain treatment and control symbols across scenes. State the complete narration in the subtitle track and use figure text for units, labels and visual comparisons.

## Statistical checks

Fix the four patients and both potential outcomes for each. Assign two patients to each group with every treated pair equally likely. With consistency, complete ascertainment and no interference, the observed difference in arm means is unbiased for the fixed cohort’s average assignment effect. A fixed pretreatment score contrast averages to zero over randomizations. Neither the score’s accuracy nor equality of individual effects is required for that result. The equal-probability reversal used in the animation relies on the balanced design.

For the three estimates below, use the observed contrast minus a fixed multiplier times the forecast contrast. All amounts are in g/dL. Each row has probability 1/6.

| Treated | Forecast contrast | Raw | Adjusted | Triple correction |
|---|---:|---:|---:|---:|
| AB | −1.0 | −0.1 | 0.9 | 2.9 |
| AC | −0.5 | 0.8 | 1.3 | 2.3 |
| AD | 0 | 1.0 | 1.0 | 1.0 |
| BC | 0 | 1.0 | 1.0 | 1.0 |
| BD | 0.5 | 1.2 | 0.7 | −0.3 |
| CD | 1.0 | 2.1 | 1.1 | −0.9 |

All three averages are +1. Their population variances are 5/12, 1/30 and 53/30 (g/dL)². The adjusted estimates move farther from the truth in AC and BD. The two mortality examples are independent hypothetical illustrations. Keep mortality contrasts on the percentage-point scale.

## Production acceptance

1. **Statistics.** Check the exact estimates, variances and signed changes against independent arithmetic. Preserve coverage of arbitrary fixed forecasts, heterogeneous effects and unequal fixed arm sizes.
2. **Teaching.** Review the first four chapters as a continuous narrated preview. Inspect the sign change, reversal, worsening draw and overcorrection. Review all six chapters for pacing, continuity, the fitted-regression boundary and the closing clinical interpretation.
3. **Engineering.** The local build uses locked dependencies and individually renderable chapters. Test rejection of swapped captioned media and missing or stale chapter indexes. Confirm a retry regenerates truncated or same-length altered narration.
4. **Picture.** Review decoded final frames and transitions at delivery resolution. Check quantitative reveals against their spoken cues, use shape and labels as well as color, and maintain a clear caption band.
5. **Sound and captions.** Check speech intelligibility, clipping, timing and both subtitle formats. Keep captions within two lines, 42 characters per line and 17 characters per second. Sample the first, middle and last cue boundaries of every chapter against the delivered audio, with a 200 ms tolerance.
6. **Delivery.** Produce clean and burned-caption 1080p/30 H.264 movies with matching AAC narration, six chapter markers and audio/video durations within one frame. Include SRT, WebVTT, transcript, both chapter indexes, the sample-size companion, the physician pilot and its key, verification evidence and checksums. Validate the replacement at its final local path. Record observed outcomes in the [verification report](../VERIFICATION.md).

Use the [continuous-outcome companion](../COMPANION.md) for the sample-size calculation. The [optional physician pilot](../LEARNER-PILOT.md) measures comprehension and perceived pace when viewer responses are available.

The signed number lines, reused patient positions and linked representations follow the visual approach of the repository’s [diagnostic reasoning notebook](../../diagnosis_llms/notebooks/display_reasoning.ipynb) and [continuous multiclass notebook](../../diagnosis_llms/notebooks/multi_class_cont.ipynb).
