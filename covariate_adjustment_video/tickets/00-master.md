# Why adjust for covariates in a randomized trial?

This specification governs the seven-chapter narrated film for clinical trialists and critical care fellows. The twelve earlier scene tickets in this directory document the original storyboard. The production order is recorded in [chapters.json](../chapters.json).

## Editorial sequence

Aim for 8:25 at the established speaking pace, with an upper limit of 8:45. Show and say the opening adjusted estimate by 0:30. Give the viewer time to predict the sign of a reversed contrast, follow an estimate that moves farther from the truth and read the final mortality intervals.

| Chapter | Target start | Teaching action |
|---|---:|---|
| 01 | 0:00 | In a hypothetical randomized transfusion trial, show the observed difference of −0.1 g/dL. Draw the signed distance from the prespecified usual-care forecast difference of −1.0 to the observed difference. Its length and direction give the adjusted estimate of +0.9 g/dL. |
| 02 | 0:50 | Hide the outcomes. Swap the assignments while each patient keeps the same forecast. Show why equally likely reverse assignments cancel and why subtracting a fixed multiple preserves the average estimate. |
| 03 | 2:10 | Show all six allocations of the same four patients on a common axis. Mark the known synthetic effect of +1 g/dL, the opening draw and a draw that worsens. Compare the two distributions. |
| 04 | 4:05 | Hold the axis fixed from −1 to +3 g/dL. Triple the correction and show the six estimates spreading around the same mean. |
| 05 | 4:50 | In a hypothetical sepsis trial the mean forecast difference is +5 percentage points and observed mortality differs by −1 point. Keep the observed risks visible as the prespecified correction gives −6 points. |
| 06 | 5:55 | Explain why a regression fitted to trial outcomes needs its own inferential justification. Relate prespecification, the marginal risk difference and the confidence interval to a trialist's analysis plan. |
| 07 | 7:10 | In a separate mortality trial both point estimates are zero. Compare 95% intervals of −6 to +6 and −4.2 to +4.2 percentage points with the clinically important thresholds of ±5. Close on which effect sizes remain compatible with the data. |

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
2. **Teaching.** Review the first four chapters as a continuous narrated preview. Inspect the sign change, reversal, worsening draw and overcorrection. Review all seven chapters for pacing, continuity, the fitted-regression boundary and the closing clinical interpretation.
3. **Engineering.** The local build uses locked dependencies and individually renderable chapters. Test rejection of swapped captioned media and missing or stale chapter indexes. Confirm a retry regenerates truncated or same-length altered narration.
4. **Picture.** Review decoded final frames and transitions at delivery resolution. Check quantitative reveals against their spoken cues, use shape and labels as well as color, and maintain a clear caption band.
5. **Sound and captions.** Check speech intelligibility, clipping, timing and both subtitle formats. Keep captions within two lines, 42 characters per line and 17 characters per second. Sample the first, middle and last cue boundaries of every chapter against the delivered audio, with a 200 ms tolerance.
6. **Delivery.** Produce clean and burned-caption 1080p/30 H.264 movies with matching AAC narration, seven chapter markers and audio/video durations within one frame. Include SRT, WebVTT, transcript, both chapter indexes, verification evidence and checksums. Validate the replacement at its final local path. Record observed outcomes in the [verification report](../VERIFICATION.md).

The signed number lines, reused patient positions and linked representations follow the visual approach of the repository’s [diagnostic reasoning notebook](../../diagnosis_llms/notebooks/display_reasoning.ipynb) and [continuous multiclass notebook](../../diagnosis_llms/notebooks/multi_class_cont.ipynb).
