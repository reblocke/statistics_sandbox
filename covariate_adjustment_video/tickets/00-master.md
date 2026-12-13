# Why adjust for covariates in a randomized trial?

This five-sequence film is for physicians interpreting randomized trials. It asks whether measurements already available at baseline can give the same randomized patients a more precise treatment estimate. Hemoglobin is the worked example that opens and closes the film. The twelve scene tickets preserve the original storyboard. The [chapter manifest](../chapters.json) defines the current film.

## Editorial sequence

Aim for 170–180 seconds at native playback, with 205–225 spoken words per minute during active speech. Use local holds for the patient movements, the distinction between variance and standard error, and the closing intervals.

| Sequence | Visual and scientific purpose |
|---|---|
| 01 · Equal baselines | Open on A and D assigned transfusion and B and C usual care. Show both baseline means at 7.75 g/dL on the first frame. Show observed means of 8.75 and 7.75 and their +1.00 difference by 0:12. Subtract each patient's own fixed forecast on a common g/dL scale. Keep +1.00 visible while the patients draw closer within each arm. Establish the adjusted contrast by 0:32. |
| 02 · Randomization | Switch explicitly to the AB draw, then reverse it to CD. Explain why opposite forecast gaps cancel over complete randomization and why a fixed forecast can be wrong and still preserve the average comparison. |
| 03 · Precision | Put all six equally likely allocations on a common scale. Show the exact randomization standard error shrinking from 0.65 to 0.18 g/dL. Keep AD fixed and follow AC moving farther from the known +1 effect. In practice each patient supplies only one of the two potential outcomes. |
| 04 · Variance and trial planning | In a separate, balanced continuous-outcome model, split within-arm variance into forecast and residual pieces. At fixed enrollment, show that the remaining half of the variance leaves 71% of the original standard error. Increase only unadjusted enrollment from 1,000 to 2,000 to match. Explain sepsis prognosis on the marginal risk-difference scale: +5 points in forecast risk, −1 observed, −6 adjusted. State the role of prespecification and estimator-specific intervals. |
| 05 · Clinical inference | Introduce a separate hypothetical trial of liberal versus restrictive transfusion at 24 hours. Ask whether the more liberal strategy could raise mean hemoglobin by at least 1 g/dL. With both estimates at zero, mark +1.00 and contract the two-sided 95% interval from ±1.20 to ±0.85 g/dL. Keep the original visible. State which rises the adjusted interval excludes and which smaller rises, decreases and zero remain compatible. |

Use small contextual labels and reserve the bottom band for complete subtitles. Keep the randomized arms distinct in shape and text. Patient measurements, fixed individual forecasts and estimates across randomizations use distinct representations. The [companion](../COMPANION.md) treats trial-fitted estimators and the continuous-outcome planning approximation.

## Statistical checks

Fix the four patients and both potential outcomes for each. Assign two patients to each group with every treated pair equally likely. With consistency, complete ascertainment and no interference, the observed difference in arm means is unbiased for the fixed cohort’s average assignment effect. A fixed pretreatment score contrast averages to zero over randomizations. Neither the score’s accuracy nor equality of individual effects is required for that result. The equal-probability reversal used in the animation relies on the balanced design.

For the estimates below, use the observed contrast minus a fixed multiplier times the forecast contrast. All amounts are in g/dL. Each row has probability 1/6.

| Treated | Forecast contrast | Raw | Adjusted | Triple correction |
|---|---:|---:|---:|---:|
| AB | −1.0 | −0.1 | 0.9 | 2.9 |
| AC | −0.5 | 0.8 | 1.3 | 2.3 |
| AD | 0 | 1.0 | 1.0 | 1.0 |
| BC | 0 | 1.0 | 1.0 | 1.0 |
| BD | 0.5 | 1.2 | 0.7 | −0.3 |
| CD | 1.0 | 2.1 | 1.1 | −0.9 |

At every fixed multiplier the average estimate is +1 g/dL. Their population variances are 5/12, 1/30 and 53/30 (g/dL)². The adjusted estimates move farther from the truth in AC and BD. The sepsis risk difference is measured in percentage points. The separate closing transfusion trial uses a mean difference in g/dL.

## Production acceptance

1. **Statistics.** Check exact estimates, signed component lengths and variances by independent enumeration. Include the intermediate half correction and the cases with arbitrary fixed forecasts, heterogeneous effects and unequal fixed arm sizes. Independently check the sepsis subtraction, the variance and standard-error ratios, matching enrollment and both closing intervals.
2. **Teaching.** Join the first three sequences, replay the narrated prototype at normal speed, and inspect the movement without captions. Correct presentation defects. Compare the new opening at 1× with the archived 4:33.967 opening at 1.6× and inspect the closing inference muted. Use the optional [physician pilot](../LEARNER-PILOT.md) to distinguish demonstrated comprehension from the editorial assessment.
3. **Engineering.** Run the locked build and tests through normal entry points. Exercise stale or corrupt caches, the historical release verifiers, the 170–180 second runtime, active speech rate and opening deadlines. Keep the earlier editions available for comparison.
4. **Picture.** Inspect decoded final frames and all cuts, and check quantitative reveals against the spoken cues. Keep important marks legible at video size and clear of captions.
5. **Sound and captions.** Check speech intelligibility, clipping, timing, SRT and WebVTT. Limit captions to two lines, 42 characters per line and 17 characters per second. Check measured caption boundaries against delivered speech with a 200 ms tolerance.
6. **Delivery.** Produce clean and burned-caption 1080p/30 H.264 movies with matching AAC narration, five chapter markers and audio/video durations within one frame. Include subtitle files, transcript, both chapter indexes, companion, physician pilot, verification report and checksums. Validate the release at its final path and record results in the [verification report](../VERIFICATION.md).

The opening names the viewer’s question and shows the worked example within the first 30 seconds. [YouTube audience-retention guidance](https://support.google.com/youtube/answer/9314415?hl=en)

The signed number lines, stable patient positions and linked representations follow the repository’s [diagnostic reasoning notebook](../../diagnosis_llms/notebooks/display_reasoning.ipynb) and [continuous multiclass notebook](../../diagnosis_llms/notebooks/multi_class_cont.ipynb).
