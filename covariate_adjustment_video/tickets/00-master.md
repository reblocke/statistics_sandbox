# Why adjust for covariates in a randomized trial?

This five-sequence film is for physicians interpreting randomized trials. It asks whether measurements already available at baseline can give the same randomized patients a more precise treatment estimate. Hemoglobin is the worked example that opens and closes the film. The twelve scene tickets preserve the original storyboard. The [chapter manifest](../chapters.json) defines the current film.

## Editorial sequence

Aim for the previous edition’s 4:33 at the existing speaking rate, with a ceiling of 5:00. Give the viewer time to notice where the patients started, follow the changing error on one assignment, and read the closing interval.

| Sequence | Visual and scientific purpose |
|---|---|
| 01 · Bedside question | Ask whether the same randomized patients can give a more precise treatment estimate, over four observed outcomes and arm means of 8.20 and 8.30 g/dL. Label the worked transfusion example and its units. Show baseline beside follow-up within 15 seconds. Name covariate adjustment as copies of the patients’ trajectories move to a common forecast zero, retaining the observed outcomes and both randomized arms. Reveal the adjusted difference of +0.90 g/dL by 0:55. |
| 02 · Randomization | Ask “Could a bad forecast bias the comparison?” Reverse the assignment of the fixed forecasts. Cancel the equally likely opposite gaps, then show the other complementary pairs. Explain in words why subtracting a contrast that averages to zero preserves the average treatment estimate. Give the conditions for the exact result. |
| 03 · Precision | Ask “If the average stays right, what gets more precise?” Introduce the known effect in the invented cohort. Give each of the six equally likely assignments a lane, grouping complementary draws. On a common scale, show the remaining error from the truth to the once-adjusted estimate, then the signed forecast contribution from there to the current estimate. Change the multiplier from zero to one to three and back to one. Follow AC as it crosses the truth. Compare the spreads and keep the reference fixed. |
| 04 · Trial planning and prognosis | Ask how many more patients would give the same precision. Start both trials at 1,000. With balanced allocation, a continuous outcome, a common additive effect and an appropriately scaled forecast, explaining half the within-arm variance shortens the adjusted standard-error bar to 71%. Increase unadjusted enrollment to 2,000 to match its width. Ask what could forecast death at baseline. Show sepsis risks of 10% and 70%, then the cohort’s +5-point mean forecast difference, −1-point observed risk difference and −6-point adjusted estimate. Give the prespecification, marginal target and interval guidance here. |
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
2. **Teaching.** Join the first three sequences, replay the narrated prototype at normal speed, and inspect the movement without captions. Correct presentation defects. Compare the final film with the archived 4:33 cut and inspect the closing inference muted. Use the optional [physician pilot](../LEARNER-PILOT.md) to distinguish demonstrated comprehension from the editorial assessment.
3. **Engineering.** Run the locked build and tests through normal entry points. Exercise stale or corrupt caches, the historical release verifiers, the five-minute ceiling and the opening deadlines. Keep the earlier editions available for comparison.
4. **Picture.** Inspect decoded final frames and all cuts, and check quantitative reveals against the spoken cues. Keep important marks legible at video size and clear of captions.
5. **Sound and captions.** Check speech intelligibility, clipping, timing, SRT and WebVTT. Limit captions to two lines, 42 characters per line and 17 characters per second. Check measured caption boundaries against delivered speech with a 200 ms tolerance.
6. **Delivery.** Produce clean and burned-caption 1080p/30 H.264 movies with matching AAC narration, five chapter markers and audio/video durations within one frame. Include subtitle files, transcript, both chapter indexes, companion, physician pilot, verification report and checksums. Validate the release at its final path and record results in the [verification report](../VERIFICATION.md).

The opening names the viewer’s question and shows the worked example within the first 30 seconds. [YouTube audience-retention guidance](https://support.google.com/youtube/answer/9314415?hl=en)

The signed number lines, stable patient positions and linked representations follow the repository’s [diagnostic reasoning notebook](../../diagnosis_llms/notebooks/display_reasoning.ipynb) and [continuous multiclass notebook](../../diagnosis_llms/notebooks/multi_class_cont.ipynb).
