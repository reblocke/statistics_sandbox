# CA-09 — What if the outcome cannot be measured at baseline?

Status: specification / not implemented. Parent: [CA-00](00-master.md). Target duration: 75 seconds (nominal, adapt to measured narration). Dependencies: 08. Use shared fixture, style, caption/audio pipeline and QA gates from CA-00.

## Learning objective

Generalize the same estimator to predicted outcomes, including binary mortality risk difference.

## Scene contract and storyboard

Treat each row as a beat, not a static slide. Timing ranges are indicative; align final cues to measured audio and preserve question pauses. Quoted text is the proposed narration and subtitle source; split at natural phrase boundaries, do not display a wall of text. Keep a clean frame in the caption-safe area. Use original Manim primitives, visual state continuity and direct labels; no generic slide transitions.

### Beat 1 (0–16 s)

**Visual / action:** Morph baseline Hgb tag into 'predicted Hgb under usual care'. Add PaCO2 bridge: baseline PaCO2, ventilation, respiratory mechanics → expected follow-up PaCO2.

**Narration:** Today's hemoglobin can be a forecast of tomorrow's hemoglobin. For another physiological outcome, such as carbon dioxide, we might need several measurements to make a useful prediction.

### Beat 2 (16–34 s)

**Visual / action:** Show age/comorbidity/organ failures feeding fixed model → predicted 28-day mortality; no model training mechanics.

**Narration:** In a sepsis trial, we cannot measure twenty-eight-day mortality at baseline. But we can predict risk from information already available, such as severity of illness and chronic disease. A prognostic model can combine those measurements.

### Beat 3 (34–58 s)

**Visual / action:** Replicate CA-04 table: predicted 35%/30%, observed 29%/30%, D=+5 pp, U=-1 pp, V=-6 pp. Number-line signed correction; distinguish percentages from percentage points.

**Narration:** Suppose baseline predicted mortality is thirty-five percent in the intervention group and thirty percent in control. Observed mortality is twenty-nine versus thirty. The crude difference is minus one percentage point. Subtract the predicted difference of plus five points, and the adjusted estimate is minus six points.

### Beat 4 (58–75 s)

**Visual / action:** Show two arms remain; label 'Risk difference, same target'; fade to 'predict outcomes, not benefit'.

**Narration:** The statistical operation is the same. We are predicting the outcome, not individual treatment benefit. We still need the randomized control group. A better prognostic model may let us use more of the information already available.


## Critical review / failure modes

Do not get sidetracked into conditional/marginal ORs or HTE. Make bridge brief; one worked mortality example.

## Acceptance criteria

- [ ] All risks and differences exact, negative sign = lower mortality, units pp not percent relative.
- [ ] No actual APACHE claim or calibration estimate; synthetic predictions; no claim adjusted residuals are risks or ORs.
- [ ] Prediction fixed independent of allocation, not derived from post-randomization course.
- [ ] Render standalone scene in preview and final quality using shared runner. Provide at least one frame per major reveal, visual inspection, measured cue/audio timings, and numeric test evidence where applicable.
- [ ] Confirm narration and captions match; check signs, units, safe-area layout, readability, contrast, and intentional hold before answer. Record any deviation from storyboard and rationale in QA log.
- [ ] End state supports CA-10; no unplanned jump in card identity, color or axis conventions.

## Deliverable

Scene code, final script/beat manifest, audio/caption segments, preview/final render, evidence of passing criteria. Mark complete only after integration into master build and review; no independent publication.
