# CA-01 — Would you measure baseline hemoglobin?

Status: specification / not implemented. Parent: [CA-00](00-master.md). Target duration: 45 seconds (nominal, adapt to measured narration). Dependencies: None; shared visual grammar. Use shared fixture, style, caption/audio pipeline and QA gates from CA-00.

## Learning objective

A clinician recognizes baseline information as valuable without thinking it breaks randomization.

## Scene contract and storyboard

Treat each row as a beat, not a static slide. Timing ranges are indicative; align final cues to measured audio and preserve question pauses. Quoted text is the proposed narration and subtitle source; split at natural phrase boundaries, do not display a wall of text. Keep a clean frame in the caption-safe area. Use original Manim primitives, visual state continuity and direct labels; no generic slide transitions.

### Beat 1 (0–10 s)

**Visual / action:** Show a minimal timeline: enroll → randomize → assigned intervention or control → follow-up Hgb. Keep both arms explicit.

**Narration:** Imagine a randomized experiment in stable, nonbleeding adults. We want to estimate how much an intervention, such as one unit of red cells, changes hemoglobin shortly afterward.

### Beat 2 (10–23 s)

**Visual / action:** Highlight only follow-up measurement; hold question for 3 s. Duplicate timeline beneath; add baseline Hgb before randomization.

**Narration:** We randomize patients and measure hemoglobin afterward. Is that all the information you would want? Most clinicians would also want to know where the patients started.

### Beat 3 (23–37 s)

**Visual / action:** Align randomize/intervene/measure nodes, make added baseline node the only difference. No treatment effect or numbers yet.

**Narration:** Both experiments use the same randomized comparison. The second records one additional piece of information. It may give us a more precise estimate. Recording that information does not change who gets treatment.

### Beat 4 (37–45 s)

**Visual / action:** Fade first timeline; keep baseline node and move into next scene's axis.

**Narration:** Why should using what we know about a patient before treatment make the experiment less rigorous?


## Critical review / failure modes

Do not conflate measuring a baseline with comparing an individual before and after. Avoid vocabulary ANCOVA/regression. The hypothetical is an intuition pump, not an ethical transfusion design.

## Acceptance criteria

- [ ] Both arms shown; baseline precedes randomization in B and is not confused with outcome.
- [ ] No transfusion threshold, clinical recommendation, or actual trial claim; label hypothetical.
- [ ] Question appears before answer, with measured hold; end on baseline node.
- [ ] Render standalone scene in preview and final quality using shared runner. Provide at least one frame per major reveal, visual inspection, measured cue/audio timings, and numeric test evidence where applicable.
- [ ] Confirm narration and captions match; check signs, units, safe-area layout, readability, contrast, and intentional hold before answer. Record any deviation from storyboard and rationale in QA log.
- [ ] End state supports CA-02; no unplanned jump in card identity, color or axis conventions.

## Deliverable

Scene code, final script/beat manifest, audio/caption segments, preview/final render, evidence of passing criteria. Mark complete only after integration into master build and review; no independent publication.
