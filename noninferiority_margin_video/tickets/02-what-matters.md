# NI-02 — What makes a hypothesis worth testing?

Status: specification / not implemented. Parent: [NI-00](00-master.md). Nominal 60 seconds; adapt to measured narration. Dependencies: NI-01; same sign and outcome.

## Learning objective

Separate scientific relevance, clinical importance, and statistical testability.

## Beat storyboard and narration

Use master fixtures, visual grammar, caption-safe layout and measured audio timing. Each beat is a visual reasoning operation, not a separate slide. Timing windows are indicative; align final speech and reveals to actual audio. Split draft narration into readable cues, preserve question pauses, no extra methods.

### Beat 1 (0–16 s)

**Visual / action:** Leave zero guide alone. Left lower mortality, right higher mortality. Brief schematic CI below/above zero, not opening data.

**Narration:** Zero has a natural scientific meaning. It separates effects in opposite directions. Evidence against no effect can tell us that a treatment changes an outcome.

### Beat 2 (16–31 s)

**Visual / action:** Hypothetical burdensome procedure, dashed threshold at −3 pp, example CI wholly below it. Mark threshold stipulated, not universal.

**Narration:** But showing that it works does not show that it is worth using. If a burdensome procedure must prevent at least three deaths per hundred to justify its use, that is a different question.

### Beat 3 (31–47 s)

**Visual / action:** Show candidate claim regions for zero, meaningful benefit, unacceptable loss, equivalence. One at a time; reuse axis.

**Narration:** We can seek evidence of an effect, a sufficiently large benefit, absence of unacceptable harm, or sufficiently small differences in both directions. These are different claims about the same quantity.

### Beat 4 (47–60 s)

**Visual / action:** Fade extra guides; question 'What would change if we knew this?'

**Narration:** There are good scientific reasons to test hypotheses even without an immediate clinical decision. But a clinical claim needs a clinical rationale. A test does not make its own question important.

## Critical review / failure modes

Do not claim zero always interesting, rejection proves causality absent assumptions, or only immediate clinical decisions justify research. No nonrejection=absence.

## Acceptance criteria

- [ ] Meaningful superiority null theta >= −3; equivalence uses both bounds, symmetry only if stipulated.
- [ ] Scientific effect and clinical utility visibly distinct; no arbitrary threshold presented as established.
- [ ] Restore opening fixture for NI-03.
- [ ] Render standalone preview and final quality; inspect major reveal frames/transitions; save timecode/frame evidence and relevant numeric tests.
- [ ] Verify narration/subtitles, measured timing, signs/units, question pauses, legible contrast/labels and no caption overlap.
- [ ] Verify continuity with adjacent chapter; log deviations, corrections, rerenders, actual duration and unresolved issues.

## Deliverable

Scene code, final script/beat manifest, audio/caption segments, preview/final render and QA evidence. Mark complete only after integration and relevant master gates pass. No independent publication.
