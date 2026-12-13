# TH-01 — Did the second trial fail to replicate?

Status: specification / not implemented. Parent: [TH-00](00-master.md). Nominal 50 seconds; adapt to actual narration. Dependencies: Shared ForestRow and axis; feeds TH-02,05,10.

## Learning objective

Expose the error before naming it: different rejection decisions can coexist with identical effect estimates.

## Beat storyboard and narration

Use the master fixture, visual grammar and timing/QA contract. Each beat is a visual reasoning operation; timing windows are planning guides, not fixed subtitle offsets. Narration below is the starting spoken script and caption source, split into readable cues after alignment. Do not add tangential statistical material. Keep subtitle-safe space, question pauses and logical continuity.

### Beat 1 (0–12 s)

**Visual / action:** Two anonymous hypothetical sepsis RCT manuscript cards, same intervention and 28-day mortality; A p=.012 (reject), B p=.096 (do not reject). Present conventional summaries without endorsing them. Ask 'Are these trials in conflict?' Hold 2–3 s.

**Narration:** Two trials examine the same intervention for sepsis. One reports a statistically significant reduction in mortality. The other does not. Would you call this a failure to replicate?

### Beat 2 (12–23 s)

**Visual / action:** Briefly reveal possible explanations around cards: severity, treatment timing, phenotype. Do not suggest these are real study attributes.

**Narration:** We could begin proposing explanations. Perhaps one trial enrolled sicker patients. Perhaps treatment was administered at a different stage of illness. But first, look at the results.

### Beat 3 (23–40 s)

**Visual / action:** Transform cards into two forest rows on common RD axis, A=-5, CI [-8.92,-1.08], B=-5, CI [-10.88,+.88]. Align their dots with a vertical guide at -5; zero remains visible. Fade significance labels, not uncertainty.

**Narration:** Both trials estimate exactly the same reduction in mortality: five percentage points. One is more precise than the other. They have different statistical classifications, but the estimated effects are identical.

### Beat 4 (40–50 s)

**Visual / action:** Hold matching point estimates and question; keep both CIs visible.

**Narration:** What difference in treatment effect are we proposing to explain?


## Critical review / failure modes

The reveal should do the work. Avoid a p-value tutorial or rhetorical dismissal of clinical hypotheses.

## Acceptance criteria

- [ ] The original p values and CIs derive from same fixed fixture, unrounded calculations. Both dots exactly aligned; all CI endpoints visible.
- [ ] A/B labels and signs retained in later chapters; use percentage points, not relative percent reduction.
- [ ] Do not assert true effects equal; distinguish no observed difference from proof of equality. No real trial identifiers.
- [ ] Render standalone preview and final quality; inspect major reveal frames and transitions; save frame/timecode evidence and numerical test outputs where relevant.
- [ ] Narration and captions match, timing and readability verified; no overlapping objects, unexplained sign/scale changes or answers revealed before question pause.
- [ ] End state supports TH-02. Log deviations, fixes and actual duration; no extra scene or unsupported empirical claims.

## Deliverable

Scene code, final beat script, audio/caption segments, preview/final render and QA evidence. Mark complete only when integrated into master assembly and all relevant gates pass.
