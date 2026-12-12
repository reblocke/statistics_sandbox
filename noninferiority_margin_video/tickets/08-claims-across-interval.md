# NI-08 — Make claims that hold across the interval

Status: specification / not implemented. Parent: [NI-00](00-master.md). Nominal 65 seconds; adapt to measured narration. Dependencies: NI-01/03/06; McCaskey–Rainey framework.

## Learning objective

Generalize substantive inference from a valid confidence set rather than privileging arbitrary threshold.

## Beat storyboard and narration

Use master fixtures, visual grammar, caption-safe layout and measured audio timing. Each beat is a visual reasoning operation, not a separate slide. Timing windows are indicative; align final speech and reveals to actual audio. Split draft narration into readable cues, preserve question pauses, no extra methods.

### Beat 1 (0–15 s)

**Visual / action:** Restore fixed +2 CI [.5,3.5]; fade margins, retain zero/endpoints. Ask what we can say across all values.

**Narration:** Instead of starting with one binary result, ask what the estimate and its uncertainty allow us to say. McCaskey and Rainey propose judging substantive claims against the entire confidence interval.

### Beat 2 (15–35 s)

**Visual / action:** Show truth regions theta>0 supported; theta<5 supported; theta<3 not established; theta>1 not established. Animate whole CI inside or straddling; pause before verdict.

**Narration:** All values imply higher mortality. All are smaller than five points. But the interval includes increases greater than three and less than one. We cannot make those stronger claims at the stated confidence level.

### Beat 3 (35–50 s)

**Visual / action:** Caption 'confidence set, not probability distribution'; no shading suggesting impossible outside; distinguish model/assumptions.

**Narration:** The interval is not a probability distribution for the true effect. It is a confidence set under the analysis assumptions. Values just outside are not impossible.

### Beat 4 (50–65 s)

**Visual / action:** Restore only justified threshold; separate evidence statement from decision.

**Narration:** This does not replace a prespecified confirmatory rule when one is needed. It is a way to report evidence without elevating an arbitrary test above the other conclusions the trial supports.

## Critical review / failure modes

No posterior interpretation, equality proof, multiple endpoint error-control claim or post hoc confirmatory status; no implication CI containment necessary for all rational decisions. No new estimator.

## Acceptance criteria

- [ ] Four truth-region checks match master with strict endpoints.
- [ ] Full CI stays fixed, all endpoints visible.
- [ ] Model conditions and distinction from prespecified confirmatory test explicit.
- [ ] Render standalone preview and final quality; inspect major reveal frames/transitions; save timecode/frame evidence and relevant numeric tests.
- [ ] Verify narration/subtitles, measured timing, signs/units, question pauses, legible contrast/labels and no caption overlap.
- [ ] Verify continuity with adjacent chapter; log deviations, corrections, rerenders, actual duration and unresolved issues.

## Deliverable

Scene code, final script/beat manifest, audio/caption segments, preview/final render and QA evidence. Mark complete only after integration and relevant master gates pass. No independent publication.
