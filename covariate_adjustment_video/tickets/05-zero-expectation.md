# CA-05 — What if we randomized differently?

Status: specification / not implemented. Parent: [CA-00](00-master.md). Target duration: 105 seconds (nominal, adapt to measured narration). Dependencies: 03–04. Use shared fixture, style, caption/audio pipeline and QA gates from CA-00.

## Learning objective

Audience derives E_A(D_m)=0 from pairwise label reversal, even with inaccurate predictions.

## Scene contract and storyboard

Treat each row as a beat, not a static slide. Timing ranges are indicative; align final cues to measured audio and preserve question pauses. Quoted text is the proposed narration and subtitle source; split at natural phrase boundaries, do not display a wall of text. Keep a clean frame in the caption-safe area. Use original Manim primitives, visual state continuity and direct labels; no generic slide transitions.

### Beat 1 (0–18 s)

**Visual / action:** Remove outcome rows, keep only fixed forecast cards. Show AB/CD means and D_m=-1.0. State all six assignments equally likely. Ask what happens if assignments reversed.

**Narration:** Forget the follow-up measurements for a moment. We are now looking only at the information fixed before randomization. In this allocation the predicted difference is minus one. What happens if we reverse the assignments?

### Beat 2 (18–38 s)

**Visual / action:** Swap treatment/control labels or cards once, not outcomes; CD/AB gives +1.0. Put both signed values on a balanced number line.

**Narration:** The same four predictions are still there. The group difference changes sign. The reversed allocation is exactly as likely as the first. Their average is zero.

### Beat 3 (38–65 s)

**Visual / action:** Build three complementary pairs AB/CD, AC/BD, AD/BC. Values -1/+1,-.5/+.5,0/0. Pair brackets cancel; six dots equally weighted.

**Narration:** There are six possible balanced allocations. Every allocation has an equally probable reverse. Minus one cancels plus one. Minus a half cancels plus a half. The two zero differences contribute nothing. The average is exactly zero.

### Beat 4 (65–90 s)

**Visual / action:** Keep identities, replace forecast vector temporarily with arbitrary fixed numbers [8,3,12,5] (synthetic arbitrary scores, not Hgb predictions); recompute all D pairs: AB=-3, CD=+3; AC=+6, BD=-6; AD=-1, BC=+1. Then restore canonical vector.

**Narration:** Would this still be true if our predictions were poor? Suppose we replace them with arbitrary fixed numbers. The differences change, but reversing each allocation still changes only its sign. The average is still zero. It is the randomization, not the accuracy of the prediction, that guarantees this.

### Beat 5 (90–105 s)

**Visual / action:** Only now reveal E_A[D_m]=0, with 'A = assignment; average over possible assignments of these same people'. Transition to formula.

**Narration:** We have constructed a quantity that can vary between possible trials but cannot systematically favor either group.


## Critical review / failure modes

This is the centerpiece; avoid simulation before exact enumeration. Do not conflate zero average with zero in each allocation, nor accuracy of score with independence from assignment.

## Acceptance criteria

- [ ] All six assignments shown once, weight 1/6, paired opposites and zero average for both vectors; verify arbitrary vector arithmetic independently.
- [ ] No post-treatment outcomes or true effect displayed.
- [ ] Explicitly scope reversal argument to equal-size complete randomization; expectation-zero generalization only as a note.
- [ ] Render standalone scene in preview and final quality using shared runner. Provide at least one frame per major reveal, visual inspection, measured cue/audio timings, and numeric test evidence where applicable.
- [ ] Confirm narration and captions match; check signs, units, safe-area layout, readability, contrast, and intentional hold before answer. Record any deviation from storyboard and rationale in QA log.
- [ ] End state supports CA-06; no unplanned jump in card identity, color or axis conventions.

## Deliverable

Scene code, final script/beat manifest, audio/caption segments, preview/final render, evidence of passing criteria. Mark complete only after integration into master build and review; no independent publication.
