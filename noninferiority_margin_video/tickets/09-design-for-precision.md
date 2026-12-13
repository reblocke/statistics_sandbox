# NI-09 — Design for precision instead

Status: specification / not implemented. Parent: [NI-00](00-master.md). Nominal 90 seconds; adapt to measured narration. Dependencies: NI-05/08; planning math, precision curve.

## Learning objective

Demonstrate sample-size planning without invented clinical threshold, including justification for information value.

## Beat storyboard and narration

Use master fixtures, visual grammar, caption-safe layout and measured audio timing. Each beat is a visual reasoning operation, not a separate slide. Timing windows are indicative; align final speech and reveals to actual audio. Split draft narration into readable cues, preserve question pauses, no extra methods.

### Beat 1 (0–16 s)

**Visual / action:** Return to planning n=1000 per arm with 10% anticipated risks. Show h=2.63 pp centered at zero only as illustrative anticipated interval.

**Narration:** What if no defensible margin exists? We still have a comparative treatment-effect question, and can design a trial to estimate it. A thousand patients per group yields an anticipated interval half-width of about two point six points.

### Beat 2 (16–37 s)

**Visual / action:** Plot h(n)=100 z sqrt(.18/n), n 250–4000/arm and h 0–6 pp. Reveal n=500/1000/2000/4000 and h=3.72/2.63/1.86/1.31. Adjacent shrinking intervals, no verdict.

**Narration:** If we recruit twice as many participants the interval becomes narrower, though not twice as narrow. We can choose desired precision, or report what is achievable within a fixed budget.

### Beat 3 (37–58 s)

**Visual / action:** Target h=2.5 pp: n=1107. Compare NI n=757 for 5 pp and 3027 for 2.5 pp, d=0 and .9 power. Different promises, not equivalent.

**Narration:** A half-width of two and a half points requires about eleven hundred participants per group. Noninferiority power instead specifies a chance of rejecting a particular hypothesis under an assumed true effect. These are different objectives.

### Beat 4 (58–75 s)

**Visual / action:** Fixed n=1000, h≈2.63; draft objective 'Estimate comparative effect, anticipated half-width 2.63 pp'; note actual width may differ.

**Narration:** Report the precision and its assumptions. Explain why the information would be useful, and what uncertainty may remain. Actual precision can differ.

### Beat 5 (75–90 s)

**Visual / action:** If insufficient information: increase n, improve efficiency, collaborate, narrow question or do not run; return explicitly to observed CI.

**Narration:** A study that cannot resolve consequential uncertainty may still inform later evidence synthesis, or may not be worth doing. Limited resources justify limited precision, not a wider definition of acceptable harm.

## Critical review / failure modes

Anticipated width not guarantee or assurance; n per arm, not total; fixed variance normal approximation; no post hoc power, no general exact binomial sizing. Information-value rationale still required.

## Acceptance criteria

- [ ] Curve and displayed values verified; target 2.5 pp n=1107, NI comparison 757/3027 per arm.
- [ ] Half-width distinguished from total width and observed CI; actual risk deviations affect precision.
- [ ] Explain why estimation design need not invent a clinical threshold.
- [ ] Render standalone preview and final quality; inspect major reveal frames/transitions; save timecode/frame evidence and relevant numeric tests.
- [ ] Verify narration/subtitles, measured timing, signs/units, question pauses, legible contrast/labels and no caption overlap.
- [ ] Verify continuity with adjacent chapter; log deviations, corrections, rerenders, actual duration and unresolved issues.

## Deliverable

Scene code, final script/beat manifest, audio/caption segments, preview/final render and QA evidence. Mark complete only after integration and relevant master gates pass. No independent publication.
