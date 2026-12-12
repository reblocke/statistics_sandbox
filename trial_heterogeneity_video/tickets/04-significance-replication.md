# TH-04 — How often should statistical significance replicate?

Status: specification / not implemented. Parent: [TH-00](00-master.md). Nominal 70 seconds; adapt to actual narration. Dependencies: TH-03 same model; uses exact 80% idealized probability tree.

## Learning objective

Make ordinary discordance memorable and distinguish unconditional from conditional replication probabilities.

## Beat storyboard and narration

Use the master fixture, visual grammar and timing/QA contract. Each beat is a visual reasoning operation; timing windows are planning guides, not fixed subtitle offsets. Narration below is the starting spoken script and caption source, split into readable cues after alignment. Do not add tangential statistical material. Keep subtitle-safe space, question pauses and logical continuity.

### Beat 1 (0–16 s)

**Visual / action:** Continue TH-03 normal model. Show two-sided rejection region beyond ±z*.SE around zero (both tails); shade rejection probability under true RD -5. Label approximately 80% power at this known effect, not nominal power at arbitrary design effect.

**Narration:** Suppose each of these trials has eighty percent power at the actual treatment effect. That means about eighty in a hundred reject the null, even though all hundred estimate the same underlying effect.

### Beat 2 (16–32 s)

**Visual / action:** Ask 'Two independent trials: how often will only one reject?' Hold 3 s. Start branching tree with first trial reject .8/not .2.

**Narration:** Now conduct two independent copies. What fraction of pairs will give us one statistically significant result and one nonsignificant result?

### Beat 3 (32–54 s)

**Visual / action:** Reveal second branches .8/.2 for each; leaves .64,.16,.16,.04. Highlight two discordant leaves and sum .32. Draw bars or 100 pair glyphs only if helpful, not both.

**Narration:** Both reject sixty-four percent of the time. Neither rejects four percent of the time. One rejects and the other does not in the remaining thirty-two percent. That is nearly one pair in three, without any change in the treatment effect.

### Beat 4 (54–70 s)

**Visual / action:** Highlight first-reject branch alone; second nonreject conditional 20%. Caption known fixed effect and independence. Remove extra graphics.

**Narration:** If the first trial rejects, the second still has a twenty percent chance of not rejecting in this constructed world. These trials are not failing. They are behaving as their design predicts.


## Critical review / failure modes

Do not introduce winner's curse, selection models, or multiple power scenarios. Keep one memorable example.

## Acceptance criteria

- [ ] Tree branches multiply; leaves sum 1; discordance=2*.8*.2=.32; conditional P(nonreject 2 | reject 1)=.2 under fixed truth and independence.
- [ ] TH-03 SE yields power .800001 approximately; use rounded ideal 80% for tree. If using exact numeric solver, document deviation (<1e-5).
- [ ] Two-sided rejection is distinct from beneficial-direction replication; do not claim general probability for real published trials or condition on estimated power.
- [ ] Render standalone preview and final quality; inspect major reveal frames and transitions; save frame/timecode evidence and numerical test outputs where relevant.
- [ ] Narration and captions match, timing and readability verified; no overlapping objects, unexplained sign/scale changes or answers revealed before question pause.
- [ ] End state supports TH-05. Log deviations, fixes and actual duration; no extra scene or unsupported empirical claims.

## Deliverable

Scene code, final beat script, audio/caption segments, preview/final render and QA evidence. Mark complete only when integrated into master assembly and all relevant gates pass.
