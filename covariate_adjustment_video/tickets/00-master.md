# CA-00 — Master implementation ticket: Why adjust for covariates in a randomized trial?

Status: specification / not implemented. Audience: acute-care clinicians, critical care fellows, trial investigators; no formal causal-inference background required. Owner: implementing agent. Implement CA-01–CA-12 as chapters of **one continuous narrated animation**, not 12 PowerPoint slides. Target 15–18 min (nominal 16:15); do not pad silence to hit a duration. The task is complete only when the video and verification artifacts exist, not when code or a storyboard exists.

## Thesis and scope

Randomization makes the difference in observed group means unbiased for the fixed trial cohort's average assignment effect under the stated assumptions. A fixed baseline prognostic contrast has zero expectation across randomizations. Subtracting a fixed multiple preserves unbiasedness; if the correction predicts the original estimation error and is appropriately scaled, it can reduce variance. Precision matters even under the null. Keep this one story. Do not cover noncollapsibility, conditional versus marginal estimands, HTE, propensity scores, TMLE, or general observational adjustment methods. Continuous mean difference is the main demonstration; mortality risk difference is the later extension. No real patients or clinical recommendations.

## Source and house style (inspected at commit 7c850ddf62fbb2b389742a8daa619ce2d141b70d)

- [Repository README](https://github.com/reblocke/statistics_sandbox/blob/7c850ddf62fbb2b389742a8daa619ce2d141b70d/README.md): independent projects and environments; isolate this project.
- [display_reasoning.ipynb](https://github.com/reblocke/statistics_sandbox/blob/7c850ddf62fbb2b389742a8daa619ce2d141b70d/diagnosis_llms/notebooks/display_reasoning.ipynb): cell indices (zero-based) 2 (SciencePlots, TeX disabled); 5, 11–16 (question first, number-line arrows, reuse same data under different representations); 19–23 (leaf plot geometric intuition); 25–30 (compose evidence sequentially); 52 (controlled interactive changes); 60–62 and 68–71 (connected before/after stacked graphics; direct numerical labels). Borrow visual pedagogy, not unrelated probability transformations or notebook dependencies.
- [multi_class_cont.ipynb](https://github.com/reblocke/statistics_sandbox/blob/7c850ddf62fbb2b389742a8daa619ce2d141b70d/diagnosis_llms/notebooks/multi_class_cont.ipynb) cell 1: normalized numerical state, sliders, linked before/after bars, direct labels. Translate interactive state changes into narrated animations. These notebooks do not establish a timed narration/subtitle pipeline; timing below is a new proposed system.
- [README_TRANSFER.md](https://github.com/reblocke/statistics_sandbox/blob/7c850ddf62fbb2b389742a8daa619ce2d141b70d/diagnosis_llms/README_TRANSFER.md): repository-relative paths, local project environment. Do not run external-data or credential-dependent diagnostic notebooks or edit them.

## Work breakdown and execution order

| ID | Ticket | Nominal duration | Depends on |
|---|---|---:|---|
| CA-01 | [Would you measure baseline hemoglobin?](01-baseline-hemoglobin.md) | 45 s | shared framework |
| CA-02 | [Variability is not unpredictability](02-variability-predictability.md) | 65 s | 01 |
| CA-03 | [Randomization does not make groups identical](03-randomization.md) | 70 s | 01, fixture |
| CA-04 | [Predict the difference before treatment](04-predict-before-treatment.md) | 85 s | 03 |
| CA-05 | [Reverse the randomization](05-zero-expectation.md) | 105 s | 03–04 |
| CA-06 | [Subtracting zero, on average](06-unbiasedness.md) | 85 s | 05 |
| CA-07 | [Why prognosis rather than a random number?](07-variance-reduction.md) | 90 s | 06 |
| CA-08 | [All six possible experiments](08-exact-enumeration.md) | 125 s | 03–07 |
| CA-09 | [From hemoglobin to mortality risk](09-prognostic-scores.md) | 75 s | 08 |
| CA-10 | [How much information can we recover?](10-efficiency.md) | 85 s | 07–09 |
| CA-11 | [Model-assisted inference, safeguards](11-rigor.md) | 80 s | 06–10 |
| CA-12 | [What do we owe trial participants?](12-value-of-precision.md) | 70 s | 10–11 |

First implement math fixture/tests and shared design/timing infrastructure. Prototype CA-04/05/06 and CA-08 before polishing other scenes. Render low-resolution chapters; review each against its ticket. Implement remaining chapters; assemble audio and captions; perform full-video review; fix failures and rerender. No automatic merge or publication. Work on a feature branch or the planning PR's branch if instructed; do not rewrite unrelated repository files. Keep an implementation log keyed by CA IDs, actual durations, tests, artifact paths, and unresolved defects.

## Architecture and reproducibility (proposed; adapt if justified)

Create a self-contained project in `covariate_adjustment_video/` alongside these tickets:
- `README.md`, local pinned `pyproject.toml` / lock or equivalent, explicit OS prerequisites (Manim Community, ffmpeg/ffprobe, fonts, LaTeX if MathTex; document a fallback if appropriate). Use repo-relative paths and no global dependency change.
- `src/covariate_adjustment/` with pure statistics module, shared style/components (PatientCard, ArmPanel, DifferenceAxis, caption-safe layout, beat clock), 12 individually renderable scenes, and an ordered assembly manifest.
- `data/` single canonical four-patient fixture and explicit synthetic examples; `narration/` machine-readable per-scene beat script (IDs, spoken text, reveal/hold markers) and generated transcript; `scripts/` render, audio, caption, assembly, validation CLI; `tests/` numeric, manifest, timing, and regression checks.
- One documented command each for environment setup, unit tests, preview one chapter, preview all, synthesize/ingest narration, final build and QA. Provide dry-run/list-scene mode; cache renders/audio by script and settings so fixes do not require full rerender. Deterministic seeds; no required internet at render time after dependencies/voice assets installed. If no suitable local voice is available, provide recording/approved TTS interface and silent timing preview, report actual audio as a blocker, do not mark final done. Do not clone a person's voice, use unapproved external APIs, spend money, or send data to external services without authorization.
- Keep generated media, voice assets, caches, and local environments ignored in a project-local .gitignore; no committed large MP4s, no secrets. Deliver actual local build artifacts and report paths; optionally use approved GitHub Actions artifacts if available, not release/deployment.

## Visual grammar and timeline

Original explanatory animation inspired by geometric/number-line reasoning, not copied branding or assets. 16:9 1920×1080, 30 fps final; 854×480 or comparable preview. Default dark charcoal background (#101820), near-white text, muted gray for control, blue for treatment, amber for baseline/prognostic term, teal for adjusted estimator (label each; raw estimator light gray). Semantic colors never change within a chapter; arm colors separate from estimator colors. Use shape, text and position as redundant encodings; no red-green-only distinctions. Use restrained line weights, readable sans and math typesetting, ample margins, one focal visual at a time. At 1080p, aim 34+ px chart labels, 48+ px main text, 44+ px captions, minimum 30 px for secondary text; check actual rasterized size, not nominal font size. Reserve bottom 18–20% for subtitles and 5% margins; no axes/titles or graphics there. Use real geometry and fixed comparable scales; no ornamental morphs, gratuitous camera motion or stock art. Carry patient cards through 03–08; reconstruct matching boundary states if separate scenes. Use brief transitions only when conceptual state changes. The viewer should anticipate a reveal: question, 2–4 s thinking hold, action, explanation. A transition may overlap speech, but never reveal answers early. Avoid busy motion during dense speech/equations.

## Narration and subtitles

Each chapter ticket gives draft spoken beats and nominal timing windows, not rigid timestamps. Expand only to clarify; keep ordinary clinical language and one idea per beat. Target approximately 115–145 spoken words/min with deliberate holds; overall duration should emerge from narration and pacing. Use a single source of truth for spoken script, audio segments, beat IDs and subtitles; store exact final transcript. Render from measured audio durations (ffprobe) and alignment/cue manifests, not independent estimated text timers. Keep questions/reveal offsets explicit; support regeneration with different voice/recordings. Use natural voice, intelligible clinical pronunciations (hemoglobin, PaCO2, g/dL, pp, randomization); do not speak symbolic notation mechanically. Produce SRT and WebVTT with readable sentence/phrase boundaries, max two lines, target <=42 chars per line and <=17 characters/s, approximately 1–6 s per cue, no overlapping cues; avoid splitting sign/number/unit and use caption-safe space for burned-in version. Check audio starts within chapter boundaries, no clipping, no abrupt cuts or drift; measured total audio/video durations within one frame (or pad with documented room tone/hold). Manually sample first/middle/last caption timing per chapter; target <=200 ms onset/offset error at sampled speech boundaries. Final exports: clean narrated MP4 (H.264/AAC), captioned MP4, SRT, VTT, transcript, chapter timestamps, reproducibility/QA report, representative frame/contact sheet per chapter. No background music by default.

## Locked statistical contract — single source of truth

Fixed 4 subjects, exactly 2 treated, 6 equally probable assignments, observed outcome Y_i = Y_i(A_i), no interference, consistency, complete ascertainment. ATE refers to these fixed patients. Values in g/dL:

| ID | m_i (baseline Hgb) | Y_i(0) | Y_i(1) |
|---|---:|---:|---:|
| A | 7.0 | 7.1 | 8.1 |
| B | 7.5 | 7.3 | 8.3 |
| C | 8.0 | 8.2 | 9.2 |
| D | 8.5 | 8.4 | 9.4 |

Define D_m = mean(m treated) - mean(m control), U = mean(observed treated) - mean(observed control), V = U - b D_m, b=1 fixed unless explicitly varied in 07. The following are test oracles, not a second data source:

| Treated | D_m | U | V |
|---|---:|---:|---:|
| AB | -1.0 | -0.1 | 0.9 |
| AC | -0.5 | 0.8 | 1.3 |
| AD | 0.0 | 1.0 | 1.0 |
| BC | 0.0 | 1.0 | 1.0 |
| BD | +0.5 | 1.2 | 0.7 |
| CD | +1.0 | 2.1 | 1.1 |

E_A(D_m)=0, E_A(U)=E_A(V)=1. Variance across the six equiprobable assignments uses denominator 6: Var(U)=5/12, Var(V)=1/30, SD=0.645497 and 0.182574, variance reduction=92%. AC and BD worsen absolute error (0.2 to 0.3); AD/BC unchanged. Exact results for synthetic toy, not expected real-trial gains. Use exact rational or tolerance-tested float computations. Counterfactual outcomes are never revealed prior to CA-08, except as explicitly hypothetical forecasts (not actual Y(0)). Include tests with heterogeneous individual effects, arbitrary fixed/miscalibrated scores, b=0, negative/large b, permuted scores, fixed unequal arm sizes (zero mean holds, complement proof requires equal sizes), and all assignment/label complement pairs. Do not claim fixed score/coefficients fitted using trial outcomes automatically preserve finite-sample unbiasedness. No conditioning on post-randomization variables. For binary Y, residual contrast estimates risk difference, not odds ratio; predictions in [0,1], residuals may be negative, no claim that adjusted arm risks themselves are probabilities. Population/transport not inferred.

CA-07: exact variance identity Var(U-bD)=Var(U)+b²Var(D)-2b Cov(U,D); for nonconstant D, oracle b*=Cov(U,D)/Var(D) minimizes variance, not a coefficient known in a real trial. Use deterministic synthetic demonstrations (include genuine nonprognostic control) and keep axis labels honest. CA-10: simple balanced continuous constant-additive setting with appropriate scaling, relative variance ≈1-R², SE ratio sqrt(1-R²), N_unadj/N_adj≈1/(1-R²); not general for all estimands/outcomes. CA-12: same center zero, hypothetical 95% CIs [-6,+6] and [-4.2,+4.2] percentage points, important-effect thresholds ±5 pp; not evidence of exactly no effect, not derived from CA-10 or a real mortality study.

## Acceptance gates (all required)

- [ ] G1 Statistical: pure math tests pass, all 6 allocations complete and exactly equally weighted; independently calculate oracle values and signs, test complement cancellation, arbitrary scores, heterogeneous effects, poor adjustment, scope conditions. No factual error in frame, narration, transcript or subtitle.
- [ ] G2 Pedagogical: per-ticket checks passed, one question/reveal per chapter, continuity, model imperfection does not threaten exact fixed-score unbiasedness, improvement is expected not guaranteed, no confusion between outcome variance and estimator variance, no causal before-after claim, null-centered final case. Use adversarial review as a skeptical clinical trialist: record answer/evidence for (i) why zero expectation holds (ii) why this does not rely on score accuracy (iii) why irrelevant adjustment can hurt (iv) why randomization remains essential (v) why significance is not the purpose. Fail if any question cannot be answered from the video.
- [ ] G3 Engineering: local environment reproducible, unit and integration tests pass; every scene renders individually and assembled in order; no missing assets, dependencies on private data, runtime API calls, or generated binaries in git. Include exact commands, exit codes, versions, seeds, runtime and build logs.
- [ ] G4 Visual: inspect key reveal frames plus transitions of every chapter at preview and final resolution; no clipping, illegible labels, overlapping captions, wrong axes/units, unintended flash, color-only encodings, or misleading movements. Inspect actual video sequentially, not just stills. Save contact sheet and explicit chapter pass/fail log.
- [ ] G5 Audio/accessibility: final narration intelligible and synced with all reveals; captions faithful, parseable and within duration/reading-rate limits; transcript matches final spoken text; clean and captioned versions plus sidecars; test playback. If a voice/renderer is unavailable, explicitly identify what is missing and retain preview; do not claim completion.
- [ ] G6 Delivery: ffprobe confirms 1920x1080 30 fps H.264/AAC, ordered chapters and final duration; report actual runtime and rationale if outside 15–18 min; files exist/nonempty, checksum manifest, no silent placeholder marketed as final. Record all CA-01–12 statuses, reviewer findings and revisions, known limitations. No merge/publication.

## Agent handoff (paste into Goal Mode)

Implement CA-00 through CA-12 in this repository as one coherent Manim educational video. Read this master and every chapter ticket before coding; inspect the pinned diagnostic notebook sources. Establish the shared math fixture and tests first, then prototype chapters 04–06/08, render previews, critique them against the learning objectives and revise. Complete all chapters, synchronized narration and subtitles, build final and captioned videos, and verify every gate with actual execution evidence. Work autonomously within scope; make modest implementation decisions and record them. Do not stop at scaffolding, tests alone, or rendered stills. If a genuine environment/audio constraint blocks completion, provide the best reproducible preview, name the exact blocker and remaining actions, and leave failed gates unchecked. Do not edit unrelated projects, merge, deploy, publish, use paid services or credentials without authorization. Return a concise report with branch/commit, commands, actual durations, deliverable paths, quality findings and remaining issues.

## Optional technical references (end credits / developer notes only)

Senn, Randomisation in Clinical Trials: Is a Pragmatic Compromise between Randomisation- and Model-Based Inference Possible? (2026 discussion paper); Deaton & Cartwright (2018), doi:10.1016/j.socscimed.2017.12.005; Lin (2013), doi:10.1214/12-AOAS583; Schuler et al. (2022), doi:10.1515/ijb-2021-0072. Verify references before credits. This is an original teaching example, not a literature review. No empirical claims required.
