# Verification of the seven-chapter covariate adjustment film

The December 12, 2026 release at `6acde80` runs **8:05.700**, down from **16:55.333**. It cuts 8:49.633 (52.2%). The narration goes from 2,089 to 1,051 words. At an active speaking rate of 139.9 words per minute, the viewer sees the first adjusted estimate at **0:25.03** and hears the full estimate and units by **0:29.58**. The earlier version first spoke the adjusted estimate at 3:59. [Reviewed films and checksums](evidence/6acde80/README.md) · [Production specification](tickets/00-master.md)

## What a trialist sees

| Starts at | Chapter | What the picture demonstrates |
|---|---|---|
| 0:00.000 | Transfusion | The arrow starts at the forecast difference of −1.0 g/dL and ends at the observed difference of −0.1 g/dL. Its direction and length give +0.9 g/dL. Both randomized arms contribute measured outcomes. |
| 0:44.200 | Randomization | Reversing the two group assignments reverses the sign of the forecast gap. The same four patients keep their forecasts. The observed difference averages to the cohort effect, and subtracting a fixed multiple of a zero-average gap preserves that mean. |
| 2:03.433 | Six possible estimates | A fixed axis shows all six equally likely assignments. The opening draw moves closer to the truth. The AC draw crosses the truth and moves farther away, from 0.8 to 1.3 g/dL. The standard deviation falls from 0.65 to 0.18 g/dL. |
| 3:57.500 | Overcorrection | Tripling the correction increases the standard deviation to 1.33 g/dL. The six assignments, the axis and the mean of +1 g/dL stay fixed. |
| 4:41.867 | Sepsis mortality | Treatment and control mortality remain visible at 29% and 30%. Subtracting a prespecified forecast difference of +5 percentage points gives an adjusted risk difference of −6 points. |
| 5:43.900 | Fitted regression | A new assignment can reveal different outcomes and change coefficients fitted to those outcomes. The trialist must specify the target effect and choose inference appropriate to the estimator and the randomization. |
| 6:55.700 | Clinical interpretation | In a separate trial, both point estimates are zero. The interval from −6 to +6 percentage points includes both clinically important thresholds of ±5. The interval from −4.2 to +4.2 excludes those thresholds while allowing smaller effects in either direction. |

## Scientific verification

Independent enumeration started from the four synthetic patients' potential outcomes and baseline values, calculated every treatment-minus-control contrast with rational arithmetic, and compared the results with the production calculation. For multipliers 0, 1 and 3, the means were exactly +1 g/dL and the variances were 5/12, 1/30 and 53/30 (g/dL)². At multiplier 1, AB and CD moved closer to the truth, AC and BD moved farther away, and AD and BC stayed in place. [Per-assignment results](evidence/6acde80/statistical-oracle.json) · [Statistical tests](tests/test_statistics.py)

The film distinguishes the causal comparison supplied by randomization, unbiasedness over assignments of a fixed cohort, and the variance of an estimator. The reversal picture uses a balanced design. The narration states complete follow-up, consistency and no interference. The tests also cover heterogeneous individual effects, fixed unequal arm sizes and arbitrary fixed scores. The fitted-regression chapter limits the exact proof to a score and multiplier fixed across assignments.

## Editorial revisions

The first four chapters form a continuous 4:41.867 narrated preview. Reviewing it moved the opening answer into the first 30 seconds. The revised dot plot follows the two extreme draws on one scale and gives the worsening draw room for a direct label. [Reproduce the joined mathematical preview](README.md#replay-the-review)

Playback of the first assembly caught a caption with “to” on its own line. The revised narration names each standard deviation as its row appears. The captions keep “standard deviation” together and put the full adjusted value and units on one line. In the sepsis example, the square and treatment label have separate space, and both measured arm risks stay visible during the subtraction. The shorter film also cuts the sample-size sequence containing the 25%/50% mismatch found in code review. [Complete transcript](evidence/6acde80/transcript.md)

## Production checks

All six production gates passed for the reviewed release. The clean master played through at native speed, decoding picture and sound over 485.2 seconds of wall time. The playback review retained 162 ordered pictures at three-second intervals. Its film checksum matches the installed clean master. [Playback record](evidence/6acde80/playback.json) · [Checksum from playback](evidence/6acde80/paced-master.sha256) · [Release hashes](evidence/6acde80/release.json)

- All 27 statistical and media tests passed in the locked environment. The integration tests reject an uncaptioned copy substituted for the captioned film, missing or stale chapter indexes, and truncated or altered chapter audio. The cache regenerates a damaged recording before using its timing. [Test log](evidence/6acde80/tests.txt)
- All 39 selected quantitative and inferential reveals settled within the corresponding narration cue. Each timing was checked against a decoded frame of the captioned movie. The sign change, the worsening estimate, the tripled correction, the sepsis risk difference and the closing intervals also received individual picture review. [Reveal times and cue text](evidence/6acde80/reveal-timing.json)
- The final picture review retained 269 ordered samples. An independent review examined 66 teaching frames and the frames around all six chapter cuts. A full scan of all 14,571 frames flagged no blank pictures, isolated flashes, captions intruding on the teaching area, or missing captions inside cues. [Picture scan](evidence/6acde80/sequence-scan.json) · [269 sampled frames and timestamps](evidence/6acde80/picture-samples.json) · [Independent viewer review](evidence/6acde80/viewer/VIEWER-REVIEW.md) · [Standard-deviation frames](evidence/6acde80/viewer/standard-deviations.jpg) · [Chapter cuts](evidence/6acde80/viewer/chapter-cuts.jpg)
- All 107 speech windows in the finished AAC matched the source narration at zero measured lag on a 5 ms grid. The lowest envelope correlation was 0.99777. Offline, unprompted recognition recovered the signs, numbers and units in the opening, the three standard deviations, the sepsis calculation and both final interval bounds. [All-cue comparison](evidence/6acde80/viewer/final-all-cues.json) · [Audio recognition record](evidence/6acde80/asr-delivered.json)
- The first, middle and last captions in each chapter gave 21 sampled cues. The largest measured boundary error was 45 ms against the 200 ms limit. Captions used at most two lines, 42 characters per line and 16.8 characters per second. Integrated loudness was −18.09 LUFS and true peak was −3.40 dBTP. [Machine verification](evidence/6acde80/verification-portable.json)
- At the final local path, both 1920 × 1080 H.264 movies decoded in full at 30 fps. The video and 48 kHz AAC streams each run 485.700 seconds. Both movies have seven chapter markers and identical AAC payloads. SRT, WebVTT, transcript and both chapter indexes matched the measured narration. All eight entries in the delivery checksum manifest verified. [Installed verification](evidence/6acde80/verify-installed.txt) · [Checksums](evidence/6acde80/delivery.sha256) · [Checksum results](evidence/6acde80/installed-checksums.txt) · [Machine-readable chapter index](evidence/6acde80/chapters.json)

## Rebuild and recovery checks

At `d0be21d`, a clean checkout passed all 47 tests and rebuilt all seven chapters in an empty build directory. A second build replaced the previous worktree delivery. Both full verification runs decoded the two movies, and both produced the same eight checksums. The films, subtitles, transcript and chapter indexes matched the reviewed release byte for byte. The opening estimate appeared at 25.033 seconds and its narration finished at 29.580 seconds. [Rebuild results and checksums](evidence/d0be21d/qualification.txt)

Assembly rejected a black replacement for chapter 01 with the correct resolution and frame count. Rerendering restored the original picture and reveal times. A missing caption font left all 46 files in the prior delivery intact, and restoring the font allowed installation to finish. The verifier also rejected separate timing fixtures that exceeded the film, speech and visual deadlines. With the chapter 01 timing file absent, the speech audit used chapter 02’s embedded start at 44.200 seconds and matched every authored token. [Recorded failure cases](evidence/d0be21d/qualification.txt) · [Regression tests for interrupted and concurrent builds](tests/test_delivery_install.py)

The directory exchange ran on macOS. The Linux implementation still needs a native test.

## Reproduction and scope

The tested host was arm64 macOS 27.0.1 with Python 3.11.18, uv 0.13.6, Manim Community 0.19.0 and FFmpeg 9.0.2. The installed macOS Samantha voice generated the narration. All patient data and mortality intervals are illustrative. The review used rendered media and offline speech recognition. Comprehension and perceived pace have yet to be tested with clinical learners. [Build and verification commands](README.md) · [Subtitle file](evidence/6acde80/covariate-adjustment.srt) · [WebVTT](evidence/6acde80/covariate-adjustment.vtt) · [Chapter index](evidence/6acde80/chapters.json)
