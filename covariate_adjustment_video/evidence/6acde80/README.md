# Evidence for the December 12, 2026 film

This archive records the review of the 8:05.700 film at source commit `6acde80ddbdaa8684331957ebda7a0406d3e073a`. The two MP4 hashes identify the exact pictures and narration reviewed. The AAC payload hash identifies the encoded audio common to both editions. [Release record](release.json) · [Original delivery checksums](delivery.sha256) · [Verification report](../../VERIFICATION-8m05.md)

The original installed delivery contained each file named in `delivery.sha256`. The archived transcript, chapter index in JSON, SRT and WebVTT are byte-for-byte copies. The portable copies of the machine report, picture scan and sample index express media filenames relative to the build directory. The checksum for `verification.json` in the original delivery manifest applies to the original serialization. Run `shasum -a 256 -c evidence.sha256` from this directory to check the archived files themselves. [Machine report](verification-portable.json) · [Picture scan](sequence-scan.json) · [Picture sample index](picture-samples.json)

The independent viewer’s report is preserved as written. Its 66 frame observations are collected by chapter in `viewer/frame-times.json`. Each entry gives the label, decoded time and requested time in seconds. Two of the reviewed images are included below. The review describes the original run and its limitations for judging learner comprehension. [Independent viewer review](viewer/VIEWER-REVIEW.md) · [Frame observations](viewer/frame-times.json) · [Replay commands](../../README.md#replay-the-review)

![Final frame of the preceding chapter, first frame of the following chapter, and another frame half a second later for all six cuts](viewer/chapter-cuts.jpg)

![The unadjusted standard deviation of 0.65 g/dL appears during its spoken cue, followed by the adjusted standard deviation of 0.18 g/dL during the next cue](viewer/standard-deviations.jpg)
