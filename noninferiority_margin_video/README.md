# Noninferiority: testing what matters

Would four fewer clinic visits be worth a higher chance that your knee still hurts in four weeks? In the first fictional trial, a patient panel specifies the exchange it would accept. Give both courses the same visit schedule and the trial still passes, even though the reason for accepting less pain relief has disappeared.

At 0:43, the second trial offers the same four fewer visits in serious illness. It estimates two additional deaths per 100 on the new treatment, with a 95% confidence interval from 0.5 to 3.5 more. Meeting a five-point protocol margin gives the patient no reason to accept that loss of survival. The historical and enrollment examples show why neither past efficacy nor the number of patients a trial can recruit resolves that choice. The film runs 3:16. [Captioned film](build/deliverables/noninferiority-margin.captioned.mp4) · [Clean film](build/deliverables/noninferiority-margin.mp4) · [Transcript](build/deliverables/transcript.md) · [Verification](VERIFICATION.md) · [Master specification](tickets/00-master.md)

## Local build

Run from `noninferiority_margin_video/`. Use Python 3.11, uv, Cairo, Pango, pkg-config, and a build of FFmpeg with ffprobe, libx264, and AAC. On macOS the Homebrew formulae are `python@3.11 uv cairo pango pkgconf ffmpeg`. The film uses Arial through Pango and builds without LaTeX. Where necessary, point `NI_FONT` to a different installed sans-serif family and `NI_CAPTION_FONT` to its TrueType file. Review the raster again after a font change.

| Task | Command |
| --- | --- |
| Install the locked environment | `uv sync --locked --python 3.11` |
| Run pure calculation tests without Manim | `PYTHONPATH=src python3 -m unittest discover -s tests -p test_statistics.py -v` |
| Reproduce the independent base R oracles | `Rscript --vanilla tests/reference_oracles.R` |
| Run all calculation and media tests | `uv run --locked python -m unittest discover -s tests -v` |
| List the chapter order and scene classes | `uv run --locked python scripts/build.py list` |
| Synthesize narration and measure timing | `uv run --locked python scripts/build.py audio` |
| Preview a narrated chapter | `uv run --locked python scripts/build.py render --quality preview 06` |
| Preview all chapters individually | `uv run --locked python scripts/build.py render --quality preview` |
| Assemble an optional 480p whole-film preview | `uv run --locked python scripts/build.py build --quality preview` |
| Build the final film and decode both editions | `uv run --locked python scripts/build.py build --decode` |
| Reverify delivery and regenerate checksums | `uv run --locked python scripts/build.py verify --decode` |
| Check the visit schedules, paired trial intervals, protocol margin, treatment bars and planning distances | `uv run --locked python scripts/check_geometry.py` |
| Inspect the final sequence and scan each frame | `uv run --locked python scripts/review_frames.py --quality final --scan` |
| Scan a renamed captioned movie against its clean copy | `uv run --locked python scripts/review_frames.py --scan --video captioned.mp4 --clean-video clean.mp4 --output build/review/renamed` |

The supplied narration uses the local macOS Samantha voice used in the companion films. To build with recorded speech, place one WAV per authored cue at `DIRECTORY/NN/beat-id-NN.wav` with each beat's cue numbering starting at 01. Pass `--recordings DIRECTORY` to `audio`, `render`, or `build`. Use `--jobs 1` if the render host benefits from serial execution. Build assets stay under `build/` unless `NI_BUILD_DIR` points elsewhere. After the prerequisites and voice are installed, all production stages run locally. The optional speech review script needs `pywhispercpp` and existing local Whisper model weights. Neither is a build dependency.

## Inputs and outputs

- `src/noninferiority_margin/fixtures.py` defines both trial estimates, visit schedules, the panel and protocol margins, exact historical risks and separate planning assumptions. `calculations.py` uses proportions for binomial variance and explicitly converts to percentage points. Graphics use the calculated values. The authored narration states the corresponding rounded values in spoken form.
- `chapters.json` sets the order. `narration/NN.json` contains the spoken phrases and question holds. The builder measures the spoken sentences and uses the same sample clock for scene cues, chapter start times, captions and the transcript. The chapter IDs in viewing order are 06, 03, 04, 05 and 10. Replacing speech triggers timing and render regeneration. Standalone assembly and verification check that the authored narration still matches its measured timing receipt.
- `build/preview/` contains the individually narrated 480p chapters. `build/video/final/` contains the 1080p picture tracks for the five current chapters. The corresponding WAVs, frame-exact timing receipts, reveal timecodes, QA samples and production logs are under `build/audio/`, `build/timing/`, `build/marks/`, `build/review/` and `build/logs/`.
- `build/deliverables/` contains clean and captioned 1080p MP4s, SRT and VTT captions, a transcript, chapter boundaries, an overview sheet, all four chapter cuts, review evidence and SHA-256 checksums. Generated media is ignored by Git.

The assembly receipt records each chapter's render settings and picture hash in viewing order. Both `assemble` and `verify` check the chapter pictures, measured timing and WAVs. After editing a scene, changing a font or replacing a picture, run `build --decode` to render and verify the complete edition. This command also upgrades older render stamps and assembly receipts.

The builder prepares both movies and their sidecars in one directory under `build/assembly/<quality>/`. Once the requested checks succeed, it switches the public paths to that directory. A failed build leaves the preceding edition available. `assemble` performs the same switch after muxing. Use `build --decode` when delivery requires full verification before the switch. The previous edition and its review evidence stay on disk. Independently rendered `build/preview/NI*.mp4` clips have their own render command and are excluded from the whole-preview checksum inventory.

A frame scan of `*.captioned.mp4` finds the clean `*.mp4` sibling automatically. Supply `--clean-video` for other names. A `{chapter}` placeholder in both paths scans separate chapter pairs on their local clocks. For a whole movie the scanner uses the embedded chapter times, even if you request sample sheets for only one chapter. The scan receipt lists the checks it ran and the timed cues it covered.

## Method notes

Both fictional trials have a constructed new-minus-standard difference of +2 percentage points and a 95% normal interval of +0.5 to +3.5. The five-point pain margin is a stipulated preference for a particular four-visit saving. The five-point mortality margin is a protocol choice. The open circle at +3 in the mortality trial marks a possible excess inside the interval. The whole interval favors standard care for survival.

The historical worlds use exact risks. Lowering untreated mortality from 20% to 13% reverses the 50% preservation rule. Standard care still has 10% mortality, the new treatment still has 12%, and each person who switches saves four trips.

The planning example assumes 10% mortality in both arms, balanced enrollment and a fixed variance proxy of .18. Quadrupling enrollment halves both the anticipated interval half-width and the margin that gives 90% power under equal mortality. The observed width can differ from the planning value.

Tweed and colleagues distinguish replacing an existing treatment from making another effective option available. The FDA guidance discusses historical efficacy, preservation of effect, constancy and assay sensitivity. McCaskey and Rainey explain how to evaluate substantive claims against a whole confidence interval. [Tweed et al., BMJ 2024](https://doi.org/10.1136/bmj-2023-078000) · [FDA guidance, §§III.C–D](https://www.fda.gov/media/78504/download) · [McCaskey and Rainey, 2015](https://www.carlislerainey.com/papers/meaningful.pdf)
