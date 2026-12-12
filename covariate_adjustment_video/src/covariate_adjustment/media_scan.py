"""Sequential picture checks on delivered Manim movies."""

import subprocess

import numpy as np


def scan_video(path, clean=None, *, cues=(), fps=30):
    """Read every frame in presentation order and flag brief luma excursions."""
    width, height = 192, 108
    region = int(height * 0.80)
    blanks, flashes, caption_intrusions, missing_captions = [], [], [], []
    clean_in_caption_zone, unexpected_captions = [], []
    before, previous = None, None
    frame = -1
    cue_index = 0
    largest_top_change = 0

    def luma(source):
        command = [
            "ffmpeg", "-nostdin", "-v", "error", "-threads", "2", "-i", str(source),
            "-map", "0:v:0", "-filter_threads", "1", "-vf", f"scale={width}:{height}:flags=area",
            "-fps_mode", "passthrough", "-f", "rawvideo", "-pix_fmt", "gray", "-",
        ]
        with subprocess.Popen(command, stdout=subprocess.PIPE) as process:
            try:
                for data in iter(lambda: process.stdout.read(width * height), b""):
                    yield np.frombuffer(data, dtype=np.uint8).reshape(height, width).astype(np.int16)
            finally:
                process.stdout.close()
                if process.wait():
                    raise RuntimeError(f"Sequential decode failed for {source}")

    original = luma(clean) if clean else iter(())
    for frame, picture in enumerate(luma(path)):
        top = picture[:region]
        if np.count_nonzero(top > 75) < 8:
            blanks.append(frame)
        if before is not None and np.abs(before - top).mean() < 0.18:
            if min(np.abs(before - previous).mean(), np.abs(top - previous).mean()) > 0.85:
                flashes.append(frame - 1)
        before, previous = previous, top
        base = next(original, None) if clean else picture
        if base is None:
            raise ValueError("Captioned video has more frames than clean video.")
        if np.count_nonzero(base[region + 1:] > 75) > 25:
            clean_in_caption_zone.append(frame)
        if clean:
            delta = np.abs(picture - base)
            # One reduced frame pixel straddles the 80% boundary. Leave a one-pixel guard.
            top_change = int(np.count_nonzero(delta[:region - 1] > 12))
            largest_top_change = max(largest_top_change, top_change)
            if top_change > 40:
                caption_intrusions.append(frame)
            now = frame / fps
            while cue_index < len(cues) and cues[cue_index][1] < now:
                cue_index += 1
            changed = np.count_nonzero(delta[region:] > 12)
            if cue_index < len(cues):
                start, end = cues[cue_index]
                if start + 0.07 < now < end - 0.07 and changed < 8:
                    missing_captions.append(frame)
            previous_end = cues[cue_index - 1][1] if cue_index else -1
            next_start = cues[cue_index][0] if cue_index < len(cues) else float("inf")
            if cues and previous_end + 0.07 < now < next_start - 0.07 and changed >= 8:
                unexpected_captions.append(frame)
    if clean and next(original, None) is not None:
        raise ValueError("Clean video has more frames than captioned video.")
    return {
        "video": str(path), "frames_scanned": frame + 1, "low_luma_content_frames": blanks,
        "isolated_large_luma_excursions": flashes, "possible_caption_intrusions": caption_intrusions,
        "possible_captions_outside_cues": unexpected_captions,
        "possible_missing_captions": missing_captions, "max_changed_pixels_above_caption_zone": largest_top_change,
        "possible_clean_content_in_caption_zone": clean_in_caption_zone,
    }
