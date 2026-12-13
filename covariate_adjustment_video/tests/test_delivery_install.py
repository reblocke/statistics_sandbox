"""First installation, interrupted replacement, writer exclusion and build preflight."""

import argparse
from pathlib import Path
import select
import subprocess
import sys
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest
from unittest.mock import patch

from scripts import build, release_files


class DeliveryInstallTests(unittest.TestCase):
    def test_interruption_and_failed_exchange_preserve_the_delivery(self):
        with TemporaryDirectory() as directory:
            out = Path(directory) / "deliverables"
            for previous in (False, True):
                with self.subTest(previous=previous):
                    if previous:
                        with release_files.staged_delivery(out) as stage:
                            (stage / "film").write_bytes(b"previous")
                    with self.assertRaises(KeyboardInterrupt):
                        with release_files.staged_delivery(out, replacing=("film",)) as stage:
                            (stage / "film").write_bytes(b"candidate")
                            raise KeyboardInterrupt
                    self.assertEqual(out.exists(), previous)
                    if previous:
                        with patch.object(release_files, "install_directory", side_effect=OSError("exchange failed")):
                            with self.assertRaisesRegex(OSError, "exchange failed"):
                                with release_files.staged_delivery(out, replacing=("film",)) as stage:
                                    (stage / "film").write_bytes(b"candidate")
                        self.assertEqual((out / "film").read_bytes(), b"previous")
            self.assertEqual(list(out.parent.glob(".ca-release-*")), [])

    def test_second_process_waits_for_build_lock(self):
        script = ("from pathlib import Path\n"
                  "from scripts.release_files import build_lock\n"
                  "import sys\n"
                  "print('waiting', flush=True)\n"
                  "with build_lock(Path(sys.argv[1])):\n"
                  "    print('acquired', flush=True)\n")
        with TemporaryDirectory() as directory:
            with release_files.build_lock(Path(directory)):
                process = subprocess.Popen([sys.executable, "-c", script, directory], cwd=build.ROOT,
                                           stdout=subprocess.PIPE, text=True)
                self.addCleanup(process.kill)
                self.addCleanup(process.stdout.close)
                self.assertEqual(process.stdout.readline().strip(), "waiting")
                self.assertFalse(select.select([process.stdout], [], [], 0.1)[0])
            self.assertEqual(process.wait(timeout=5), 0)
            self.assertEqual(process.stdout.readline().strip(), "acquired")

    def test_full_build_rejects_slow_audio_before_rendering(self):
        args = SimpleNamespace(command="build", jobs=1, rate=137, tempo=0.84, decode=True)
        receipt = {"chapter": "01", "frames": 300 * build.FPS + 1}
        with (patch.object(build, "build_audio"), patch.object(build, "render_video") as render,
              patch.object(build, "assemble") as assemble,
              patch.object(build, "measured_chapters", return_value=[receipt])):
            with self.assertRaisesRegex(ValueError, "5:00"):
                build.run_command(args, argparse.ArgumentParser())
        render.assert_not_called()
        assemble.assert_not_called()
