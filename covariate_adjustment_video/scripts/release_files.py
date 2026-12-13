"""Serialize local build writers and exchange complete delivery directories."""

from contextlib import contextmanager
import ctypes
import errno
import fcntl
import os
from pathlib import Path
import shutil
import sys
from tempfile import TemporaryDirectory


@contextmanager
def build_lock(directory):
    directory.mkdir(parents=True, exist_ok=True)
    # The lock stays outside the directory exchanged at installation.
    with (directory / ".production.lock").open("a+b") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        yield


def install_directory(candidate, destination):
    """Use one filesystem operation, including when a populated delivery exists."""
    if not destination.exists():
        os.rename(candidate, destination)
        return
    libc = ctypes.CDLL(None, use_errno=True)
    source, target = os.fsencode(candidate), os.fsencode(destination)
    if sys.platform == "darwin" and hasattr(libc, "renamex_np"):
        exchange = libc.renamex_np
        exchange.argtypes = [ctypes.c_char_p, ctypes.c_char_p, ctypes.c_uint]
        result = exchange(source, target, 2)  # RENAME_SWAP
    elif sys.platform.startswith("linux") and hasattr(libc, "renameat2"):
        exchange = libc.renameat2
        exchange.argtypes = [ctypes.c_int, ctypes.c_char_p, ctypes.c_int, ctypes.c_char_p, ctypes.c_uint]
        result = exchange(-100, source, -100, target, 2)  # AT_FDCWD, RENAME_EXCHANGE
    else:
        raise OSError(errno.ENOTSUP, "Atomic delivery exchange is unavailable", str(destination))
    if result != 0:
        error = ctypes.get_errno()
        raise OSError(error, f"Could not exchange the delivery: {os.strerror(error)}", str(destination))


@contextmanager
def staged_delivery(destination, replacing=()):
    """Preserve other files and install the candidate only after the caller succeeds."""
    destination = destination.resolve()
    destination.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix=".ca-release-", dir=destination.parent) as scratch:
        candidate = Path(scratch) / "deliverables"
        if destination.exists():
            def omit_managed_files(directory, names):
                return replacing if Path(directory) == destination else ()
            shutil.copytree(destination, candidate, symlinks=True, ignore=omit_managed_files)
        else:
            candidate.mkdir()
        yield candidate
        install_directory(candidate, destination)
