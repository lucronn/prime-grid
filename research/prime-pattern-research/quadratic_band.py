"""Rebuild and independently extend the pinned quadratic Proth mask by one bit."""

from ctypes import CDLL, c_ubyte, POINTER
from hashlib import sha256
from math import ceil, log, log1p
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
from time import perf_counter, process_time


PREVIOUS = (Path.home() / "Library/Application Support/eff-prime-search"
            / "short-transform-332268407/race/common-power/folded-lucas")
sys.path.append(str(PREVIOUS))
import proth_cm58lowpart as previous

N = 13_332_059
MASK_HASH = "b4bece803856920e4d6a8831f06a32f8405de1d2767fc3a29fba83c3ca6565fd"


def apply(function, live):
    function.argtypes = [POINTER(c_ubyte)]
    function.restype = None
    start = process_time()
    function((c_ubyte * len(live)).from_buffer(live))
    print(function.__name__, "CPU seconds", process_time() - start, flush=True)


def extend(live, check=True):
    assert len(live) == 2**26 and sha256(live).hexdigest() == previous.MASK_HASH
    with TemporaryDirectory() as folder:
        library = Path(folder) / "band.dylib"
        source = Path(__file__).with_suffix(".cpp")
        subprocess.run(["clang++", "-std=c++17", "-O3", "-Wall", "-Wextra", "-Werror",
                        "-shared", "-fPIC", str(source), "-o", str(library)], check=True)
        kernel = CDLL(str(library))
        if check:
            reference = live.copy()
        apply(kernel.norm_sieve, live)
        if check:
            apply(kernel.prime_sieve, reference)
            assert reference == live
    assert live.count(1) == N and sha256(live).hexdigest() == MASK_HASH
    return live


def mask(check=True):
    previous.ctx.threads = 1
    start = process_time()
    live = previous.mask()
    print("Prior mask CPU seconds", process_time() - start, flush=True)
    return extend(live, check)


def price(live):
    n = live.count(1)
    print("Remaining, excluded, SHA-256", n, len(live) - n, sha256(live).hexdigest())
    tests = ceil(log(.5) / log1p(-1.78825 / n))
    print("Tests, years through replay, seconds per survivor", tests,
          ((tests + 1) * 2_300_000 + 1000) / 31_536_000, 26_935_000 / n)
    print("Surviving fraction, yield ratio", n / previous.N, previous.N / n)
    print("Multiplicity ceiling, spare nonzero tags", 332_192_870 // 25, 13_631_488 - n)


if __name__ == "__main__":
    start = perf_counter()
    price(mask())
    print("Full elapsed seconds", perf_counter() - start)
