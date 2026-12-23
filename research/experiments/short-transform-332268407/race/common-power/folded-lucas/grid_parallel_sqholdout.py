"""Cross-check the orbit hits with the installed grid and replayable divisors."""
from hashlib import sha256
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
from time import process_time

import numpy as np
from flint import arb, ctx

from grid_parallel_sqgaps import SURVIVORS, survivor_flags as original
from grid_parallel_sqlines import pixels
from grid_parallel_sqperiod import TRIAL, repeat_hits
from grid_parallel_sqprimitive import HEIGHT, LAST, ROWS, WIDTH
from grid_parallel_sqsplits import strips

BOUND = 70_000_000
FACTOR = 69_566_521
POSITIONS = {14_642_632, 28_431_502}
FILE = Path(__file__).with_suffix(".u32le")
DIGEST = "4625e72fafbca498fecc25579c17fd7d288e29f1f0506e8330f77c5f68d882db"
SURVIVING = 6_834_896
MASK_DIGEST = "22f51704c96484e737597bebbc167f7f540630d6ee408b032caf1518e131241b"


def survivor_flags():
    """Return a new open-position mask in ascending r, one byte per position."""
    data = FILE.read_bytes()
    if sha256(data).hexdigest() != DIGEST:
        raise ValueError("Unexpected holdout witness file")
    flags = original()
    flags[np.frombuffer(data, dtype="<u4")[::2]-1] = 0
    return flags


def interval(folder, exe, trials, lower, upper):
    subset = trials[(trials > lower) & (trials <= upper)]
    subset.tofile(folder/"primes")
    out = folder/"hits"
    run(["rtk", "proxy", exe, folder/"mask", folder/"primes", out,
         str(upper), str(lower)], check=True)
    assert out.stat().st_size % 8 == 0
    hits = np.fromfile(out, dtype="=u4").reshape(-1, 2)
    assert np.all(hits[1:, 1] >= hits[:-1, 1])
    assert np.all(np.isin(hits[:, 1], subset))
    return hits


def verify(hits, flags):
    """Reconstruct every v with interval arithmetic and use the original exponents."""
    start = process_time()
    rs = hits[:, 0]
    assert np.all((rs >= 1) & (rs <= LAST))
    assert len(np.unique(rs)) == len(rs) and np.all(flags[rs-1])
    alpha = arb(3).log()/arb(2).log()
    for r, p in hits.tolist():
        v = HEIGHT - int((alpha*r).floor().unique_fmpz())
        v += (1-r-v) % 2
        assert (1 + pow(2, 4*v+2, p)*pow(3, 4*r+2, p)) % p == 0
    print("Verified witnesses, CPU", len(rs), round(process_time()-start, 4))
    grid = tuple(strips())
    orbit = {r for r in repeat_hits(FACTOR, grid) if flags[r-1]}
    assert orbit == POSITIONS
    print("Orbit positions with first factor", hits[np.isin(rs, list(orbit))].tolist())
    assert set(map(tuple, hits[np.isin(rs, list(orbit))].tolist())) == {
        (14_642_632, FACTOR), (28_431_502, 32_765_569)
    }
    flags[rs-1] = 0
    assert flags.sum() == SURVIVORS - len(rs) == SURVIVING
    print("Remaining by half", int(flags[:26_198_791].sum()), int(flags[26_198_791:].sum()))
    print("Screened, remaining, ratio", len(rs)/SURVIVORS, int(flags.sum()),
          LAST/int(flags.sum()))
    digest = sha256(np.packbits(flags, bitorder="little")).hexdigest()
    print("Final packed SHA256", digest)
    assert digest == MASK_DIGEST


def replay(folder):
    assert __debug__
    ctx.prec = 144
    ctx.threads = 1
    trials = pixels(BOUND)
    fresh = trials[trials > TRIAL]
    assert len(fresh) == 535_928 and FACTOR in fresh
    print("Eligible primes from viewer", len(fresh), fresh[0], fresh[-1])
    expected = -np.expm1(np.log1p(-4/(fresh.astype(float)-1)).sum())*SURVIVORS
    print("Independent equal-residue model, expected hits", expected)
    flags = original()
    mask = np.ones((WIDTH, ROWS), dtype=np.uint8)
    np.subtract(1, flags, out=mask.ravel()[:LAST])
    mask.T.copy().tofile(folder/"mask")
    del mask
    exe = folder/"screen"
    run(["rtk", "proxy", "clang++", "-std=c++17", "-O3", "-Wall", "-Wextra",
         "-fsanitize=signed-integer-overflow", "-fno-sanitize-recover=all",
         Path(__file__).with_name("grid_parallel_sqlines.cpp"), "-o", exe], check=True)
    assert len(interval(folder, exe, trials, TRIAL-100_000, TRIAL)) == 0
    hits = interval(folder, exe, trials, TRIAL, BOUND)
    verify(hits, flags)
    return hits.astype("<u4").tobytes()


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertion checks")
    with TemporaryDirectory() as tmp:
        result = replay(Path(tmp))
        print("Witness SHA256", sha256(result).hexdigest())
        assert sha256(result).hexdigest() == DIGEST
        if not FILE.exists():
            with FILE.open("xb") as stream:
                stream.write(result)
        assert result == FILE.read_bytes()
        assert sha256(np.packbits(survivor_flags(), bitorder="little")).hexdigest() == MASK_DIGEST
