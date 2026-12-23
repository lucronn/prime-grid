"""Screen the full signed grid using one progression of Prime Grid pixels."""
from ctypes import CDLL, c_int
from hashlib import sha256
from pathlib import Path
from subprocess import run
from sys import argv
from tempfile import TemporaryDirectory
from time import process_time

import numpy as np
from flint import ctx, fmpz

from grid_aurif_bands import report_rows
from grid_aurif_tower import ROWS, WIDTH, first_columns, initial_mask
from grid_companion_powers import viewer_sieve
from grid_straight_check import LAST

MASK = Path(__file__).with_suffix(".bits")
CHECKS = {
    1_000_000: "d927499b08a1789f6edd93502dee77804ae0d7f5d2a14b17def57f704c8d0f08",
    5_000_000: "739b05fde31f7e5778a9d1aaf7b9e3ea904f13dae386e89e56991c168e54b500",
    10_000_000: "25d198da0626974819d5e0d73030b5ef209b3dbe4945844a8c09a615c6b1e7bc",
    LAST: "bc6e0a779bd34a6b5e800f0d94992d2bbe75410a2a611de65a0d0a326b701735",
}


def pixels():
    raw = viewer_sieve(LAST, """
    const n = Math.floor((last-1)/6250);
    process.stdout.write(primeProgression(1+6250*n, n, 6250).reverse());
    """)
    assert len(raw) == (LAST-1)//6250
    primes = (np.flatnonzero(np.frombuffer(raw, np.uint8)) + 1)*6250 + 1
    assert np.array_equal(primes, [q for q in range(6251, LAST+1, 6250)
                                   if fmpz(q).is_prime()])
    print("Progression length, prime pixels", len(raw), len(primes))
    return primes.astype(np.uint32)


def build(directory):
    library = Path(directory) / "pixels.so"
    run(["rtk", "proxy", "c++", "-O3", "-std=c++17", "-shared", "-fPIC", "-Wall", "-Wextra",
         Path(__file__).with_suffix(".cpp"), "-o", library], check=True)
    screen = CDLL(str(library)).screen_pixels
    ints = np.ctypeslib.ndpointer(np.int32, ndim=1, flags="C_CONTIGUOUS")
    screen.argtypes = [np.ctypeslib.ndpointer(np.uint32, ndim=1, flags="C_CONTIGUOUS"),
                       c_int, ints, ints,
                       np.ctypeslib.ndpointer(np.uint8, ndim=2, flags="C_CONTIGUOUS"),
                       np.ctypeslib.ndpointer(np.uint64, ndim=2, flags="C_CONTIGUOUS")]
    screen.restype = None
    return screen


def sweep(primes, screen):
    starts = np.fromiter(first_columns(), dtype=np.int32)
    assert (ROWS, WIDTH, LAST) == (range(5, 16_300), 512, 536_838_145)
    shifts = np.array([(5**i).bit_length()-1 for i in range(6)], dtype=np.int32)
    base = initial_mask(starts)
    mask = base.copy()
    stats = np.zeros((len(primes), 4), dtype=np.uint64)
    snapshots = [base]
    cpu = 0.
    begin = 0
    for cut in (1_000_000, 5_000_000, 10_000_000, 50_000_000, 100_000_000, LAST):
        end = int(np.searchsorted(primes, cut, side="right"))
        start = process_time()
        screen(primes[begin:end], end-begin, starts, shifts, mask, stats[begin:end])
        cpu += process_time()-start
        totals = stats[:end].sum(axis=0)
        counts = np.bincount(mask.ravel())
        signed = [int(counts[i]+counts[3]) for i in (1, 2)]
        assert all(n + int(count) == 7_044_424 for n, count in zip(signed, totals[2:]))
        digest = sha256(mask).hexdigest()
        print(cut, "primes", end, "signed", signed, "left", sum(signed),
              "new removals", int(stats[begin:end, 2:].sum()), "digest", digest)
        if cut in CHECKS:
            assert digest == CHECKS[cut]
        if cut in (1_000_000, 10_000_000):
            snapshots.append(mask.copy())
        begin = end
    print("Matching CPU seconds", cpu)
    assert totals.tolist() == [17983405, 3967435, 3592991, 3593559]
    assert len(primes) == 11_323 and signed == [3451433, 3450865]
    print("Matches, cancelled, positive and negative exclusions", totals.tolist())
    print("Primes with any raw hit, any new exclusion",
          np.count_nonzero(stats[:, 0] > stats[:, 1]),
          np.count_nonzero(stats[:, 2:].sum(axis=1)))
    ranked = np.argsort(stats[:, 2:].sum(axis=1))[::-1]
    later = ranked[primes[ranked] > 10_000_000]
    assert primes[later[0]] == 25_918_751
    assert stats[later[0]].tolist() == [641768, 128355, 113694, 113746]
    print("Most new exclusions above 10M",
          [(int(primes[i]), stats[i].tolist()) for i in later[:4]])
    report_rows(*snapshots, mask)
    return mask


def pack(mask):
    # Four consecutive columns per byte, starting in the two low bits.
    shifts = np.array([0, 2, 4, 6], dtype=np.uint8)
    packed = np.bitwise_or.reduce(mask.reshape(-1, 4) << shifts, axis=1)
    restored = (packed[:, None] >> shifts) & 3
    assert np.array_equal(restored.reshape(mask.shape), mask)
    print("Packed bytes and digest", packed.size, sha256(packed).hexdigest())
    return packed.tobytes()


if __name__ == "__main__":
    if not __debug__ or argv[1:] not in ([], ["--record"]):
        raise SystemExit("Run with assertions and optional --record to create a new mask")
    ctx.threads = 1
    with TemporaryDirectory() as folder:
        data = pack(sweep(pixels(), build(folder)))
    if "--record" in argv:
        with MASK.open("xb") as output:
            output.write(data)
    elif MASK.exists():
        assert MASK.read_bytes() == data
