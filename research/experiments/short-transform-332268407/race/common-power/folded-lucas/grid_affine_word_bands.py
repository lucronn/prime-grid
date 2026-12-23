"""Extend trial division by spacing class for the base-three Proth grid."""
from ctypes import CDLL, c_int, c_uint, c_uint64, c_void_p
from hashlib import sha256
from math import exp, expm1, isqrt, log, log1p
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
from time import process_time

import numpy as np
from flint import ctx, fmpz

import grid_affine_word_shifts as grid
from grid_affine_word_orbits import screened


OFFSET = 25
DEEP_CONTROL = "78d3959e84913609af4f7fe091608401732dc4e133063aa9eda3e9857516f630"
DEEP_FINAL = "cee004607be984780c433a02bbbe873758531d3b99397c81430f4e850bb87d0c"
# Independently computed by iterating positive powers across every column.
MASK_CONTROL = "26557296da74b379e9efc84c805c1924bba19ea896f245ff674f34eec0500974"


def compile_bands(directory):
    source = Path(__file__).with_suffix(".cpp")
    target = Path(directory)/"bands.so"
    run(["rtk", "proxy", "clang++", "-std=c++17", "-Wall", "-Wextra", "-Werror",
         "-O3", "-fPIC", "-shared", str(source), "-o", str(target)], check=True)
    lib = CDLL(str(target))
    lib.strike_band.argtypes = [c_void_p, c_uint, c_void_p, c_uint64, c_void_p, c_void_p]
    lib.verify_band.argtypes = [c_void_p, c_uint, c_void_p]
    lib.strike_band.restype = lib.verify_band.restype = c_int
    return lib


def trial_bands():
    """Sieve 1+2^(g+6)j directly. Halving the initial index advances one g."""
    max_prime = 1 << (OFFSET+19)
    small = np.fromiter(grid.small_primes(isqrt(max_prime)), np.int64)[1:]
    assert int(small[-1]) < grid.EXTENDED
    offsets = small-1
    stop = 1 << (OFFSET-6)
    for power in range(1, 26):
        offsets = (offsets+(offsets & 1)*small)//2
        if power < 7:
            continue
        g = power-6
        lower = 32 if g >= 15 else 23
        start = 1 << (lower-power)
        count = int(np.searchsorted(small, isqrt(stop << power), side="right"))
        live = bytearray([1])*stop
        live[:start] = bytes(start)
        for p, i in zip(small[:count].tolist(), offsets[:count].tolist(), strict=True):
            if i < stop:
                live[i::p] = bytes(1+(stop-i-1)//p)
        indices = np.flatnonzero(np.frombuffer(live, dtype=np.uint8))
        primes = ((indices << power)+1).astype(np.uint64)
        assert primes[0] > 1 << lower and primes[-1] < 1 << (OFFSET+g)
        assert all(fmpz(int(p)).is_prime() for p in primes[::251])
        yield g, primes


def inspect_column(rows, g, primes, factors):
    """Compare the first divisor, or its absence, at one endpoint per strip."""
    # Use the last column of one row to test the finite endpoint of this strip.
    r = (11*g) % len(rows)
    k = (2*factors.shape[1]-1) << g
    entry = int(factors[r, -1])
    for p in primes.tolist():
        if (pow(rows[r], grid.SIZE, p)*pow(2, 16*k, p)+1) % p == 0:
            assert (p-1) >> (g+6) == entry
            return
    assert entry == 0


def deep_columns(rows, g, old, factors, cutoff):
    """Recover the previously screened grid at any intermediate deep cutoff."""
    keep = old & ((factors == 0) | (factors >= 1 << (cutoff-g-6)))
    return {(rows[r], (2*i+1) << g) for r, i in zip(*np.nonzero(keep))}


def screen(rows, flags, lib):
    """Update a copy of the sieve in place. Fixed (b,k) coordinates are preserved."""
    assert len(rows) == 81 and flags.shape == (81, grid.COUNT)
    assert flags.dtype == np.bool_ and int(flags.sum()) == 8_924_558
    bases = np.array(rows, dtype=np.uint32)
    checks = {34: set(), 36: set(), 40: set()}
    times = np.zeros(3)
    total = np.zeros(3, dtype=np.uint64)
    for g, primes in trial_bands():
        live = flags[:, (1 << g)-1::2 << g]
        factors = np.zeros(live.shape, dtype=np.uint32)
        stats = np.zeros(2, dtype=np.uint64)
        started = process_time()
        result = lib.strike_band(bases.ctypes.data, g, primes.ctypes.data, len(primes),
                                 factors.ctypes.data, stats.ctypes.data)
        times[0] += process_time()-started
        assert result == 0
        total[0] += len(primes)
        total[1:] += stats
        started = process_time()
        assert lib.verify_band(bases.ctypes.data, g, factors.ctypes.data) == 0
        times[1] += process_time()-started
        started = process_time()
        inspect_column(rows, g, primes, factors)
        times[2] += process_time()-started
        if g >= 15:
            for cutoff, cells in checks.items():
                cells.update(deep_columns(rows, g, live, factors, cutoff))
        before = int(live.sum())
        live &= factors == 0
        print("g, bits, primes, active, steps, before, after", g, g+OFFSET,
              len(primes), *stats, before, int(live.sum()))
    assert [len(cells) for cells in checks.values()] == [1027, 983, 882]
    data = "".join(f"{b},{k}\n" for b, k in sorted(checks[40]))
    assert sha256(data.encode()).hexdigest() == DEEP_CONTROL
    deep = flags[:, (1 << 15)-1::1 << 15]
    data = "".join(f"{rows[r]},{(i+1) << 15}\n" for r, i in zip(*np.nonzero(deep)))
    assert sha256(data.encode()).hexdigest() == DEEP_FINAL
    assert int(flags.sum()) == 7_572_086
    assert sha256(flags).hexdigest() == MASK_CONTROL
    print("Row-major survival bytes SHA-256", MASK_CONTROL)
    print("Trial primes, active, shared steps", *total)
    print("Native sieve, verification and endpoint CPU seconds", *np.round(times, 4))
    print("New rejections, remaining", 8_924_558-int(flags.sum()), int(flags.sum()))


def schedule(exposure, squares, *, per_square):
    """Price the ranked prefix and the fractional cost of its last test."""
    score = exposure/squares if per_square else exposure
    order = np.argsort(score)[::-1]
    cumulative = exposure[order]
    np.cumsum(cumulative, out=cumulative)
    half = int(np.searchsorted(cumulative, log(2)))+1
    assert 1 < half <= len(order)
    before, after = cumulative[half-2:half]
    assert before < log(2) <= after
    last = order[half-1]
    work = int(squares[order[:half]].sum())
    seconds_per_square = 32*grid.SIZE/grid.RATE
    fractional = work - (after-log(2))/exposure[last]*squares[last]
    print("Ranked by", "exposure per square" if per_square else "probability",
          "half, boundary exposures, fractional and whole device-years",
          half, before, after, fractional*seconds_per_square/grid.YEAR,
          work*seconds_per_square/grid.YEAR)
    if per_square:
        assert half == 4_729_817
        return

    assert half == 4_728_740
    print("Independent chance across grid", -expm1(-cumulative[-1]))
    capacity = grid.YEAR/seconds_per_square
    max_tests = int(capacity//squares.min())
    assert max_tests == 56
    elapsed = squares[order[:max_tests]].cumsum()*seconds_per_square
    fit = int(np.searchsorted(elapsed, grid.YEAR, side="right"))
    assert fit == 55
    print("Tests in one year, days through 55 and 56, chance",
          fit, elapsed[fit-1:fit+1]/86400, -expm1(-cumulative[fit-1]))

    # For any 56 tests fitting the budget, penalize their lengths and refund
    # the entire budget. Even the best 56 penalized scores lose to the top 55.
    penalty = 1.706e-15
    adjusted = exposure-penalty*squares
    adjusted.partition(-max_tests)
    bound = penalty*capacity+adjusted[-max_tests:].sum()
    assert bound < cumulative[fit-1]
    print("Upper bound for feasible 56 vs top 55 exposures", bound, cumulative[fit-1])


def ranked_model(rows, flags):
    """Use the shortened two-digit exponent for each surviving label."""
    factor = exp(-sum(log1p(-1/p) for p in grid.small_primes(grid.EXTENDED)))
    exposure = np.empty(int(flags.sum()))
    squares = np.empty(len(exposure), dtype=np.uint32)
    start = 0
    mean = 0.
    for base, live in zip(rows, flags, strict=True):
        pos = np.flatnonzero(live)+1
        g = np.log2(pos & -pos).astype(np.int64)
        depth = OFFSET+g
        logs = grid.SIZE*log(base)+grid.STEP*pos*log(2)
        rate = (factor/23)*depth/logs
        mean += float(rate.sum())
        exposure[start:start+len(pos)] = -np.log1p(-rate)
        squares[start:start+len(pos)] = grid.floor_bits(base)+grid.STEP*pos-(g+6)
        start += len(pos)
    assert start == len(exposure)
    print("Mean, shortest lifted chain", mean, squares.min())
    schedule(exposure, squares, per_square=False)
    schedule(exposure, squares, per_square=True)
    # Optimistic density extrapolation with all tests at the minimum digit threshold.
    tests = int(grid.YEAR*grid.RATE//(32*grid.SIZE*int(squares.min())))
    required_rate = -expm1(-log(2)/tests)
    rate_per_bit = factor/(23 * 100_000_000 * log(10))
    print("Maximum count, required rate, implied cutoff bits under generic scaling",
          tests, required_rate, required_rate/rate_per_bit)


def screened_bands():
    if not __debug__:
        raise RuntimeError("Enable assertions for verified trial division")
    rows, flags = screened()
    with TemporaryDirectory() as directory:
        lib = compile_bands(directory)
        screen(rows, flags, lib)
    return rows, flags


if __name__ == "__main__":
    ctx.prec = 192
    ctx.threads = 1
    start_time = process_time()
    rows, flags = screened_bands()
    ranked_model(rows, flags)
    print("Replay CPU seconds", round(process_time()-start_time, 3))
