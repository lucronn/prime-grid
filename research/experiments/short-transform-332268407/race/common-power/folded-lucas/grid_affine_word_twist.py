"""Screen the powered Gaussian grid by matching two lists of field residues."""
from ctypes import CDLL, c_int, c_uint32, c_void_p
from hashlib import sha256
from math import ceil, comb, exp, expm1, log
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz

from grid_affine_word_shifts import RATE, YEAR
from grid_affine_word_twist_density import progression
from grid_diagonal_holdout import STEP, WINNER, signed_offsets
from grid_parallel_sqactual import gaussian
from grid_strip_holdout import small_primes


J, K = 21, 54
M = 1 << J
SIDE = 2560
CUTOFF = 42


def factors():
    rows = []
    q = 38_570_001
    while len(rows) < SIDE:
        if fmpz(q).is_prime():
            x, y = gaussian(q)
            assert x*x+y*y == q and x % 2 == 1 and y % 2 == 0
            rows.append((x, y, q))
        q += 4
    assert rows[-1][2]**2 < 1 << K
    return np.asarray(rows, dtype=np.uint32)


def size_check(data):
    counts = []
    for i in (0, SIDE//2-1):
        norm = int(data[i, 2])*int(data[i+SIDE//2, 2])
        bits = M*arb(norm << (2*K)).log()/arb(2).log()
        # The relative perturbation by the cross term is smaller than 2^-100.
        for radix in (2, 10):
            length = bits*arb(2).log()/arb(radix).log()
            digits = int(length.floor().unique_fmpz())+1
            assert digits-1+arb(2)**-90 < length < digits-arb(2)**-90
            counts.append(digits)
    assert min(counts[1::2]) >= 100_000_000
    print("Minimum and maximum, binary and decimal lengths", counts)


def trials():
    split = range(4*M+1, 1 << CUTOFF, 4*M)
    inert = range(2*M-1, 1 << CUTOFF, 2*M)
    primes = sorted(q for candidates in (split, inert) for q in candidates if fmpz(q).is_prime())
    trial = list(small_primes(1 << ((CUTOFF+1)//2)))
    assert primes == sorted(progression(4*M, 1, CUTOFF, trial) + progression(2*M, -1, CUTOFF, trial))
    roots = [int(fmpz(-1).sqrtmod(q)) if q % 4 == 1 else 0 for q in primes]
    assert primes[0] > 1 << 26
    print("Split and inert counts, first prime", len(roots)-roots.count(0), roots.count(0), primes[0])
    return np.array(primes, dtype=np.uint64), np.array(roots, dtype=np.uint64)


def compile_join(temp):
    target = Path(temp)/"twist.so"
    source = Path(__file__).with_suffix(".cpp")
    run(["rtk", "proxy", "clang++", "-std=c++17", "-O3", "-fPIC", "-shared",
         "-Wall", "-Wextra", "-Werror", str(source), "-o", str(target)], check=True)
    lib = CDLL(str(target))
    lib.twist_screen.argtypes = [c_void_p, c_void_p, c_void_p, c_uint32, c_void_p, c_void_p]
    lib.verify_twist.argtypes = [c_void_p, c_void_p, c_uint32, c_void_p]
    lib.twist_screen.restype = lib.verify_twist.restype = c_int
    return lib


def check_cells(data, primes, roots, first):
    """Re-evaluate fixed locations with ordinary Python powers, including both signs."""
    for i, j in ((0, 0), (1, 1), (0, 1), (1, 0), (121, 2110), (2222, 257),
                 (SIDE-1, SIDE-1), (SIDE-1, SIDE-2)):
        a, b, p = map(int, data[i//2])
        c, d, q = map(int, data[SIDE//2+j//2])
        if i % 2:
            b = -b
        if j % 2:
            d = -d
        x, y = (a*c-b*d) << K, (a*d+b*c) << K
        expected = 0
        for index, (prime, root) in enumerate(zip(primes, roots, strict=True), 1):
            if root:
                hit = (pow(x+y*root, M, prime) == root or
                       pow(x-y*root, M, prime) == prime-root)
            else:
                sign = (-1)**((prime+1)//(2*M))
                if ((p*q << (2*K))-sign) % prime:
                    continue
                real, imag = x, y
                for _ in range(J):
                    real, imag = (real**2-imag**2) % prime, 2*real*imag % prime
                hit = (real, imag) == (0, 1)
            if hit:
                expected = index
                break
        assert expected == first[i, j]
        print("Cell and first divisor", i, j, primes[expected-1] if expected else 0)


def diagonal_counts(data, earlier, live):
    """Extend the viewer's two fixed rising bands to the prize numbers modulo STEP."""
    band = np.zeros(STEP, dtype=np.uint8)
    for label, shift in enumerate((0, WINNER), 1):
        for z in signed_offsets():
            for sign in (-1, 1):
                band[sign*(z+shift) % STEP] = label
    assert np.count_nonzero(band) == 4*len(signed_offsets())

    # Form (2^K a)^M and b^M once per arm, including both conjugates.
    x, y = data[:, :2].astype(np.int64).T
    for coord in (x, y):
        coord[:SIDE//2] *= pow(2, K, STEP)
        coord %= STEP
    for _ in range(J):
        x, y = (x*x-y*y) % STEP, (2*x*y) % STEP
    x = np.repeat(x, 2)
    y = np.repeat(y, 2)
    y[1::2] *= -1
    norm = (x*x+y*y) % STEP
    counts = np.zeros((3, 3), dtype=np.int64)
    for i in range(SIDE):
        imag = x[i]*y[SIDE:]+y[i]*x[SIDE:]
        offset = (norm[i]*norm[SIDE:]-2*imag) % STEP  # N-1
        labels = band[offset]
        counts[0] += np.bincount(labels, minlength=3)
        counts[1] += np.bincount(labels[earlier[i]], minlength=3)
        counts[2] += np.bincount(labels[live[i]], minlength=3)
    print("Outside, source, destination by stage (raw, 40 bits, 42 bits)", counts)
    assert counts[:, 1:].tolist() == [[73134, 71514], [51597, 50693], [49058, 48295]]

    # Exact threshold for the 75-test scenario, sampling without replacement.
    pool = int(counts[2, 2])
    assert 2*comb(pool-444, 75) <= comb(pool, 75) < 2*comb(pool-443, 75)


def screen(data):
    if data.shape != (SIDE, 3) or data.dtype != np.uint32 or not data.flags.c_contiguous:
        raise ValueError("Expected a contiguous array of 2,560 Gaussian factors with norms")
    primes, roots = trials()
    first = np.zeros((SIDE, SIDE), dtype=np.uint32)
    hits = np.zeros(4, dtype=np.uint64)
    with TemporaryDirectory() as temp:
        lib = compile_join(temp)
        start = process_time()
        result = lib.twist_screen(data.ctypes.data, primes.ctypes.data, roots.ctypes.data,
                                  len(primes), first.ctypes.data, hits.ctypes.data)
        assert result == 0
        duration = process_time()-start
        start = process_time()
        result = lib.verify_twist(data.ctypes.data, primes.ctypes.data, len(primes), first.ctypes.data)
        assert result == 0
        print("Join and independent verification CPU seconds", duration, process_time()-start)
    print("Split hits by sign, inert norm matches, inert hits", hits)
    check_cells(data, primes.tolist(), roots.tolist(), first)
    live = first == 0
    earlier = live | (first > np.searchsorted(primes, 1 << 40))
    assert sha256(earlier).hexdigest() == "95032f99a9524ece830d7d2d4470e0dcb090ccc72356d61e5ea71570f68abd88"
    assert sha256(live).hexdigest() == "e13237508463dd816e3f437457e8c86f6c3c1f3768c9bbe6bab5c5ba515782d2"
    for bits in range(28, CUTOFF+1, 2):
        count = np.searchsorted(primes, 1 << bits)
        keep = live | (first > count)
        print("Depth, eligible primes, survivors", bits, count, np.count_nonzero(keep))
    groups = live.reshape(SIDE//2, 2, SIDE//2, 2).sum(axis=(1, 3))
    print("Survivors per norm", np.bincount(groups.ravel()))
    print("Survival mask digest", sha256(live).hexdigest())
    diagonal_counts(data, earlier, live)
    return live


def schedule(data, live):
    """Price tests by length under the same illustrative model as the unspecialized grid."""
    correction = exp(np.euler_gamma)*CUTOFF*log(2)
    rate_limit = correction/(100_000_000*log(10))
    print("Model union-bound minimum test count", ceil(0.5/rate_limit))
    norms = np.repeat(data[:, 2].astype(np.int64), 2)
    ranked = np.empty(np.count_nonzero(live), dtype=np.int64)
    offset = 0
    for i, row in enumerate(live):
        values = norms[i]*norms[SIDE:][row]
        ranked[offset:offset+len(values)] = values
        offset += len(values)
    assert offset == len(ranked)
    ranked.sort()
    chunk = 1 << 16
    total = 0.
    previous_cost = np.zeros(2)
    for start in range(0, len(ranked), chunk):
        logs = M*(np.log(ranked[start:start+chunk])+2*K*log(2))
        exposure = total+np.cumsum(-np.log1p(-correction/logs))
        bits = np.floor(logs/log(2))+1
        squares = bits-(J+3)
        if total < log(2):
            end = int(np.searchsorted(exposure, log(2)))+1
            for i, width in enumerate((np.ceil(bits/8), 6*M*32)):
                cost = np.cumsum(squares*width)/(RATE*YEAR)
                if not start:
                    fit = int(np.searchsorted(cost, 1, side="right"))
                    target = -expm1(-log(2)/fit)
                    print("Annual tests, probability, extrapolated cutoff bits for 50%",
                          fit, -expm1(-exposure[fit-1]), CUTOFF*target/rate_limit)
                previous_cost[i] += cost[:end][-1]
            if end <= len(exposure):
                assert start+end == 3_078_175
                print("Modeled rank at 50%, years for packed writes and six channels",
                      start+end, previous_cost)
        total = exposure[-1]
    print("Density multiplier, survivors, modeled probability", correction, len(ranked), -expm1(-total))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    ctx.prec = 192
    ctx.threads = 1
    started = process_time()
    data = factors()
    size_check(data)
    live = screen(data)
    schedule(data, live)
    print("Total CPU seconds", round(process_time()-started, 3))
