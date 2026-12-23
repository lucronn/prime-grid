"""Cubic tower approximations at the actual inverse-series read indices."""
from ctypes import CDLL, c_int
from functools import lru_cache
from itertools import product
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
from time import process_time

from flint import arb, ctx, fmpz, nmod_poly
import numpy as np

from grid_run_inverse import inverse_ratio, theta
from grid_run_locator import BLOCK, BLOCKS, OFFSETS, SCAN, PERIOD, WINDOW, impulse, response
from grid_run_trigger import AFTER, delays, locate, profiles
from grid_strip_holdout import small_primes
from proth_eta import EXPONENT
from proth_eta_products import even_parity


def build(folder):
    lib = Path(folder)/"cube.dylib"
    run(["rtk", "proxy", "clang++", "-O3", "-std=c++17", "-dynamiclib", "-Wall", "-Wextra",
         str(Path(__file__).with_suffix(".cpp")), "-o", str(lib)], check=True)
    step = CDLL(str(lib)).descend
    vector = np.ctypeslib.ndpointer(dtype=np.uint8, ndim=1, flags="C_CONTIGUOUS")
    power = np.ctypeslib.ndpointer(dtype=np.int32, ndim=1, flags="C_CONTIGUOUS")
    step.argtypes = [vector, c_int, c_int, power, c_int]
    step.restype = None
    return step


@lru_cache(None)
def coordinates(depth):
    # Tail exponents in lexicographic order with exponent of x_1 varying fastest.
    size = 3*5**(depth-1)
    idx = np.arange(size)
    digits = np.array([idx//(5**i) % 5 for i in range(depth)])
    initial = ((digits == 0) | (digits == 2)).all(axis=0)
    return initial.astype(np.uint8), 3**np.arange(1, depth+1) @ digits


def pack(v):
    return int.from_bytes(np.packbits(v, bitorder="little").tobytes(), "little")


def jump(step, depth, m):
    initial, _ = coordinates(depth)
    state = initial.copy()
    exp = np.array([16, 1], np.int32)
    r = 3**depth
    period = 2*(r//3)
    loops = max(0, (m-5)//period)
    step(state, len(state), r, exp, m-loops*period)
    if loops == 0:
        return state, exp, 0

    # Find an annihilating polynomial for this initial vector, not for a
    # random scalar projection. The numerator exponents cycle at this period.
    base = exp.copy()
    rows = {}
    basis = []
    while True:
        packed = pack(state)
        record = 1 << len(basis)
        value = packed
        while value and value.bit_length() in rows:
            v, relation = rows[value.bit_length()]
            value ^= v
            record ^= relation
        if not value:
            break
        rows[value.bit_length()] = value, record
        basis.append(packed)
        step(state, len(state), r, exp, period)
        assert np.array_equal(base, exp)
    if not basis:
        return state, exp, 0
    poly = nmod_poly([(record >> i) & 1 for i in range(len(basis)+1)], 2)
    weights = nmod_poly([0, 1], 2).pow_mod(loops, poly)
    value = 0
    for i, v in enumerate(basis):
        if weights[i]:
            value ^= v
    raw = value.to_bytes((len(state)+7)//8, "little")
    state = np.unpackbits(np.frombuffer(raw, np.uint8), count=len(state), bitorder="little")
    return state, exp, len(basis)


def read(step, depth, state, exp, k):
    # The coefficient of w^(k-1) dw is the residue after multiplying by w^(-k).
    row = state.copy()
    powers = exp.copy()
    powers[0] -= k
    step(row, len(row), 3**depth, powers, k.bit_length())
    _, weights = coordinates(depth)
    shift = int(powers[0])-int(powers[1])
    assert not row[weights+shift < -1].any()
    return int(row[weights+shift == -1].sum()) & 1


def cubic_series(depth, size):
    """Direct fractional powers at the origin, independently of the Cartier rules."""
    precision = 1 << size.bit_length()
    x = nmod_poly([0, 1], 2)
    w = x
    for _ in range(depth):
        w = (1+w.pow_trunc(3, size)).pow_trunc(pow(3, -1, precision), size) + 1
    r = 3**depth
    assert size > r
    return w.right_shift(r).pow_trunc(pow(-r, -1, precision), size-r)


def displacements(depth, limit):
    """Nonconstant terms of R(z)^(-1/3^depth) at indices 8, 16, ..., 8*limit."""
    size = 8*limit+1
    power = pow(-3**depth, -1, 1 << (size-1).bit_length())
    coeffs = theta(3*size-2).right_shift(1).coeffs()
    base = nmod_poly([int(v) for v in coeffs[::3]], 2)
    values = base.pow_trunc(power, size)
    return [i for i in range(1, limit+1) if values[8*i]]


def cutoff():
    with ctx.workprec(140):
        first = [displacements(s, 3)[0] for s in range(1, 9)]
        assert first == [1, 1, 3, 2, 1, 1, 2, 3]
        assert pow(3, 8, 32) == 1
        first_k = 3*BLOCK-1-3*OFFSETS[0]
        last_p = range(0, BLOCKS-AFTER, 2)[-1]+AFTER
        max_k = 3*(last_p+1)*BLOCK-1-3*min(OFFSETS)
        for k, target in ((first_k, 209590335), (max_k, 209590340)):
            log = (EXPONENT*arb(2).log()+arb(k).log()-arb(24).log())/arb(3).log()
            ratio = 3**(log-target)
            assert ratio < first[(target-1) % 8]
            assert 3*ratio > first[(target-2) % 8]
            print("Multiplier, sufficient depth, Bk/(24r)", k, target, float(ratio))


def check_transition(step):
    """Compare native code to literal multivariate polynomial sections."""
    for depth in range(1, 5):
        initial, _ = coordinates(depth)
        r = 3**depth
        rng = np.random.default_rng(depth)
        terms = [(3, 0), (0, 1), (0, 2), (0, 3)]
        factors = list(product(terms, repeat=depth))
        for start in (16, 1, -191897, -6):
            x0 = start//2 if start % 2 else start//2+1
            for a in (1, 2):
                exp = np.array([start, a], np.int32)
                row = rng.integers(2, size=len(initial), dtype=np.uint8)
                expected = np.zeros_like(row)
                for index in np.flatnonzero(row):
                    powers = [start]+[int(index)//5**i % 5 for i in range(depth)]
                    powers[-1] += a % 2
                    for selection in factors:
                        exponents = powers.copy()
                        for i, (x, y) in enumerate(selection):
                            exponents[i] += x
                            exponents[i+1] += y
                        if all(e % 2 for e in exponents):
                            assert exponents[0]//2 == x0
                            tail = sum((e//2)*5**i for i, e in enumerate(exponents[1:]))
                            expected[tail] ^= 1
                step(row, len(row), r, exp, 1)
                assert np.array_equal(row, expected)
                assert tuple(exp) == (x0, (a+(a % 2)*r)//2)
        for m in (1000, 1063):
            row = initial.copy()
            exp = np.array([16, 1], np.int32)
            step(row, len(row), r, exp, m)
            fast, powers, _ = jump(step, depth, m)
            assert np.array_equal(fast, row) and np.array_equal(powers, exp)
    print("32 literal sections and 8 full jump comparisons passed")


def unpack(samples):
    """Undo the unit triangular transform on a power-of-two-length prefix."""
    size = len(samples)
    assert size > 0 and size & (size-1) == 0
    raw = np.zeros(size, np.uint8)
    for j, bit in enumerate(samples):
        row = response(size, 1, size-1-j)[0]
        assert row[j] and not row[j+1:].any()
        raw[j] = bit ^ (int((raw & row).sum()) & 1)
    return raw


def zeros(count):
    """Direct certificates for raw zero bits, independent of any approximation."""
    witnesses = {}
    for q in small_primes(65535):
        if q < 5:
            continue
        offset = (-pow(2, -EXPONENT, q)-2)*pow(3, -1, q) % q
        for t in range(offset, count, q):
            if t not in witnesses and (1+(3*t+2)*pow(2, EXPONENT, q*q)) % (q*q):
                even_parity(t, q)
                witnesses[t] = q
    return witnesses


def controls(step):
    size = 2304
    exact = inverse_ratio(size)
    primes = []
    for t in range(128):
        n = 1+((3*t+2) << 93)
        prime = fmpz(n).is_prime()
        assert bool(prime) == (pow(3, (n-1)//2, n) == n-1)
        if prime:
            primes.append(t)
    assert len(primes) == 8 and 21 in primes
    for depth in range(1, 7):
        r = 3**depth
        approximation = cubic_series(depth, size+r)
        assert (approximation+exact).truncate(3*r).is_zero()
        assert approximation[3*r] != exact[3*r]
        checked = 0
        mismatch = 0
        for m in (3, 5, 7, 9):
            state, exp, _ = jump(step, depth, m)
            for k in range(2, (size+15)//(1 << m)+1):
                index = (k << m)-16
                bit = read(step, depth, state, exp, k)
                assert bit == approximation[index]
                mismatch += bit != exact[index]
                checked += 1
        print("Depth, scaled comparisons, mismatches with infinite series",
              depth, checked, mismatch)
        state, exp, _ = jump(step, depth, 93)
        raw = unpack([read(step, depth, state, exp, 3*j+2) for j in range(128)])
        assert raw[21] == 0
        print("Primes recovered at m=93 out of 8", int(raw[primes].sum()))


def actual(step, depth, witnesses, table):
    start = process_time()
    state, exp, rank = jump(step, depth, EXPONENT)
    elapsed = process_time()-start

    @lru_cache(None)
    def sample(j):
        return read(step, depth, state, exp, 3*j+2)

    result = []
    for p in range(0, BLOCKS-AFTER, 2):
        i = SCAN[p % PERIOD].bit_length()-1
        result.append(sample((p+1)*BLOCK-1-OFFSETS[i]))
    print("Depth, period rank, first, positive scan bits, jump and scan CPU s",
          depth, rank, result[0], sum(result), round(elapsed, 4), round(process_time()-start, 4))
    raw = unpack([sample(j) for j in range(128)])
    errors = [(t, q) for t, q in sorted(witnesses.items()) if raw[t]]
    proposal = locate(sample, table)
    print("Positive labels, false hits, first witness, proposal",
          int(raw.sum()), len(errors), errors[:1], proposal)
    assert proposal is None
    assert len(errors) == (0, 0, 46, 50, 62, 54)[depth-1]


def run_scans(step):
    witnesses = zeros(128)
    assert len(witnesses) == 110
    planes = impulse(BLOCK, WINDOW+AFTER, OFFSETS)
    delay = delays(planes)

    def table(phase):
        return profiles(planes, delay, phase)

    for depth in range(1, 7):
        actual(step, depth, witnesses, table)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Use assertions")
    ctx.threads = 1
    cutoff()
    with TemporaryDirectory() as folder:
        step = build(folder)
        check_transition(step)
        controls(step)
        run_scans(step)
