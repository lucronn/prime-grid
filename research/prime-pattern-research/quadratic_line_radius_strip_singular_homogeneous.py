"""Homogeneous Euler probes, common squares, planted singletons and short shifts."""

from collections import Counter
from fractions import Fraction
from math import gcd, isqrt, prod

from flint import fmpz

from quadratic_line_radius_strip_singular_hecke import divisor_mark
from quadratic_line_radius_strip_singular_quarter_probes import ramp
from quadratic_line_radius_strip_ternary_line import log_interval


MULTIPLIERS = (1, 25, 49, 73, 121, 169, 217, 289, 625, 1225, 2401, 15625)
VISIBLE = 200_000
CUTOFF = 498_000
AUX = 499_000
U = 332_192_831


def budgets():
    lo, hi = log_interval(3)
    log24 = 3*hi+log_interval(2)[1]
    pool = 2/((AUX+1)*hi)-Fraction("1.25506")/(AUX*lo)-1/(4*(AUX*lo-log24))
    assert pool > Fraction(1, 2**20)
    assert 67+24+CUTOFF+81 < AUX-20
    assert 67+CUTOFF+1 < AUX
    fixed = VISIBLE+64*65_536+2*(AUX+1)
    assert fixed < 166_097_000
    main = 171_000_000-fixed-28
    error = (U+1)//2-AUX+30
    assert main-error == 10_220 and main-1 > 67+U.bit_length()
    print("CRT bits, cofactor main and error exponents", fixed, main, error)

    gap = 332_192_807-110_730_945-48_284_613-1-171_000_000
    split = 55_000_000
    small = 67+70+VISIBLE+split-110_730_937
    large = 67+70+2+67+2+gap-split
    rounding = 67+70+VISIBLE-171_000_000
    assert max(small, large, rounding)+2 < -50_000_000
    print("Short-row union exponents", small, large, rounding)


def square_data(d):
    factors = [(int(p), e) for p, e in fmpz(d).factor()]
    kernel = prod(p for p, e in factors if e % 2)
    unary = [p for p, e in factors if (e+1)//2 % 2 and p % 24 == 7]
    return kernel, unary


def wheel():
    checks = 0
    for k in range(1, 4097, 24):
        for p, _ in fmpz(k).factor():
            p = int(p)
            if p % 24 != 7:
                continue
            a = k//p
            ell = next(int(l) for l, _ in fmpz(a-2).factor() if l % 8 in (3, 5))
            assert 5 <= ell <= 4096 and k % ell and a % ell == 2
            assert pow(a, (ell-1)//2, ell) == ell-1
            checks += 1
    print("Wheel witnesses", checks)


def reduced_row(start, step, k, half, stats):
    d = gcd(k, step)
    c, unary = square_data(d)
    e = gcd(c, step//d)
    last = start+2*step
    # A single longest scan also checks the zero and negative integer shifts.
    top = k*last+(step//2 if half else step)
    period = c//e
    reduced = {}
    if last % e == 0:
        r0 = top//(d*e)*pow(step//(d*e), -1, period) % period
        assert (top-r0*step) % (d*c) == 0
        head = (top-r0*step)//(d*c)
        for j, val in enumerate(range(head, 0, -(step//(d*e)))):
            r = r0+period*j
            assert val*d*c == top-r*step and val % 24 == 7
            if divisor_mark(val):
                reduced[r] = val
        stats["phases"] += 1
    else:
        stats["no phase"] += 1
    actual, corrected = [], []
    for r, label in enumerate(range(top, 0, -step)):
        assert label % 24 == 7 and label % d == 0
        correction = any(p*isqrt(label//p)**2 == label for p in unary)
        if correction:
            stats["corrections"] += 1
        if divisor_mark(label):
            actual.append(r)
        if (r in reduced) ^ correction:
            corrected.append(r)
    stats["raw terms"] += (top-1)//step+1
    for skip in ([0] if half else [0, 1, 2]):
        assert [r-skip for r in actual if r >= skip] == [r-skip for r in corrected if r >= skip]
        stats["rows"] += 1
    if list(reduced) != actual:
        stats["wrong without corrections"] += 1


def ordinary(steps):
    stats = Counter()
    for step in steps:
        starts = list(range(7, step, 24))
        for k in MULTIPLIERS:
            selected = starts if k <= 289 else starts[:3]+starts[-1:]
            for start in selected:
                reduced_row(start, step, k, False, stats)
            for start in starts[:3]+[2*step-17]:
                reduced_row(start, 2*step, k, True, stats)
    assert stats["wrong without corrections"] and stats["corrections"]
    print("Strides", steps, dict(stats))


def plant(h, q, i):
    D = 8*4**h
    m = 15*D
    unit = m*q*q
    x = 256*unit
    base = x+D*(2*pow(D, -1, 15) % 15)-1
    step = ramp(2*x+m, m, q, q)
    if i is None:
        return ramp(base, m, q, 2*q), step
    first = ramp(base, m, q, -i*step)
    for start in range(first, 2*x, unit):
        p = (start+i*step)//(q*q)
        if p != q and p > 289 and fmpz(p).is_prime():
            return start, step
    raise AssertionError("bounded cofactor search failed")


def test_probe(h, j, k, t, q, i, start, step, stats):
    D, delta = 8*4**h, 4**(h-j)
    g = k*delta
    lam = (g-delta)//D
    offset = (g-1-lam)//3
    assert g-delta+D*(3*offset+1-g) == 0
    last = start+4*step
    index = g*((last+1-D)//(3*D))+offset+t*(step//(3*D))
    stride = delta*(step//(3*D))
    length = max(0, index//stride+1)
    observed = []
    for r in range(length):
        label = D//delta*(3*(index-r*stride)+1)-1
        assert label == k*last+(t-delta*r)*(step//delta)
        assert label > 0 and label % 24 == 7 and label % q == 0
        if label % (q*q):
            assert isqrt(label//q)**2 != label//q
            bit = 0
            if r in (0, length-1):
                assert divisor_mark(label) == bit
                stats["direct checks"] += 1
        else:
            bit = divisor_mark(label)
            stats["direct checks"] += 1
            assert i is not None and t == delta*(r-k*(4-i))
        if bit:
            observed.append(r)
    expected = []
    if i is not None and isqrt(k)**2 == k and t % delta == 0:
        target = k*(4-i)+t//delta
        if target >= 0:
            expected.append(target)
    assert observed == expected
    for cut in (length//2, length):
        assert [r for r in observed if r < cut] == [r for r in expected if r < cut]
    stats["probes"] += 1
    stats["terms"] += length
    stats["transfers"] += len(observed)
    stats["empty rows"] += length == 0


def planted(heights):
    stats = Counter()
    q = next(j for j in range(7001, 7100) if j % 24 != 7 and fmpz(j).is_prime())
    for h in heights:
        fixed = set()
        for i in (None, 0, 1, 2, 3, 4):
            start, step = plant(h, q, i)
            fixed.add(step)
            assert [j for j in range(5) if divisor_mark(start+j*step)] == ([] if i is None else [i])
            for j, ks in ((0, (1, 25, 73)), (1, (1, 97, 289)), (h, (1,))):
                delta = 4**(h-j)
                for k in ks:
                    shifts = [-delta, 0, delta, -5*k*delta]
                    if delta > 1:
                        shifts += [delta//2, delta//4]
                    for t in shifts:
                        test_probe(h, j, k, t, q, i, start, step, stats)
        assert len(fixed) == 1
    print("Heights", heights, "q", q, dict(stats))


def small_prime_control():
    for q in (11, 13, 17):
        for i in range(5):
            start, step = plant(3, q, i)
            for k in (25, 73, 97, 289):
                top = k*(start+4*step)
                aligned = k*(4-i)
                for r in range(aligned % q, top//step+1, q):
                    if r != aligned and divisor_mark(top-r*step):
                        print("Accidental mark q, i, k, predicted index, extra index", q, i, k, aligned, r)
                        return
    raise AssertionError("missing small-prime failure")


def residue_controls():
    cases = hits = 0
    for a in range(3, 11):
        proof = 2**(a-2)
        for j in range((a-3)//2+1):
            section = 8*4**j
            for k in MULTIPLIERS[:8] + (97,):
                if (k-1) % (3*section):
                    continue
                for d in range(1, k+1):
                    if k % d:
                        continue
                    c, _ = square_data(d)
                    for t in (0, 1, 2, 3, -1, -2):
                        slope = 15*section*t
                        divisor = gcd(slope, proof)
                        count = sum((slope*s-k+d*c) % proof == 0 for s in range(proof))
                        assert count == (divisor if (k-d*c) % divisor == 0 else 0)
                        cases += 1
                        hits += count
    print("Stride congruences, solutions", cases, hits)
    # Full stride is visible in this contrasting experiment.
    D, k, proof = 512, 73, 128
    for s in range(1, 16, 2):
        step = 15*D*k*s
        start = D*(2*pow(D, -1, 15) % 15)-1
        for t in range(64):
            if (t*(step//64)-k+k*k) % proof:
                continue
            top = k*(start+4*step)+t*(step//64)
            for r, label in enumerate(range(top, 0, -step)):
                if label % (k*k) == 0:
                    value = label//(k*k)
                    assert value % proof == proof-1
                    if fmpz(value).is_prime():
                        print("Stride-aware example S, k, t, r, prime", step, k, t, r, value)
                        return
    raise AssertionError("missing stride-aware prime")


if __name__ == "__main__":
    budgets()
    wheel()
    residue_controls()
    small_prime_control()
    planted((3, 4))
    planted((5, 6))
    ordinary((120, 168, 600, 840))
    ordinary((1176, 3000))
