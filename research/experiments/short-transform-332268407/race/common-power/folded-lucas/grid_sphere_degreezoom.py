"""Test trace magnification, the split at three, and a full even degree."""
from collections import Counter
from time import process_time

from flint import arb, ctx, fmpz

from grid_record_level7_predict import WIDTH, LAST, pixels
from grid_run_theta import odd_pairs
from grid_sphere_tracegroup import traces, square_parts


def valuation(n, p):
    assert n
    v = 0
    while n % p == 0:
        v += 1
        n //= p
    return v


def triple_data(t, q):
    """Order of the eigenvalue ratio modulo three and the first lift depth."""
    if t % 3 == 0:
        return 2, valuation(t, 3)
    return 4, valuation(t*t-2*q, 3)


def small_doublings():
    count = marked = 0
    for d in (3, 5, 7, 9, 11, 13):
        q = 1 << d
        base = {t for t, n in traces(d+2) if odd_pairs(n)}
        for step in range(1, 4):
            degree = d << step
            if degree > 28:
                break
            base = {t*t-2*q for t in base}
            q *= q
            actual = set()
            for u, n in traces(degree+2):
                count += 1
                if odd_pairs(n):
                    actual.add(u)
            assert actual == base
            marked += len(actual)
    print("Small even degrees, independent divisor counts, marked labels", count, marked)


def paired_precisions():
    """Check both trace and complement valuations against the integer recurrence."""
    count = 0
    kinds = Counter()
    for d in (7, 11, 19):
        q = 1 << d
        for t in range(-79, 81, 4):
            f, delta = triple_data(t, q)
            for s in (delta+1, delta+3):
                for r in (2, 6):
                    y = t + (3**s << r)
                    assert triple_data(y, q) == (f, delta)
                    old_t, new_t, old_y, new_y = 2, t, 2, y
                    for k in range(1, 37):
                        h = valuation(k, 2)
                        v = valuation(k, 3)
                        gain = delta + v
                        n = (4 << (d*k))-new_t*new_t
                        other = (4 << (d*k))-new_y*new_y
                        assert valuation(new_t-new_y, 2) == r+h
                        assert valuation(n-other, 2) == r+h+1
                        assert valuation(new_t, 3) == gain*(k % f == f//2)
                        assert valuation(n, 3) == 2*gain*(k % f == 0)
                        assert valuation(new_t-new_y, 3) == s+v+gain*(k % f == 0)
                        assert valuation(n-other, 3) == s+v+gain*(2*k % f == 0)
                        kinds[f, k % f] += 1
                        count += 1
                        old_t, new_t = new_t, t*new_t-q*old_t
                        old_y, new_y = new_y, y*new_y-q*old_y
    assert len(kinds) == 6
    print("Paired precision checks", count, sorted(kinds.items()))


def source_grid(d):
    """Get the source bits using the viewer and a small square-factor sieve."""
    labels = list(traces(d+2))
    parts = square_parts(d+2)
    probes = [n for _, n in labels]
    probes.extend(n//parts[abs(t)]**2 for t, n in labels if abs(t) in parts)
    flags = pixels(probes)
    assert all(fmpz(n).is_prime() == bit for n, bit in flags.items())
    marks = []
    for t, n in labels:
        factor = parts.get(abs(t), 1)
        p = n//(factor*factor)
        marked = bool(flags[p]) and valuation(factor, p) % 2 == 0
        assert marked == odd_pairs(n)
        if marked:
            marks.append((t, n, p))
    assert len(set(p for t, n, p in marks)) == len(marks)
    print("Grid labels, primes, marks, residues mod 3", len(labels),
          sum(flags[n] for _, n in labels), len(marks), Counter(t % 3 for t, _, _ in marks))
    return marks


def large_doubling():
    d, steps = 25, 24
    q = 1 << d
    degree = d << steps
    log_scale = (degree+2)*arb(2).log()
    modulus = (2**40)*(3**20)
    marks = source_grid(d)
    binary = Counter()
    ternary = Counter()
    digits = Counter()
    for t, n, p in marks:
        b = steps + valuation(q+1-t, 2)
        f, delta = triple_data(t, q)
        binary[b] += 1
        ternary[2*delta] += 1
        # Independent modular doubling and interval bound for the real size.
        u, norm = t, q
        x = arb(t)/arb(4*q).sqrt()
        for step in range(1, steps+1):
            u = (u*u-2*norm) % modulus
            norm = norm*norm % modulus
            x = 2*x*x-1
            if step == 1:
                assert u % 3 == (2 if f == 2 else 0)
            elif step == 2:
                assert u % 3 == (2 if f == 2 else 1)
            else:
                assert u % 3 == 2
        assert valuation((u-1) % (2**40), 2) == b
        assert valuation((4*norm-u*u) % (3**20), 3) == 2*delta
        scale = (log_scale+(1-x*x).log())/arb(10).log()
        size = int(scale.floor().unique_fmpz())+1
        assert size > 100_000_000 and size > len(str(p))
        digits[size] += 1
        if b >= 36:
            print("Deep cell, source, prime core, pixel", t, n, p, (LAST-n) % WIDTH, (LAST-n)//WIDTH)
    print("Target E, digit range", degree+2, min(digits), max(digits))
    print("Binary depths", sorted(binary.items()))
    print("Ternary valuations", sorted(ternary.items()))
    assert len(marks) == 1307 and max(binary) == 36 and binary[36] == 1


def original_strips():
    d, r = 332192839, 166096393
    assert 2**28 < d < 2**29
    print("Odd degree multiplier for the first j mod 4 split exceeds 2^", r-30)
    d = 332192857
    assert valuation(pow(2, d+1, 9)-1, 3) == 1
    print("Original ternary strip, normalized depth", 104795162-1)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.prec = 160
    ctx.threads = 1
    start = process_time()
    small_doublings()
    paired_precisions()
    large_doubling()
    original_strips()
    print("CPU seconds excluding Node", round(process_time()-start, 3))
