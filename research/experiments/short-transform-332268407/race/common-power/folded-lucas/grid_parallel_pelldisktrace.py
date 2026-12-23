"""Check the trace equation for all nonsquare Proth multipliers in a single sweep."""

from collections import Counter
from contextlib import redirect_stdout
from io import StringIO
from math import gcd, isqrt
from time import process_time

from flint import ctx, fmpz

from grid_octic_circle import Work, circle, progression
from grid_parallel_pelldiskgram import dot, from_point, reduced_columns, to_point
from grid_parallel_pellsquareband import COUNT, EXPONENT, REMAINING, remaining_mask


def gram_rows(r):
    """Enumerate the strict classes via their even slopes, one per sign pair."""
    for w in range(2, r // 4, 2):
        p, q = reduced_columns(r, w)
        yield dot(p, p), dot(p, q), dot(q, q)


def projected(c, k, d, limit, work):
    """All nonzero e and signed f in the box for which the trace gives integral g."""
    common = gcd(c, d)
    # The common divisor is odd, and every odd prime dividing c is coprime to k.
    first = pow(2 * k, -1, common)
    lower = -((limit + first) // common)
    upper = (limit - first) // common
    modulus = c // common
    inverse = pow(d // common, -1, modulus)
    step = 2 * k * inverse % modulus
    offset = ((2 * k * first - 1) // common) * inverse % modulus
    for e, j in progression(modulus, step, offset, -limit, limit, lower, upper, work):
        work.points += 1
        if e:
            f = first + common * j
            g, rem = divmod(2 * k * f - d * e - 1, c)
            assert not rem and abs(f) <= limit
            yield e, f, g


def box_check():
    """Brute-force the congruence separately, including non-coprime diagonals."""
    rows = shared = 0
    work = Work()
    for s in range(5, 11):
        for c, k, d in gram_rows(1 << s):
            expected = {
                (e, f, (2 * k * f - d * e - 1) // c)
                for e in range(-10, 11)
                for f in range(-10, 11)
                if e and (d * e - 2 * k * f + 1) % c == 0
            }
            found = list(projected(c, k, d, 10, work))
            assert len(found) == len(expected) and set(found) == expected
            rows += 1
            shared += gcd(c, d) > 1
    print("Trace boxes, rows with nontrivial diagonal gcd", rows, shared)


def trace_sweep(r, allowed):
    cap = max(allowed)
    top = 1 + cap * r * r
    assert 8 * (isqrt(top) + 2) < r * r
    limit = isqrt((4 * cap) // 3)
    work = Work()
    results = set()
    for c, k, d in gram_rows(r):
        work.rows += 1
        if c * (isqrt(top) + 2) <= r * r // 2:
            continue
        for e, f, g in projected(c, k, d, limit, work):
            a = f * f - e * g
            if a in allowed:
                assert abs(g) <= a
                form = (c, k, d, e, f, g)
                assert form not in results
                results.add(form)
    assert work.rows == r // 8 - 1
    return results, work


def control(s, count):
    r = 1 << s
    allowed = {a for a in range(4, 6 * count, 6) if isqrt(a) ** 2 != a}
    start = process_time()
    forms, work = trace_sweep(r, allowed)
    elapsed = process_time() - start
    start = process_time()
    points = set()
    cap = isqrt(1 + max(allowed) * r * r)
    bits = min(s, (2 * s + max(allowed).bit_length() + 2) // 3)
    for x, y in circle(1, cap, bits, Work()):
        a, rem = divmod(x * x + y * y - 1, r * r)
        if not rem and a in allowed:
            points.add((x if x % 4 == 1 else -x, y))
    sweep_time = process_time() - start
    assert len(points) == len(forms)
    assert {from_point(r, x, y) for x, y in points} == forms
    assert {to_point(r, form) for form in forms} == points
    raw = Counter()
    primitive = Counter()
    for x, y in points:
        a = (x * x + y * y - 1) // (r * r)
        raw[a] += 1
        primitive[a] += gcd(x, y) == 1
    start = process_time()
    primes = {a for a in allowed if fmpz(1 + a * r * r).is_prime()}
    direct_time = process_time() - start
    assert primes == {a for a in allowed if primitive[a] % 2}
    assert primes == {a for a in allowed if pow(3, a * r * r // 2, 1 + a * r * r) == a * r * r}
    marked = {a for a in allowed if raw[a] % 2}
    assert primes <= marked
    result = (len(allowed), work.rows, work.points, len(forms), len(marked), len(primes))
    print(s, *result, *(round(v, 6) for v in (elapsed, sweep_time, direct_time)))
    return (
        {1 + a * r * r for a in allowed},
        {1 + a * r * r for a in marked},
        {1 + a * r * r for a in primes},
    )


def full_box():
    assert (EXPONENT, COUNT) == (332_192_807, 1 << 26)
    cap = 4 + 6 * (COUNT - 1)
    with redirect_stdout(StringIO()):
        mask = remaining_mask()
    squares = [(u * u - 4) // 6 for u in range(2, isqrt(cap) + 1) if u * u % 6 == 4]
    assert int.from_bytes(mask, "little").bit_count() == REMAINING
    assert not any(mask[t // 8] & (1 << (t % 8)) for t in squares)
    s = EXPONENT // 2
    limit = isqrt(4 * cap // 3)
    assert 6 * limit**2 * (2 * isqrt(cap) + 3) < 1 << 64 and s > 64
    print("Square multipliers excluded, remaining", len(squares), REMAINING)
    print("Maximum |e|, |f| and |g| bounds, strict row count exponent", limit, cap, s - 3)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions to check the trace sweep")
    ctx.threads = 1
    box_check()
    print("s, labels, rows, box hits, points, raw marks, primes, CPU s for trace, circle and FLINT")
    labels, marked, primes = set(), set(), set()
    for exponent, size in ((10, 128), (12, 512), (15, 2048), (17, 8192), (20, 128)):
        inputs, marks, verified = control(exponent, size)
        assert labels & marks == marked & inputs and labels & verified == primes & inputs
        labels.update(inputs)
        marked.update(marks)
        primes.update(verified)
    counts = len(labels), len(primes), len(marked - primes)
    print("Distinct labels, primes, composite marks", *counts)
    assert counts == (10_611, 1039, 110)
    full_box()
