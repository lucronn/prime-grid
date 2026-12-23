"""Square corrections and orbit scaling for a complete panel logarithm."""

from collections import Counter
from itertools import product
from math import gcd, isqrt
from statistics import median
from time import process_time_ns

from prime_norm_window_wheel_concurrent import factor


MODULUS = 604800
SCALES = (2520, 630, 315)


def dense_product(left, right, ring):
    out = [0]*len(left)
    for i, x in enumerate(left):
        if x:
            for j in range(1, (len(out)-1)//i+1):
                out[i*j] += x*right[j]
    return [x % ring for x in out]


def unordered(a, ring):
    distinct, squares = [0]*len(a), [0]*len(a)
    for i in range(2, isqrt(len(a)-1)+1):
        if a[i]:
            squares[i*i] = 1
            for j in range(i+1, (len(a)-1)//i+1):
                distinct[i*j] += a[j]
    return [x % ring for x in distinct], squares


def selected(a, positions, dense_last=False):
    """Compare full and selective last convolutions with identical early passes."""
    ring = 315*MODULUS
    u, s = unordered(a, ring)
    j = [(2*x+y) % ring for x, y in zip(u, s)]
    z = dense_product(u, [(x+y) % ring for x, y in zip(u, s)], ring)
    aj = dense_product(a, j, ring)
    weights = [(560*x-504*y) % ring for x, y in zip(a, j)]
    weights[1] = (-630) % ring
    v = dense_product(z, weights, ring)
    right = [(b+180*c+252*x-210*y) % ring for b, c, x, y in zip(v, aj, a, j)]
    right[1] = (-315) % ring
    if dense_last:
        last = dense_product(z, right, ring)
        return {n: (315*(a[n]-u[n])+105*aj[n]+last[n]) % ring for n in positions}
    out = {}
    for n in positions:
        value = 315*(a[n]-u[n])+105*aj[n]
        for k in range(1, isqrt(n)+1):
            if n % k == 0:
                other = n//k
                value += z[k]*right[other]
                if k != other:
                    value += z[other]*right[k]
        out[n] = value % ring
    return out


def short_powers(a, positions):
    smallest = a.index(1)
    power = a
    result = {n: 2520*a[n] for n in positions}
    ring = 2520*MODULUS
    for k in range(2, 11):
        if smallest**k >= len(a):
            break
        power = dense_product(power, a, ring)
        term = (-1)**(k-1)*(2520//k)
        for n in positions:
            result[n] = (result[n]+term*power[n]) % ring
    return result


def nine(a):
    ring = 2520*MODULUS
    result = [2520*x for x in a]
    power = a
    for k in range(2, 11):
        power = dense_product(power, a, ring)
        term = (-1)**(k-1)*(2520//k)
        result = [(x+term*y) % ring for x, y in zip(result, power)]
    return result


def evaluate(a, scale, control=False):
    ring = MODULUS*scale

    def mul(x, y):
        return dense_product(x, y, ring)

    def add(*terms):
        weights, rows = zip(*terms)
        weights = tuple(c % ring for c in weights)
        return [sum(c*x for c, x in zip(weights, entries)) % ring for entries in zip(*rows)]

    unit = [0, 1]+[0]*(len(a)-2)
    if scale == 2520:
        j = mul(a, a)
        v = mul(j, j)
        q = mul(add((4, v), (-2383, j), (3666, a)),
                add((-7, v), (350, j), (11448, a)))
        q = add((1, q), (-10842037, v), (-41968362, j), (16820372248, a))
        y = mul(q, add((9, j), (-10, a), (5823, unit)))
        return add((1, y), (67729879077, v), (168203686282, j), (-97945027597584, a))
    u, s = unordered(a, ring)
    j = [(2*x+y) % ring for x, y in zip(u, s)]
    z = mul(u, u if control else [(x+y) % ring for x, y in zip(u, s)])
    if scale == 630:
        q = mul(add((7, z), (-17061324, j), (-629, a)),
                add((-16, z), (-38994729, j), (1438, a)))
        q = add((1, q), (-2661206834720871, z), (904508, j), (4205093067, a))
        y = mul(q, add((9, j), (-10, a), (5823, unit)))
        return add((1, y), (67729878915, z), (42050895417, j), (-24486256928511, a))
    assert scale == 315
    aj = mul(a, j)
    v = mul(z, add((560, a), (-630, unit), (-504, j)))
    y = mul(z, add((1, v), (180, aj), (252, a), (-315, unit), (-210, j)))
    return add((1, y), (315, a), (-315, u), (105, aj))


def algebra():
    # At K=5823 the 630 circuit uses two factors of the following integer.
    q6, q5, q3 = 18081, 20130, -6499371
    target = q6*q5+224*q3
    assert target == (q6-32*17061324)*(q5-32*629)
    assert 7*1438+16*629 == q5
    assert 16*17061324-7*38994729 == q6
    assert 629*38994729-17061324*1438 == q3
    for a in range(-32, 33, 2):
        u = a*a//2
        j = 2*u
        z = u*u
        q = (7*z-17061324*j-629*a)*(-16*z-38994729*j+1438*a)
        q += -2661206834720871*z+904508*j+4205093067*a
        v = q*(9*j-10*a+5823)+67729878915*z+42050895417*j-24486256928511*a
        w = 315*(a-u)+105*a*j+z*(180*a*j+252*a-315-210*j+(560*a-630-504*j)*z)
        expected = sum((-1)**(k-1)*(2520//k)*a**k for k in range(1, 11))
        assert 4*v == 8*w == expected
    for t in range(1, 57):
        if 56 % t or 180 % t:
            continue
        for m in range(4):
            if ((56//t)*m+630) % 4 == 0:
                assert t == 4 and m % 2
                assert not any((10*b-9*c-45) % 2 == 0 and (m*c-252) % 2 == 0
                               for b in range(2) for c in range(2))
    # Degree six. Compare x^8 and x^7 modulo four, then lower terms modulo two.
    cases = 0
    for t in range(1, 57):
        if 56 % t:
            continue
        leading = 56//t
        for d in range(4):
            if (leading*d+630) % 4:
                continue
            assert t % 4 == 0
            for e, f, g, j, k, m in product(range(2), repeat=6):
                if leading*e % 4 or (d*j+leading*f) % 2 or (d*k+leading*g) % 2:
                    continue
                cases += 1
                assert (e*m+f*k+g*j) % 2 == 0
    assert cases
    # Degree five. The x^9 equation forces lambda = -2md mod 8.
    for c in range(1, 23):
        if 504 % (c*c) or 560 % c:
            continue
        m = -504//(c*c)
        for d in range(8):
            lam = 560//c-2*m*d
            assert (m*d*d+lam*d+630) % 8 != 0
    print("integer scale checks", target, "degree-six cases", cases,
          "rings", [s*MODULUS for s in SCALES])


def clean(n):
    factors = factor(n)
    return max(factors.values()) < 3 and sum(e == 2 for e in factors.values()) <= 1


def compare(limit, wheel):
    a = [int(i >= 2 and gcd(i, wheel) == 1) for i in range(limit+1)]
    allowed = [n for n in range(2, limit+1) if a[n] and isqrt(n)**2 != n and clean(n)]
    counts = Counter()
    marks = [0]*(limit+1)

    def visit(n, degree):
        if degree:
            marks[n] += (-1)**(degree-1)*(2520//degree)
            counts["tuples"] += 1
        if degree < 10:
            for j in range(2, limit//n+1):
                if a[j]:
                    visit(n*j, degree+1)
    visit(1, 0)
    assert all(marks[n] % (2520*MODULUS) == 2520*int(factor(n) == {n: 1}) for n in allowed)
    good = set(allowed)
    panels = []
    if wheel == 30:
        for stride in (1, 2, 3, 5, 7, 11):
            for size in (3, 4, 5):
                for start in range(61-(size-1)*stride):
                    ids = [161+360*(start+i*stride) for i in range(size)]
                    if good.issuperset(ids):
                        panels.append(ids)
        assert len(panels) == 837
    reference = [sum((i+1)*marks[n] for i, n in enumerate(ids))//2520 % MODULUS for ids in panels]
    observations = {s: [] for s in (*SCALES, "nine")}
    selective = {"selected", "dense last", "short", "trial"}
    if panels:
        observations.update((name, []) for name in sorted(selective))
    labels = tuple(observations)
    for shift in range(len(labels)):
        for key in labels[shift:]+labels[:shift]:
            started = process_time_ns()
            if key == "nine":
                table, scale = nine(a), 2520
            elif key in selective:
                positions = {n for ids in panels for n in ids}
                if key == "trial":
                    scale = 1
                    table = {n: int(all(n % i for i in range(2, isqrt(n)+1))) for n in positions}
                elif key == "short":
                    table, scale = short_powers(a, positions), 2520
                else:
                    table, scale = selected(a, positions, key == "dense last"), 315
            else:
                scale = key
                table = evaluate(a, scale)
            values = [(sum((i+1)*table[n] for i, n in enumerate(ids)) % (scale*MODULUS))//scale
                      for ids in panels]
            observations[key].append((process_time_ns()-started)/1e6)
            assert values == reference
            tested = positions if key in selective else allowed
            assert all(table[n]*2520 == scale*(marks[n] % (2520*MODULUS)) for n in tested)
            if shift == 0 and key in SCALES:
                counts["good"] += len(allowed)
                counts["bad"] += sum(table[n]*2520 != scale*(marks[n] % (2520*MODULUS))
                                     for n in range(2, limit+1) if a[n] and n not in good)
    if panels:
        assert len(positions) == 61
        print("requested", len(positions), "last-stage trials", sum(isqrt(n) for n in positions))
    for scale in (315, 630):
        wrong = evaluate(a, scale, control=True)
        counts["omit square cross"] += sum(wrong[n]*2520 != scale*(marks[n] % (2520*MODULUS))
                                           for n in allowed)
    if wheel == 1:
        assert counts["omit square cross"] and counts["bad"]
    print(limit, len(allowed), len(panels), dict(counts))
    print("median ms", {s: round(median(v), 4) for s, v in observations.items()})
    print("all ms", {s: [round(t, 4) for t in v] for s, v in observations.items()})


if __name__ == "__main__":
    algebra()
    compare(1024, 1)
    compare(21761, 30)
