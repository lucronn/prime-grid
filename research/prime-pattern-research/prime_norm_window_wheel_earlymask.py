"""Full early strike identities, selection by mask, and panel stopping prices."""

from collections import Counter
from decimal import Decimal as D, getcontext
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb, isqrt, prod


def order(n, p, limit):
    e = 0
    while e < limit and n % p == 0:
        n //= p
        e += 1
    return e


def prime(n):
    return all(n % k for k in range(2, isqrt(n) + 1))


def panels(primes, power, length, box=None):
    period = prod(primes)**power
    size = box or (period, period)
    table = [tuple(order(1001 + v, p, power) for p in primes) for v in range(period)]
    flags = [prime(1001 + v) for v in range(period)]
    for v, t in product(range(size[0]), range(size[1])):
        line = [(v + i * (1 + 2 * t)) % period for i in range(length)]
        record = tuple(zip(*(table[u] for u in line)))
        truth = sum(1 << i for i, u in enumerate(line) if flags[u])
        yield record, truth


def survivors(record):
    return tuple(i for i, row in enumerate(zip(*record)) if not any(row))


def cycles(primes, power, length):
    period = prod(primes)**power
    states = Counter(panels(primes, power, length))
    joint = Counter()
    for (record, _), count in states.items():
        joint[record] += count
    locals_ = [Counter(r[0] for r, _ in panels((p,), power, length)) for p in primes]
    assert sum(joint.values()) == period**2
    assert len(joint) == prod(map(len, locals_))
    for record, count in joint.items():
        assert count == prod(local[r] for local, r in zip(locals_, record))
    theta = prod(Q(p - 1, p) for p in primes)
    mean = length * theta
    assert sum((len(survivors(r)) - mean)**2 * c for r, c in joint.items()) == (
        period**2 * mean * (1 - theta))
    common = prod(1 - Q(1, p * p) for p in primes)
    clean = [(r, c) for r, c in joint.items() if not any(all(row) for row in r)]
    assert sum(c for r, c in clean) == period**2 * common
    assert sum(c for r, c in clean if not survivors(r)) <= (
        period**2 * common * (1 - theta / common)**length)
    anchors = 0
    for i in range(length):
        expected = Counter({r: c for r, c in joint.items() if i in survivors(r)})
        for u in range(period):
            if any((1001 + u) % p == 0 for p in primes):
                continue
            # Fix the value at rank i and vary only the slope.
            got = Counter(tuple(tuple(order(1001 + u + (j - i) * (1 + 2 * t), p, power)
                                      for j in range(length)) for p in primes)
                          for t in range(period))
            assert len(got) == len(expected)
            assert all(k * period * theta == expected[r] for r, k in got.items())
            anchors += 1
    print("cycle", primes, power, length, "lines", period**2, "records", len(joint),
          "unit anchors", anchors)
    return states, theta, Q(sum(prime(1001 + u) for u in range(period)), period)


def signed_check():
    records = Counter(tuple(any(row) and row or () for row in r)
                      for r, _ in panels((5, 7, 11), 1, 4, (18, 15)))
    for k in range(1, 5):
        approx = Counter()
        norm_bound = 0
        for row, mass in records.items():
            hit = [j for j, value in enumerate(row) if value]
            norm_bound += mass * 2**k * comb(len(hit), k)
            for size in range(min(k, len(hit) + 1)):
                for selected in combinations(hit, size):
                    for choices in product((0, 1), repeat=size):
                        word = [()] * len(row)
                        for j, bit in zip(selected, choices):
                            if bit:
                                word[j] = row[j]
                        approx[tuple(word)] += mass * (-1)**(size - sum(choices))
        error = sum(abs(approx[r] - records[r]) for r in set(records) | set(approx))
        assert error <= norm_bound and (error == 0) == (k == 4)
        print("signed order, L1 error, bound", k, error, norm_bound)
    # Ranks 0 and 5 coincide modulo five, violating the small-panel hypothesis.
    bad = list(panels((5,), 1, 6))
    assert sum(0 in survivors(r) and 5 in survivors(r) for r, _ in bad) == 20 > 16


def adaptive(states, theta, rate, length):
    totals = Counter()
    for ((row, truth), n), ((other, test), m) in product(states.items(), repeat=2):
        masks = (row, other)
        live = [survivors(r) for r in masks]
        first = int((len(live[1]), other) > (len(live[0]), row))
        flags = truth | (test << length)
        # The second selection occurs only after failure at the first one.
        path = []
        for arm in (first, 1 - first):
            if live[arm]:
                path.append(arm * length + live[arm][0])
        mass = n * m
        totals["draws"] += mass
        totals["fail path queries"] += mass * len(path)
        totals["prime on path"] += mass * sum((flags >> i) & 1 for i in path)
        totals["leaked"] += mass * bool(flags)
        for i in path:
            totals["actual queries"] += mass
            if flags & (1 << i):
                totals["wins"] += mass
                break
    assert totals["actual queries"] < totals["fail path queries"]
    assert totals["prime on path"] == rate / theta * totals["fail path queries"]
    assert totals["wins"] < totals["prime on path"] <= 2 * rate / theta * totals["draws"]
    assert totals["leaked"] > 2 * rate / theta * totals["draws"]
    print("adaptive", dict(totals), "one-query upper", rate / theta)


def prices():
    getcontext().prec = 55
    y, z, n = 2**25, 2**68, 2**23
    rbits, vbits = 173058804, 173058884
    log2 = D(2).ln()
    a, b = 25 * log2, 68 * log2
    theta = a / b * (1 - 1 / (2 * a * a)) / (1 + 1 / (2 * b * b))
    assert theta > D(".366") and -theta.ln() < D("1.02")
    empty_common = (2 * D("1.25506") - 1) / (y * a)
    assert empty_common < D("2.60e-9")
    assert z / b - y > 2**62
    assert D(n) / (7 * D(y)**7) + D(2)**-1000 < D(2)**-154
    assert D(2) * D(1).exp() * D("1.02") / 8 < D(".5").sqrt()
    p = D("1.000001") * D(13404080092) / 10**17
    proof_ceiling = 8 * p * (1 + D(2)**-63) / theta + D(2)**-150
    assert proof_ceiling < D(".000003")
    print("theta lower, common upper, proof upper", *map(float, (theta, empty_common, proof_ceiling)))
    print("walk years at ns", float((z / b - y) / (10**9 * 31557600)))
    square = D(332192807) * D(".0066899224")
    primary = square + D(110910907) * D(".002") + 1
    replay = square + D(110910907) * D(".003") + 1
    for g in (256, 192):
        length = n // g
        k = 8 * length
        bits = 68 * 7 * k
        assert rbits - bits > 6600000
        assert 2 * D("1.02") * length / log2 < 130000
        assert 4 * length - 3 > 90000
        assert 2 * length <= 2**17
        mean = length * theta
        assert mean / log2 > 17000
        sigma = ((1 - theta) / mean).sqrt()
        spent = 75 * 86400 + 9400 * g + n * D(".0010003") + 8 * (primary + 1) + replay
        room = 31557600 - spent
        tape = (g * (rbits + vbits) + 7) // 8
        upper = empty_common + D(2)**-1000
        print("panels, bits, minimum ideal mean, half rel sd, minimum mass lost at 10%",
              g, bits, *map(float, (mean, sigma / 2, D(".1") - D(".3") * sigma)))
        print("room, tape, savings ms, break-even us, extra tape read us",
              room, tape, *map(float, (1000 * room * upper, 10**6 * room * upper / g,
                                       D(tape) / (g * 320000))))


if __name__ == "__main__":
    cycles((3, 5), 2, 2)
    cases = cycles((5, 7), 1, 4)
    signed_check()
    adaptive(*cases, 4)
    prices()
