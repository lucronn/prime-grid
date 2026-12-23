"""Compile mixed norm rows into shared inverse and endpoint queries."""

from bisect import bisect_right
from collections import Counter, defaultdict
from dataclasses import dataclass
from itertools import product

from flint import fmpz

from prime_norm_curved import conic, exact
from prime_norm_fan import direct
from prime_norm_fan_mixed import affine, clipped_rows
from prime_norm_sections import root
from prime_norm_wheel import designs, permitted, progression
from prime_norm_wheel_sampler import norm


def evaluate(poly, t):
    a, b, c = poly
    return (a*t + b)*t + c


def inverse(poly, s, q):
    a, b, c = poly
    return root(a, b, c-s, q)


def invariant(poly, q):
    a, b, c = poly
    delta = b*b - 4*a*c
    return (a % (q//2), (delta + 2*a) % (2*q)), a * pow(delta, -1, q//2) % (q//2)


def normalize(poly, q):
    """f(t) = g(sign * (t - zero)) as functions on the dyadic residues."""
    a, b, _ = poly
    zero = inverse(poly, 0, q)
    slope = b + 2*a*zero
    sign = 1 if slope % 4 == 1 else -1
    leading = a % (q//2)
    return (leading, (sign*slope + a - leading) % q, 0), sign, zero


def arcs(poly, lo, length, q, precision):
    """Map a residual clip to intervals in common orders (reference, period, stride)."""
    if precision is None:
        ref, sign, zero = normalize(poly, q)
        left = lo - zero if sign == 1 else zero - (lo + length - 1)
        yield (ref, 1, 1), 0, left % q, length
        return

    ref = (invariant(poly, q)[1] % (1 << precision), 1, 0)
    period = q >> (precision + 1)
    cycle = q // period

    def transport(t):
        return inverse(ref, evaluate(poly, t), q)

    stride = exact((transport(period) - transport(0)) % q, period)
    assert stride % 2
    reverse = stride > cycle//2
    if reverse:
        stride = cycle - stride
    scale = pow(stride, -1, cycle)
    for i in range(min(period, length)):
        size = (length - 1 - i) // period + 1
        first = lo + i + ((size - 1)*period if reverse else 0)
        position, group = divmod(transport(first), period)
        yield (ref, period, stride), group, (position*scale) % cycle, size


@dataclass
class Schedule:
    q: int
    baseline: int
    references: dict

    def query(self, target):
        result = self.baseline
        for ref, orders in self.references.items():
            x = inverse(ref, target, self.q)
            for period, scale, cycles in orders:
                pos, group = divmod(x, period)
                if group in cycles:
                    indices, sums = cycles[group]
                    where = pos*scale % (self.q//period)
                    result += sums[bisect_right(indices, where)]
        return result

    def unpack(self):
        answer = [self.baseline] * self.q
        for ref, orders in self.references.items():
            for period, scale, cycles in orders:
                cycle = self.q // period
                stride = pow(scale, -1, cycle)
                for group, (indices, sums) in cycles.items():
                    for first, stop, value in zip([0] + indices, indices + [cycle], sums):
                        if value:
                            for pos in range(first, stop):
                                x = group + period * (pos*stride % cycle)
                                answer[evaluate(ref, x) % self.q] += value
        return answer


def compile_rows(clips, q, precision, stats):
    changes = defaultdict(Counter)
    initial = Counter()
    baseline = 0
    for poly, lo, hi in clips:
        turns, length = divmod(hi - lo + 1, q)
        baseline += turns
        if not length:
            continue
        weight = 1
        if 2*length > q:
            baseline += 1
            lo += length
            length = q - length
            weight = -1
        for order, group, start, size in arcs(poly, lo, length, q, precision):
            key = order, group
            cycle = q // order[1]
            end = (start + size) % cycle
            if start + size >= cycle:
                initial[key] += weight
            changes[key][start] += weight
            changes[key][end] -= weight
            stats["pieces"] += 1
            stats["wraps"] += start + size > cycle
            stats["cuts at zero"] += start == 0 or end == 0
            stats["full cycles"] += size == cycle

    prepared = defaultdict(dict)
    for (order, group), events in changes.items():
        indices, sums = [], [initial[order, group]]
        for pos, delta in sorted(events.items()):
            if delta:
                indices.append(pos)
                sums.append(sums[-1] + delta)
        assert sums[0] == sums[-1]
        prepared[order][group] = indices, sums
        stats["changes"] += len(indices)
        stats["equal direction"] += sum(abs(d) > 1 for d in events.values())
        stats["opposite changes"] += sum(d == 0 for d in events.values())
        stats["parity changes"] += sum(d % 2 for d in events.values())
        stats["constant parity"] += all(d % 2 == 0 for d in events.values())
    references = defaultdict(list)
    for (ref, period, stride), cycles in prepared.items():
        references[ref].append((period, pow(stride, -1, q//period), cycles))
    stats["references"] += len(references)
    stats["orders"] += len(prepared)
    stats["clips"] += len(clips)
    return Schedule(q, baseline, references)


def mixed_clips(F, start, length, stats):
    """Use the original conic and affine construction, with no point expansion."""
    for x, y in conic(2*F, start):
        if x >= F or y >= F:
            continue
        origin, (_, basis) = affine(x, y, F, start, stats)
        upper = start + length*F**2
        for (X, Y), (dx, dy), lo, hi in clipped_rows(origin, *basis, F, start, upper, stats):
            poly = (exact(norm(dx, dy), F*F), exact(8*X*dx + 6*Y*dy, F*F),
                    exact(norm(X, Y) - start, F*F))
            assert poly[0] % 4 == 0 and poly[1] % 2
            yield poly, lo, hi


def examples():
    for wheel, first, slope, guards, _ in designs():
        if wheel > 110:
            continue
        m = 96*wheel
        dyadic = m & -m
        w = dyadic.bit_length() - 1
        allowed = permitted(first, slope, wheel, guards, 2*wheel, Counter())
        for h in ((w+1)//2, (w+1)//2 + 1):
            F = (m // dyadic) << h
            step = exact(F*F, m)
            base = allowed.index(True) % step
            for slot in range(len(guards)):
                yield F, first + slot*slope + m*base, len(range(base, 2*wheel, step))
    for F, start, length in product((24, 48, 96, 120), (31, 127), (31, 91, 191, 401)):
        yield F, start, length
        if length == 91:
            yield F, start + 192*F*F, length


def replay():
    totals, work = Counter(), Counter()
    scans = {name: Counter() for name in ("sign", "two", "mid", "affine")}
    for F, start, n in examples():
        e = max(3, (n-1).bit_length())
        q = 1 << e
        clips = list(mixed_clips(F, start, n, work))
        counts = progression(start, F*F, n)
        labels = [start + j*F*F for j in range(n)]
        assert counts == [len(list(direct(z))) for z in labels]
        prime = [bool(fmpz(z).is_prime()) for z in labels]
        assert all(num == 1 for num, yes in zip(counts, prime) if yes)
        totals["batches"] += 1
        totals["labels"] += n
        totals["points"] += sum(counts)
        totals["squares"] += sum(x*x for x in counts)
        totals["occupied"] += sum(x > 0 for x in counts)
        totals["odd"] += sum(x % 2 for x in counts)
        totals["primes"] += sum(prime)
        expected = counts + [0]*(q-n)
        naive = [0]*q
        for poly, lo, hi in clips:
            ref, sign, zero = normalize(poly, q)
            for t in range(lo, hi+1):
                j = evaluate(poly, t) % q
                assert j == evaluate(ref, sign*(t - zero)) % q
                naive[j] += 1
            if sign < 0:
                wrong = evaluate(ref, zero - hi - 1) % q
                totals["wrong reflection"] += wrong != evaluate(poly, hi) % q
            totals["lost first"] += evaluate(poly, lo) < n
            totals["lost last"] += evaluate(poly, hi) < n
        assert naive == expected
        for name, bits in (("sign", None), ("two", 2), ("mid", max(2, e//2)), ("affine", e-1)):
            stats = scans[name]
            plan = compile_rows(clips, q, bits, stats)
            assert plan.unpack() == expected
            for target in {0, n//2, n-1, q-1}:
                assert plan.query(target) == expected[target]
                stats["queries"] += 1
    print("cohorts", dict(totals), "visited rows", work["rows"])
    for name, stats in scans.items():
        print(name, dict(stats))
    assert all(totals[key] for key in ("lost first", "lost last", "wrong reflection"))
    for key in ("wraps", "cuts at zero", "equal direction", "opposite changes", "constant parity"):
        assert any(stats[key] for stats in scans.values())


if __name__ == "__main__":
    replay()

