"""Verify seven-cut disjoint output vectors from six-column standard input.

Run with Python 3.10+ and assertions enabled. Each input row is a positive
primitive vector. Include all its positive multiples within the level guard.
"""

import sys
from argparse import ArgumentParser
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, product
from math import ceil, gcd, prod
from random import Random

from gfn_family_four_sign_pell24_output_edges import (
    COFACTORS, HALF, H_MIN, M, PHASE, Q, UPPER, V, dot, fits, geometries,
    pivot_coefficients, rotate,
)
from gfn_family_four_sign_pell24_output_price import INPUTS, SLOTS, grouped_bound


EXAMPLE = (20, 115, 198, 40, 55, 44)
GEOMETRIES = tuple(case for case in geometries() if not case[0].startswith("Synthetic"))
R = 1 << 32
RADIUS = 2*UPPER**8
OFFSET = 2_140_758_220_993
Z = Fraction(RADIUS, H_MIN**8)
STEP = Fraction(2*M*(RADIUS+OFFSET), V)
MARGIN = Fraction(M, 100)
T_LIMIT = ceil(MARGIN-5*STEP)-1
H_LIMIT = ceil(3*V*(1+Fraction(T_LIMIT, 2*M))*Z+2)
INDICES = tuple(t//M for t in HALF)


def guard():
    assert T_LIMIT == 2615 and H_LIMIT == 88_092_009
    assert all(q == 1+2*M*t for q, t in zip(Q, INDICES, strict=True))
    # Center the weighted low 19 bits first, then restore the signed high bits.
    assert T_LIMIT*(2*M-1)+M < 2**31
    assert 2*T_LIMIT*((max(INDICES)+1)//2)+2*T_LIMIT+1 < 2**31
    largest = max(Q)+sum(INDICES)+(T_LIMIT-6)*max(INDICES)
    assert largest == 1_109_130_745
    length = largest+sum(HALF)-min(HALF)
    d_limit = V*(1+Fraction(T_LIMIT, 2*M))
    error = Fraction(3*length, 2**53)+3*d_limit*OFFSET*Z*Z/(1-OFFSET*Z)
    assert error < Fraction(1, 2**19)
    print("Max T, level radius, carry radius, error", T_LIMIT, largest, H_LIMIT, float(error))


def center(value, p):
    return (value+p//2) % p-p//2


def coordinates(scales, pivot):
    head = COFACTORS[pivot]
    return {i: scales[i]*((head-COFACTORS[i])//M) for i in SLOTS if i != pivot}


def groupings(scales, pivot, p):
    """Find every disjoint grouping using the original integer cofactors."""
    head = COFACTORS[pivot]
    assert 4*min(HALF) > 2**31 and Q[pivot]+2*min(HALF) > 2**31
    buckets = defaultdict(list)
    for i, coefficient in coordinates(scales, pivot).items():
        assert coefficient % p not in (0, head % p, -head % p)
        for k in (1, 2):
            common = center(coefficient*pow(k, -1, p), p)
            buckets[abs(common)].append((i, k if common > 0 else -k))
    groups = []
    for entries in buckets.values():
        for size in (2, 3):
            for group in combinations(entries, size):
                if len(dict(group)) == size and sum(abs(a) for i, a in group) <= 3:
                    groups.append(group)
    yield ()
    for first in groups:
        yield (first,)
    for first, second in combinations(groups, 2):
        if dict(first).keys().isdisjoint(dict(second)):
            yield first, second


def best_rows(scales):
    """Return the cut count and each field’s list of optimal (pivot, groups)."""
    rows = {}
    total = 0
    for p in INPUTS:
        choices = defaultdict(list)
        for h in SLOTS:
            for groups in groupings(scales, h, p):
                cuts = sum(len(group)-1 for group in groups)
                choices[cuts].append((h, groups))
        total += max(choices)
        rows[p] = choices[max(choices)]
    return total, rows


def projection(scales, pivot, a, b, f):
    """Report the largest signed word and low/high absolute sums after rotation."""
    tails = coordinates(scales, pivot)
    limits = [Q[pivot]+dot(scales, INDICES), *(HALF[i] for i in tails)]
    coords = [COFACTORS[pivot], *tails.values()]
    _, _, plan = pivot_coefficients(a, b, f, scales, pivot, tails, coords)
    low = high = word = 0
    for factor, (weights, upper) in zip((1, 2), plan, strict=True):
        word = max(word, *(abs(w) for w in weights), abs(upper))
        low += factor*dot(limits, map(abs, weights))
        high += factor*abs(upper)*limits[0]
    high += (low+M-1)//M+PHASE
    return plan, word, low, high


def predecessor(j):
    u, v = 1, 0
    d = -408 if j > 0 else 408
    for _ in range(abs(j)):
        u, v = 577*u+2*d*v, d*u+577*v
    return u, v


def taps(a, b, j, p):
    """Dot scale, current taps, delayed taps. Scalar adds its delay after reduction."""
    if not b:
        return R, -center(R*a, p), 0, 0, 0, 0
    split = abs(j) == 4
    u, v = predecessor(j//2 if split else j)
    v *= 1 if b > 0 else -1
    scale = pow(2*u, -1, p) if split else 1
    extra = -center(scale, p) if split else 0
    return scale, -center(a*scale, p), -center(b*scale, p), u, v, extra


def carry_radius(scales, a, b, f):
    size = Fraction(V*(2*M+sum(scales)), 2*M)
    exact = size*f*(abs(a)+2*abs(b))/(a*a-2*b*b)
    radius = ceil(exact+2)
    assert radius <= H_LIMIT
    return radius


def emission_bound(scales, p, h, groups, a, b, j, f):
    scale, x, y, u, v, extra = taps(a, b, j, p)
    # The split delayed real tap consists of two separately charged products.
    delay = abs(u)+2*abs(v)+abs(extra)
    level = Q[h]+dot(scales, INDICES)
    bound = grouped_bound(p, h, groups, scales, f*scale, level)
    bound += (abs(x)+2*abs(y)+delay)*carry_radius(scales, a, b, f)
    corrected = bound+(p << 31)
    assert corrected < 2**63 and 2*corrected < 3*(p << 32)
    return Fraction(corrected, p << 32)


def audit(scales, details):
    cuts, rows = best_rows(scales)
    assert cuts == 7
    active = {h for choices in rows.values() for h, groups in choices if groups}
    common = set(SLOTS)
    counts = Counter(vectors=1, schedules=prod(map(len, rows.values())))
    worst = Fraction()
    maxima = (0, 0, 0)
    for name, a, b, j in GEOMETRIES:
        good = set()
        for h in SLOTS:
            bounds = [projection(scales, h, a, b, f)[1:] for f in (1, 3)]
            assert all(fits(low, 64) and fits(high, 64) for _, low, high in bounds)
            assert all(word != 2**31 for word, _, _ in bounds)  # No INT32_MIN ambiguity here.
            if all(fits(word, 32) for word, _, _ in bounds):
                good.add(h)
                maxima = tuple(map(max, maxima, *bounds))
        common &= good
        counts[name, "pivots"] = len(good)
        counts[name, "all"] = int(len(good) == 6)
        if details:
            print("Projection pivots", scales, name, "".join("ABCDEF"[i] for i in sorted(good)))
        maximum = Fraction()
        for p, choices in rows.items():
            for h, groups in choices:
                for f in (1, 3):
                    bound = emission_bound(scales, p, h, groups, a, b, j, f)
                    maximum = max(maximum, bound)
                    counts["field checks"] += 1
                    if bound >= 1:
                        # No alternative seven-saving grouping on this field.
                        assert len(choices) == 1
                        if details:
                            print("Uncertified field", scales, name, p, h, f, float(bound))
        counts[name, "pass"] = int(maximum < 1)
        worst = max(worst, maximum)
    # Form the carry once, then emit via the pivots chosen for each field.
    assert active & common
    counts["common"] = len(common)
    counts["strict"] = int(worst < 1)
    if scales == EXAMPLE:
        assert len(common) == 6 and worst < 1
        print("Example pivots and groups", rows)
        print("Example projection word, low and high bounds", *maxima)
        print("Example maximum S, corrected ratio", ceil((MARGIN-sum(scales))/STEP)-1, float(worst))
    return counts, worst, maxima


def population(vectors, details):
    tallies = defaultdict(Counter)
    largest = defaultdict(Fraction)
    projection_max = (0, 0, 0)
    for base in vectors:
        for k in range(1, T_LIMIT//sum(base)+1):
            scales = tuple(k*x for x in base)
            counts, worst, maxima = audit(scales, details)
            projection_max = tuple(map(max, projection_max, maxima))
            for s in (5, 286):
                if sum(scales)+s*STEP >= MARGIN:
                    continue
                for label in (("primitive", "all") if k == 1 else ("all",)):
                    key = s, label
                    tallies[key].update(counts)
                    largest[key] = max(largest[key], worst)
    print("All admitted projection word, low and high bounds", *projection_max)
    for key, counts in tallies.items():
        print("S, set, vectors, schedules, shared projection pivots, field checks, strict passes, max / pR",
              *key, counts["vectors"], counts["schedules"], counts["common"],
              counts["field checks"], counts["strict"], float(largest[key]))
        for name, *_ in GEOMETRIES:
            print(name, "valid pivots, all six valid, strict passes",
                  counts[name, "pivots"], counts[name, "all"], counts[name, "pass"])
    return tallies


def example_packets():
    """Test both parities at every corner, then encode 32 known signed digits."""
    rng = Random(20261224)
    encoders = [(-M*pow(c*l, -1, q)) % q
                for q, c, l in zip(Q, COFACTORS, EXAMPLE, strict=True)]
    limit = ceil(Fraction(995*V, 1000)+286*(RADIUS+OFFSET))-1
    known = [-limit, limit, -1, 1, 0, -limit+1, limit-1, 2]
    known.extend(rng.randint(-limit, limit) for _ in range(24))
    inputs = [(y, beta, None) for y in product(*[(-x, x) for x in HALF]) for beta in (0, 1)]
    for d in known:
        y = tuple(center(d*w, q) for q, w in zip(Q, encoders, strict=True))
        inputs.append((y, d & 1, d))
    data = []
    for index, (y, beta, expected) in enumerate(inputs):
        low = dot(EXAMPLE, [v % (2*M) for v in y])
        high = dot(EXAMPLE, [v >> 19 for v in y])
        level = center(low+M*beta, 2*M)
        correction = ((level-low) >> 18)-2*high
        levels = tuple(2*t*level+correction for t in INDICES)
        assert all(M*l == q*level-dot(EXAMPLE, y) and abs(l) <= q+dot(EXAMPLE, INDICES)
                   for q, l in zip(Q, levels, strict=True))
        numerator = V*level-dot(COFACTORS, [x*v for x, v in zip(EXAMPLE, y, strict=True)])
        d, rem = divmod(numerator, M)
        assert not rem and (d & 1) == beta
        if expected is not None:
            assert d == expected and abs(level) < M
        draw = (0, 65535, 32767, 32768)[index % 4] if index < 136 else rng.randrange(65536)
        data.append((y, levels, d, 2*draw+1))
    assert len(data) == 160
    return [data[i:i+4] for i in range(0, len(data), 4)]


def carry_packet(packet, a, b, f, h, plan, radius):
    """Evaluate the split projection and check against exact rational division."""
    (local, real), (radical, side) = plan
    vectors = [(levels[h], *(y[i] for i in SLOTS if i != h)) for y, levels, _, _ in packet]
    low = rotate([dot(radical, vector) for vector in vectors])
    high = rotate([side*vector[0] for vector in vectors])
    shifted = rotate([d for _, _, d, _ in packet])
    den = a*a-2*b*b
    carries = []
    for i, (_, _, d, draw) in enumerate(packet):
        t = low[i]+dot(local, vectors[i])
        z = high[i]+real*vectors[i][0]
        num = t+M*z
        target = (f*(a*d-b*shifted[i])) << 52
        assert abs(num*den-target) < den << 33
        value = (z+(t >> 18)+(draw << 17)) >> 34
        assert value == (num+(draw << 35)) >> 52 and abs(value) <= radius
        carries.append(value)
    return carries


def grouped_digit(p, h, groups, factor, levels, y):
    """Use one weight per prepared group. Also drop its first coordinate as a control."""
    value = levels[h]*center(factor*COFACTORS[h], p)
    tails = coordinates(EXAMPLE, h)
    omitted = 0
    for group in groups:
        i, a = group[0]
        weight = center(factor*tails[i]*pow(a, -1, p), p)
        omitted += weight*a*y[i]
        prepared = 0
        for k, mult in group:
            assert (mult*weight-factor*tails.pop(k)) % p == 0
            prepared += mult*y[k]
        assert fits(prepared, 32)
        value += weight*prepared
    value += sum(center(factor*c, p)*y[i] for i, c in tails.items())
    return value, omitted


def replay():
    """Compare all eleven scaled lanes with fD−Δh+EJh on the full integers."""
    packets = example_packets()
    _, rows = best_rows(EXAMPLE)
    assert all(len(options) == 1 for options in rows.values())
    lanes = fields = wrong = 0
    for _, a, b, j in GEOMETRIES:
        u, v = predecessor(j)
        if b < 0:
            v = -v
        for f, pivot in product((1, 3), SLOTS):
            plan, *_ = projection(EXAMPLE, pivot, a, b, f)
            radius = carry_radius(EXAMPLE, a, b, f)
            carries = [carry_packet(packet, a, b, f, pivot, plan, radius) for packet in packets]
            last = carries[-1]
            previous = (-last[3], last[0], last[1], last[2])
            for packet, current in zip(packets, carries, strict=True):
                shifted, delayed = rotate(current), rotate(previous)
                for i, (y, levels, d, _) in enumerate(packet):
                    lanes += 1
                    expected = f*d-a*current[i]-b*shifted[i]+u*previous[i]+v*delayed[i]
                    assert (expected-d-previous[i]) % 2 == 0
                    for s, p in enumerate(INPUTS+Q):
                        scale, x, z, real, radical, extra = taps(a, b, j, p)
                        if s < 5:
                            (h, groups), = rows[p]
                            raw, omitted = grouped_digit(p, h, groups, f*scale, levels, y)
                            wrong += (raw-omitted-f*scale*d) % p != 0
                        else:
                            k = s-5
                            weight = -f*scale*EXAMPLE[k]*COFACTORS[k]*pow(M, -1, p)
                            raw = center(weight, p)*y[k]
                        assert (raw-f*scale*d) % p == 0
                        raw += x*current[i]+z*shifted[i]+real*previous[i]+radical*delayed[i]
                        raw += extra*previous[i]
                        correction = center(raw*(2-p), R)
                        out, rem = divmod(raw-correction*p, R)
                        assert not rem and abs(out) < p
                        if not b:
                            out += previous[i]
                        assert (out*R-expected*scale) % p == 0
                        fields += 1
                previous = current
    assert lanes == 11520 and fields == lanes*11 and wrong
    print("Example lanes, field checks, omitted-coordinate errors", lanes, fields, wrong)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--details", action="store_true", help="Show pivots and uncertified rows by vector")
    args = parser.parse_args()
    vectors = [tuple(map(int, line.split())) for line in sys.stdin if line.strip()]
    assert len(vectors) == len(set(vectors)) == 151, "Expected 151 distinct primitive vectors"
    assert all(len(v) == 6 and min(v) > 0 and gcd(*v) == 1 and sum(v) <= T_LIMIT for v in vectors)
    assert min(vectors, key=sum) == EXAMPLE
    guard()
    tallies = population(vectors, args.details)
    for inputs, label, n, schedules, common, checks, strict in (
        (5, "primitive", 151, 171, 754, 9300, 144),
        (5, "all", 193, 218, 947, 11880, 183),
        (286, "primitive", 115, 130, 615, 7080, 110),
        (286, "all", 145, 160, 762, 8880, 137),
    ):
        result = tallies[inputs, label]
        assert (result["vectors"], result["schedules"], result["common"],
                result["field checks"], result["strict"]) == (n, schedules, common, checks, strict)
    perturbed = (EXAMPLE[0]+1, *EXAMPLE[1:])
    assert best_rows(perturbed)[0] == 6
    print("One-coordinate negative control", perturbed, "cuts", 6)
    replay()


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic checks")
    main()
