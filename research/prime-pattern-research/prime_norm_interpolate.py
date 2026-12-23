"""Check adaptive interpolation and individual row responses on small norm panels."""

from collections import Counter, defaultdict
from fractions import Fraction
from random import Random

from prime_cube_compact import LOG_HI
from prime_norm_merge import evaluate, inverse, mixed_clips
from prime_norm_wheel import progression


def forced_hole(label, step, p):
    """The first two multiples differ by exactly one factor of the inert prime."""
    first = -label * pow(step, -1, p) % p
    if (label + first*step) % (p*p) == 0:
        first += p
    value = label + first*step
    assert first < 2*p and value % p == 0 and value % (p*p)
    return first


def progressions(rng):
    n = 32768
    gap = 24**2
    counts = progression(31, gap, n)
    stats = Counter()
    for length, primes in ((35, (5, 11, 17)), (47, (5, 11, 17, 23))):
        for step in range(1, (n-1)//length + 1):
            p = next((p for p in primes if step % p), None)
            if p is None:
                assert length == 35 and step == 935
                for x in range(n-length*step):
                    assert not all(counts[x+t*step] for t in range(length+1))
                    stats["exceptional starts"] += 1
                continue
            x = rng.randrange(n-length*step)
            t = forced_hole(31 + gap*x, gap*step, p)
            assert t <= length and counts[x+t*step] == 0
            stats["forced steps"] += 1

        # A leaf accepts a maximal run in a transformed, unwrapped coordinate.
        for scale in (1, 3, 17, 111, 1023):
            undo = pow(scale, -1, n)
            colors = set()
            for y in range(n):
                x = (y-11)*undo % n
                if not counts[x]:
                    colors.clear()
                    continue
                quotient = (scale*x+11)//n
                color = (x % length, quotient % length)
                assert color not in colors
                colors.add(color)
                stats["positive colors"] += 1

    stats["short failures"] = sum(all(counts[x:x+4]) for x in range(n-3))
    assert stats["short failures"] and stats["exceptional starts"]
    print("progressions", dict(stats))


def floors(x):
    quotient, rem = divmod(37-13*x, 15)
    if rem < 7:
        return (0,), (quotient,)
    other, residue = divmod(3*quotient-8*x-5, 21)
    return (1, int(residue >= 12)), (quotient, other)


def register(x, Q):
    q = Q*Q
    j = 7 + Q*x
    return ((7*j+4)**3 * pow(2*j+1, -1, q) + j*j) % q


def ring_paths(Q):
    """Check a raw ring computation, followed by an adaptive bit and a strided arc."""
    q = Q*Q
    origin = register(0, Q)
    slope = (register(1, Q) - origin) % q
    assert slope % Q == 0 and (slope//Q) % 2
    step = 4*Q
    size = Q//8
    arc = {(origin + step*3*i) % q for i in range(size)}
    paths = []
    for x in range(Q):
        value = register(x, Q)
        assert value == (origin+slope*x) % q
        bit_test = (value-origin) % (q//2)
        if bit_test >= q//4:
            paths.append(((0,), (bit_test,)))
            continue
        quotient, rem = divmod(value-origin, step)
        if rem:
            assert value not in arc
            paths.append(((1, 0), (bit_test, rem)))
        else:
            pos = quotient*pow(3, -1, Q//4) % (Q//4)
            assert (pos < size) == (value in arc)
            paths.append(((1, 1 + int(pos < size)), (bit_test, pos)))
    return paths


def check_paths(paths, length, stats):
    last = {}
    for x, (trace, registers) in enumerate(paths):
        key = (trace, x % length, tuple(y % length for y in registers))
        if key in last:
            start = last[key]
            step = (x-start)//length
            initial = paths[start][1]
            increments = [(v-u)//length for u, v in zip(initial, registers)]
            for t in range(1, length):
                expected = tuple(u+t*v for u, v in zip(initial, increments))
                assert paths[start+t*step] == (trace, expected)
                stats["interpolants"] += 1
            stats["pairs"] += 1
        last[key] = x


def adaptive():
    floor_stats, ring_stats = Counter(), Counter()
    for e in range(5, 13):
        Q = 1 << e
        integer = [floors(x) for x in range(Q)]
        modular = ring_paths(Q)
        assert len({path for path, _ in modular}) == 4
        assert all(pow(1+Q*x, Q, Q*Q) == 1 for x in range(Q))
        for length in (3, 5, 7):
            check_paths(integer, length, floor_stats)
            check_paths(modular, length, ring_stats)
            for x in range(Q-length):
                start, end = integer[x], integer[x+length]
                if start[0] == end[0] and (end[1][0]-start[1][0]) % length:
                    floor_stats["missing quotient"] += 1
                    if len(start[1]) == 1 and any(integer[y][0] != start[0]
                                                  for y in range(x+1, x+length)):
                        floor_stats["changed interior"] += 1
                if (start[0][0] != end[0][0]
                        and (end[1][0]-start[1][0]) % length == 0):
                    floor_stats["missing branch"] += 1
            if Q > length**2:
                values = [x*(x-length) % Q for x in range(length+1)]
                assert values[0] == values[-1] == 0 and all(values[1:-1])
                ring_stats["extracted products"] += 1
    assert all(floor_stats[k] for k in ("missing quotient", "missing branch", "pairs",
                                       "changed interior"))
    assert ring_stats["pairs"] and ring_stats["extracted products"]
    print("adaptive floors", dict(floor_stats))
    print("adaptive ring", dict(ring_stats))


def row_transcripts():
    K, n, F = 1024, 768, 24
    gap = K*F*F
    counts = progression(31, gap, n)
    by_position = defaultdict(list)
    stats = Counter()
    for i, (poly, lo, hi) in enumerate(mixed_clips(F, 31, n*K, stats)):
        assert hi-lo < K
        t = lo + (inverse(poly, 0, K)-lo) % K
        if t <= hi:
            index = evaluate(poly, t)
            assert index % K == 0 and 0 <= index < n*K
            by_position[index//K].append(i)
        stats["clips"] += 1
    assert [len(by_position[x]) for x in range(n)] == counts
    # At most one position per whole row by the coordinate span in the shell.
    assert 31+n*gap < (F*K)**2
    bound = 0
    for residue in range(25):
        starts = range(residue, n-25, 25)
        assert len(starts) >= 22
        hole = forced_hole(31+gap*residue, 25*gap, 11)
        assert not by_position[starts[hole]]
        shift = ((5-31-gap*residue)*pow(gap, -1, 25)) % 25 or 25
        seen = set()
        for x in starts:
            assert (31+gap*(x+shift)) % 25 == 5
            assert not by_position[x+shift]
            assert seen.isdisjoint(by_position[x])
            seen.update(by_position[x])
        bound += bool(seen)
    full_index = sum(bool(by_position[x]) for x in range(n-25))
    assert full_index > bound
    print("row visits, clips, positions, points, transcript cap, full index",
          stats["rows"], stats["clips"], n-25, sum(counts), bound, full_index)


def physical():
    start, stop = 8_000_000_001, 2**33
    mass = Fraction(stop-start, 2) - Fraction(stop+start, 160)
    assert mass > 166096820*LOG_HI
    assert 3**200 < 2**317
    print("theta lower, required", float(mass), float(166096820*LOG_HI))
    for label, bits, advice in (("guards", 166096820-52002530, 0),
                                ("cohort", 111070928, 0),
                                ("fiber", 55535464, 0),
                                ("fiber with CRT", 55535464, 70*192)):
        # Six reads use < 2^24 slots. A high fiber has at least 2^(h-1) positions.
        bits -= int(label.startswith("fiber"))
        budget = bits-24-32-34-advice
        depths = []
        for cost in (1, 34, 35, Fraction(34*200+317, 200)):
            depth = int(budget//cost)
            assert depth*cost <= budget < (depth+1)*cost
            depths.append(depth)
        print(label, "bits, comparisons, floors, arcs, conditional arcs", bits, *depths)
    assert 166096420-110560927-55535465 == 28
    slots = 2**21-1
    power = 55535464-70*192-29-26
    upper = 12*slots*(Fraction(1, 2**26) + Fraction(192, 2**128))
    assert upper < Fraction(1, 2)
    print("row budget exponent, six-read upper", power, float(upper))


if __name__ == "__main__":
    progressions(Random(20261219))
    adaptive()
    row_transcripts()
    physical()
