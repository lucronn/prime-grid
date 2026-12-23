"""Finite-strip survival under common shifts preserving all TF17 residues."""

from collections import Counter, defaultdict
from math import gcd, isqrt, prod
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

from prime_norm_window_wheel_quarticwheelcap import census


BASE = 1 << 17
LIMIT = 2*BASE
ENDS = (1, 3, 7, 14, 25, 35, 43, 49, 53)


def metadata(powers):
    first = list(range(LIMIT))
    for p in range(2, isqrt(LIMIT)+1):
        if first[p] == p:
            for j in range(p*p, LIMIT, p):
                if first[j] == j:
                    first[j] = p
    missing = sorted((p**(powers[p]+1), p) for p in range(2, LIMIT) if first[p] == p)
    print("first missing powers and product", missing[:5], missing[0][0]*missing[1][0])
    assert missing[0][0]*missing[1][0] > LIMIT
    wheel = prod(p**e for p, e in powers.items())
    rows = []
    for p in range(BASE+1, LIMIT):
        if first[p] != p:
            continue
        # Reduce p-1 to the exact order, then include parity.
        a = n = p-1
        while n > 1:
            ell = first[n]
            while n%ell == 0:
                n //= ell
            while a%ell == 0 and pow(-2, a//ell, p) == 1:
                a //= ell
        step = a if a%2 == 0 else 2*a
        d = gcd(step, wheel)
        m = step//d
        ell = first[m]
        left = m
        while left > 1:
            assert first[left] == ell
            left //= ell
        rows.append((p, step, d, m, ell))
    assert len(rows) == 10749
    fixed = sum(m == 1 for p, step, d, m, ell in rows)
    groups = Counter(ell for p, step, d, m, ell in rows if m > 1)
    print("fixed, moving, coordinates, largest prime groups",
          fixed, len(rows)-fixed, len(groups), groups.most_common(10))
    return rows


def arc_tests(binary):
    from random import Random

    rng = Random(20261220398)
    cases, truth = [], []
    for d in range(1, 9):
        for m in range(1, 18):
            step = m*d
            for count in (1, 3, 12):
                arcs = []
                for _ in range(count):
                    h = rng.randrange(step)
                    start = rng.randrange(5*step)
                    arcs.append((h, start, start+rng.randint(1, 3*step)))
                cases.append(f"{d} {m} {count}")
                cases.extend(f"{h} {a} {b}" for h, a, b in arcs)
                truth.append(max(sum((j+d*z-h)%step == 0 for h, a, b in arcs for j in range(a, b))
                                 for z in range(m)))
    result = run([binary, "--arcs"], input="\n".join(cases)+"\n", capture_output=True,
                 text=True, check=True)
    assert list(map(int, result.stdout.split())) == truth
    print("circular maximum checks", len(truth))


def masks():
    from fractions import Fraction as F
    from math import lcm
    from random import Random

    rng = Random(20261221398)
    signs = Counter()
    for _ in range(200):
        periods = [rng.choice((1, 2, 3, 4, 5, 8, 9)) for _ in range(6)]
        period = lcm(*periods)
        sites = range(rng.randrange(2, 21))
        killed = [{(j, rng.randrange(m)) for j in sites if rng.randrange(3) == 0} for m in periods]
        groups = defaultdict(list)
        for i, m in enumerate(periods):
            if m > 1:
                base = next(p for p in (2, 3, 5) if m%p == 0)
                groups[base].append(i)
        live = {j for j in sites if all((j, 0) not in s for m, s in zip(periods, killed) if m == 1)}
        survivors = [sum(all((j, z%m) not in s for m, s in zip(periods, killed)) for j in live)
                     for z in range(period)]
        mean = F(sum(survivors), period)
        variance = F(sum(x*x for x in survivors), period)-mean**2
        exact = {j: F(1) for j in live}
        naive = {j: F(1) for j in live}
        lower = F(len(live))
        bound = F(0)
        for indices in groups.values():
            length = lcm(*(periods[i] for i in indices))
            cap = 0
            expected = F(0)
            for i in indices:
                m = periods[i]
                limit = max(sum((j, z) in killed[i] for j in sites) for z in range(m))
                cap += limit
                expected += F(sum(j in live for j, z in killed[i]), m)
                for j in live:
                    naive[j] *= 1-F(sum((j, z) in killed[i] for z in range(m)), m)
            lower -= expected
            bound += cap*expected
            for j in live:
                valid = sum(all((j, z%periods[i]) not in killed[i] for i in indices)
                            for z in range(length))
                exact[j] *= F(valid, length)
        assert sum(exact.values()) == mean and lower <= mean and variance <= bound
        delta = mean-sum(naive.values())
        signs[(delta > 0)-(delta < 0)] += 1
    assert signs[1] and signs[-1]
    print("toy distributions, exact versus independent by prime", dict(signs))


def overlap(orbits, meta):
    from itertools import combinations
    from math import expm1

    up, down = Counter(), Counter()
    by_base = defaultdict(list)
    for p in orbits:
        step, d, m, ell = meta[p]
        assert m == ell > 4
        by_base[ell].append(p)
    stats = Counter()
    original = Counter()
    example = {}
    for ell, group in by_base.items():
        assert 4*len(group) < ell
        for p, q in combinations(group, 2):
            g = gcd(meta[p][0], meta[q][0])
            shared = gcd(meta[p][1], meta[q][1])
            assert g == ell*shared
            for key in orbits[p].keys() & orbits[q].keys():
                for h in orbits[p][key]:
                    for k in orbits[q][key]:
                        if (h-k)%shared:
                            continue
                        down[key] += 1/(ell*(ell-4*len(group)))
                        joint = (h-k)%g == 0
                        # Construct a candidate common exponent in the two periods.
                        a, b = meta[p][0], meta[q][0]
                        z = (k-h)//g * pow(a//g, -1, b//g)
                        assert ((h+a*z-k)%b == 0) == joint
                        stats[joint] += 1
                        v, s, parity = key
                        if (v+s)%3 == 0:
                            original[joint] += 1
                        if joint:
                            up[key] += 1/(ell-4)
                        if joint not in example:
                            example[joint] = (p, q, key, h, k, shared, g)
    print("pairs, equality of residual phases", dict(stats), example, "original", dict(original))
    assert original == {False: 17354}
    print("shared coordinates", len(by_base), "max positive and negative change",
          up.most_common(3), expm1(max(up.values(), default=0)), -expm1(-max(down.values(), default=0)))
    print("worst downward log bounds", down.most_common(3))


def tails(results):
    # Use only the printed floors, with one unit of upward rounding
    # on the last reported decimal of the variance-to-mean ratio.
    from math import exp, fsum

    for fraction in (.90, .99, .995):
        exponents = []
        for n, _, _, floor, _, ratio, cap in results:
            t = floor-fraction*17*n/18
            assert t > 0
            variance = (ratio+1e-7)*(floor+1)
            exponents.append(t*t/(2*(variance+cap*t/3)))
        print("fraction, minimum exponent, union bound", fraction, min(exponents),
              fsum(exp(-e) for e in exponents))


def diagnose(binary, widths, rows, dual=False):
    from prime_norm_window_wheel_quarticeven import read_output

    if dual:
        ends = (1, 2, 4, 7, 11, 18, 23, 26)
        endpoints = 9306635, 8790679
        parts = (0, 1, 5, 7)
    else:
        ends = ENDS
        endpoints = 9117194, 8611931
        parts = (0, 1, 4, 8)
        widths = {(v, -1 if v%3 == 1 else 1): n for v, n in widths.items()}
    assert len(widths) == (633 if dual else 317)
    lines = [f"{v} {min(n, ends[-1]*4096)}"+(f" {s}" if dual else "") for (v, s), n in widths.items()]
    lines.append(" ".join(map(str, ends)))
    groups = Counter(ell for p, step, d, m, ell in rows if m > 1)
    rows = sorted(rows, key=lambda row: (row[3] != 1, row[2], row[0]))
    meta = {p: (step, d, m, ell) for p, step, d, m, ell in rows}
    assert all(m == ell for p, step, d, m, ell in rows)
    for p, step, d, m, ell in rows:
        lines.append(f"{p} {step} {d} {m} {int(groups[ell] > 1)}")
    totals = []
    orbits = {}
    occupancy = defaultdict(Counter)
    capacities = defaultdict(Counter)
    seen = set()
    for line in read_output(binary, lines):
        tag, *fields = line.split()
        nums = list(map(int, fields))
        if tag == "stats":
            assert len(nums) == 6 and nums[0] > 0
        elif tag == "total":
            assert nums[0] == len(totals)
            totals.append(tuple(nums[1:]))
        elif tag == "mean":
            p, *numbers = nums
            assert p not in seen and len(numbers) == 2*(len(ends)+1)
            seen.add(p)
            step, d, m, ell = meta[p]
            for i, (mass, peak) in enumerate(zip(numbers[::2], numbers[1::2])):
                assert 0 <= mass <= peak*m
                occupancy[i][ell] += mass
                capacities[i][ell] += peak
        elif tag == "orbit":
            p, *codes = nums
            orbits[p] = defaultdict(list)
            for code in codes:
                j, raw = divmod(code, 1024 if dual else 512)
                v = raw%512-239
                sign = (1 if raw >= 512 else -1) if dual else (-1 if v%3 == 1 else 1)
                assert (v, sign) in widths and j < meta[p][0]
                orbits[p][v, sign, j%2].append(j)
                if len(orbits)%53 == 1:
                    x = pow(-2, 83048202+j, p)
                    assert (x**4+sign*x**3+v*x*x+1)%p == 0
            assert all(len(z) <= 4 for z in orbits[p].values())
        elif tag == "checks":
            checks = sum(i%251 == 0 or groups[ell] > 1 for i, (_, _, _, _, ell) in enumerate(rows))
            assert nums == [10749, checks]
            print("full scalar period checks", checks)
        else:
            assert tag == "elapsed", tag
            print("native driver seconds", nums[0]/1e9)
    assert seen == {p for p in meta if meta[p][2] > 1}
    assert set(orbits) == {p for p in seen if groups[meta[p][-1]] > 1}
    assert len(totals) == len(ends)+1 and totals[-1][::2] == endpoints
    assert all(sum(totals[j][k] for j in parts) == totals[-1][k] for k in range(3))
    overlap(orbits, meta)
    print("TF17, fixed, TF18, floor, mean ratio, variance/mean, largest movement")
    results = []
    for i, (n, fixed, actual) in enumerate(totals):
        assert n >= fixed >= actual
        # Round individual charges upward at a fixed integer scale.
        scale = 10**9
        counts = occupancy[i]
        limits = capacities[i]
        expected = {ell: (z*scale+ell-1)//ell for ell, z in counts.items()}
        lower = fixed*scale-sum(expected.values())
        variance = sum(limits[ell]*z for ell, z in expected.items())
        assert lower*180 >= 153*n*scale and variance <= 100*lower
        results.append((n, fixed, actual, lower//scale, round(lower*18/(n*scale*17), 8),
                        round(variance/lower, 7), max(limits.values())))
        print(*results[-1])
    tails(results)


def replay(widths):
    from prime_norm_window_wheel_quarticeven import compile_binary

    masks()
    rows = metadata(census())
    with TemporaryDirectory(prefix="quartic-shift-") as tmp:
        binary = compile_binary(Path(tmp), "shift")
        arc_tests(binary)
        diagnose(binary, widths, rows)


if __name__ == "__main__":
    from decimal import localcontext
    from prime_norm_window_wheel_quarticeven import reference, physical_rows

    with localcontext() as ctx:
        ctx.prec = 60
        replay({**reference.widths(), **physical_rows()})
