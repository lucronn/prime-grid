"""Shared tangent strips, dyadic line counts and actual site prices."""

from collections import Counter
from decimal import Decimal as D, ROUND_CEILING, getcontext
from itertools import product
from math import gcd, isqrt

from flint import fmpz_mat
import numpy as np

from prime_norm_window_strips import A, G, HEIGHT, LN2, R, START_BITS, YEAR, b, f, sweeps
from prime_norm_window_zero import FALSE, PAIR, RATE, selection

getcontext().prec = 56
N = 32768
SCAN = 55365455
ADDRESS = 55288000


def prefixes():
    stats = Counter()
    for stride in range(1, 49):
        for step in range(1, stride + 1):
            if stride % step:
                continue
            for n in (4, 8, 16):
                weights = [(7 * i + 1) % n for i in range(n)]
                prefix = [weights[0]]
                for weight in weights[1:]:
                    prefix.append(prefix[-1] ^ weight)
                assert prefix[-1] == 0

                def value(s):
                    if s % step or not 0 <= s < n * stride:
                        return 0
                    return prefix[s // stride]

                for s in range(-step, (n + 1) * stride + step):
                    i, rem = divmod(s, stride)
                    target = weights[i] if not rem and 0 <= i < n else 0
                    assert value(s) ^ value(s - step) == target
                    stats["wrong step"] += value(s) ^ value(s - 1) != target
                    stats["tests"] += 1
    assert stats["wrong step"]
    print("prefix", dict(stats))


def common_minor():
    scale, stride, n, modulus = 2**17, 64, 4, 8
    start = (scale**2 + 54) // 72 + stride
    starts = [start + gap + d * 65536 for gap in (0, 6000) for d in range(4)]
    width = n * stride
    by_x, by_v = Counter(), Counter()
    candidates = []
    edges = set()
    for t in starts:
        band_x, band_v = set(), set()
        for x, v, distance, _ in sweeps(t - stride//4, width + stride//2, scale):
            if min(abs(4*x+1), abs(9*v-1)) < 100 * width:
                continue
            assert x not in band_x and v not in band_v
            band_x.add(x)
            band_v.add(v)
            edges.add((x, v))
            by_x[x] += 1
            by_v[v] += 1
            delta = distance - stride//4
            if (t == start and 0 <= delta < width and delta % modulus == 0
                    and delta // stride % 2 == 0 and stride//4 <= delta % stride < 3*stride//4):
                candidates.append((x, v))
    selected = []
    for x, v in candidates:
        if all((x, w) not in edges and (z, v) not in edges for z, w in selected):
            selected.append((x, v))
    assert len(selected) >= 2
    checks = 0
    for step in (1, 2, 4, 8):
        for shift in range(-stride//4, stride//4+1, step):
            for (x, _), (_, v) in product(selected, repeat=2):
                deltas = [f(x) + b(v) - t - shift for t in starts]
                value = sum(0 <= s < width and s % step == 0 and s//stride % 2 == 0
                            for s in deltas)
                assert value == ((x, v) in selected)
                checks += 1
    print("common minor, entries, max degrees", len(selected), checks,
          max(by_x.values()), max(by_v.values()))


def ceil_ratio(a, b):
    return -((-a) // b)


def possible_levels(d, e, constant, length, n, stride, tolerance):
    # Integer dual scaled by e for (u/L, i/n, (c+iK-du-ez)/tolerance).
    basis = fmpz_mat([[e * length, 0, 0], [0, e * n, 0],
                      [-d * length, stride * n, -tolerance]])
    reduced = basis.lll()
    dual = [int(reduced[0, j]) for j in range(3)]
    base = dual[2] * constant
    lower = sum(min(x, 0) for x in dual) * tolerance - base
    upper = sum(max(x, 0) for x in dual) * tolerance - base
    step = abs(e) * tolerance
    return dual, ceil_ratio(lower, step), upper // step


def toy_blocks(t, n, stride, scale, length, stats):
    result = set()
    for chart, sign in product((0, 1), (-1, 1)):
        free, normal = (b, f) if chart == 0 else (f, b)
        alpha, beta = (2, 1) if chart == 0 else (9, -2)
        for start in range(-scale // 8, scale // 8, length):
            top = t + (n - 1) * stride - free(start)
            disc = beta**2 + 4 * alpha * top
            if 64 * disc < scale**2:
                continue
            center = (sign * isqrt(disc) - beta) // (2 * alpha)
            d = 18 * start - 2 if chart == 0 else 4 * start + 1
            e = 2 * alpha * center + beta
            c = t - free(start) - normal(center)
            assert abs(e) * 10 >= scale
            tolerance = 4096 * length**2
            dual, lower, upper = possible_levels(d, e, c, length, n, stride, tolerance)
            stats["blocks"] += 1
            stats["empty slab"] += upper < lower
            stats["single slab"] += upper == lower
            if abs(e) > 216 * length * n * tolerance:
                assert upper <= lower
                stats["narrow"] += 1
            triples = 0
            hits = 0
            for u, i in product(range(length), range(n)):
                intercept = c + i * stride - d * u
                left, right = intercept - tolerance, intercept
                if e < 0:
                    left, right = -right, -left
                lo = max(-20 * length, ceil_ratio(left, abs(e)))
                hi = min(20 * length, right // abs(e))
                for z in range(lo, hi + 1):
                    slack = intercept - e * z
                    assert 0 <= slack <= tolerance
                    dot = (dual[0] * u * n * tolerance + dual[1] * i * length * tolerance
                           + dual[2] * (slack - c) * length * n)
                    index, rem = divmod(dot, length * n * tolerance * abs(e))
                    assert not rem and lower <= index <= upper
                    j, w = start + u, center + z
                    x, v = (w, j) if chart == 0 else (j, w)
                    error = f(x) + b(v) - t - i * stride
                    assert abs(error) <= tolerance
                    stats["false first"] += triples == 0 and error != 0
                    triples += 1
                    if error or (abs(4*x+1) < scale//4) != bool(chart):
                        continue
                    if (1 if 2 * alpha * w + beta > 0 else -1) != sign:
                        continue
                    hits += 1
                    assert (x, v, i) not in result
                    result.add((x, v, i))
                    stats["curvature needed"] += slack != 0
                    stats["last rank"] += i == n - 1
                    stats["second chart"] += chart == 1
                    stats["negative"] += x < 0 or v < 0
            stats["false triples"] += triples - hits
            stats["ambiguous hits"] += hits > 0 and triples > 1
            stats["unique hits"] += hits == triples == 1
    return result


def strips():
    stats = Counter()
    for r, n, stride, length in ((10, 4, 2, 2), (11, 4, 5, 4), (13, 8, 3, 2), (16, 4, 5, 1)):
        scale = 1 << r
        for offset in (0, 1, 21):
            t = (scale**2 + 54) // 72 + offset
            expected = {(x, v, i) for i in range(n)
                        for x, v, _, _ in sweeps(t + i * stride, 0, scale)}
            actual = toy_blocks(t, n, stride, scale, length, stats)
            assert actual == expected, (r, n, stride, expected ^ actual)
            stats["hits"] += len(actual)
    assert all(stats[key] for key in ("last rank", "second chart", "negative",
                                     "ambiguous hits", "unique hits", "curvature needed", "false first"))
    print("joint strips", dict(stats))


def line_counts():
    stats = Counter()
    for k in (3, 5, 7):
        modulus = 1 << k
        for a, b0 in product(range(-4, 5), repeat=2):
            if gcd(a, b0) != 1:
                continue
            form = 9*a*a + 2*b0*b0
            square_counts = Counter(z*z % modulus for z in range(modulus))
            counts = Counter(((a*x + b0*v) % modulus, (f(x) + b(v)) % modulus)
                             for x, v in product(range(modulus), repeat=2))
            for target in (0, 1, 5, 7):
                masses = []
                for line in range(modulus):
                    count = counts[line, target]
                    if b0 % 2:
                        assert count <= 2
                    else:
                        disc = form * (72 * target + 17) - (36*line + 9*a - 4*b0)**2
                        assert disc % 8 == 0
                        assert count == square_counts[(disc // 8) % modulus]
                        stats["singular"] += count > 4
                    masses.append(count)
                    stats["classes"] += 1
                assert sum(masses) == modulus
                for width in (1, 3, 7, modulus):
                    assert sum(masses[:width]) <= 6 * width + 4 * isqrt(2 * modulus)
                stats["full periods"] += 1
    assert stats["singular"]
    print("primitive lines", dict(stats))


def mean_sites():
    # Odd-only sieve. Compute outward log bounds in small integer batches.
    flags = np.ones(1 << 24, dtype=np.bool_)
    flags[:2] = False
    for p in range(3, isqrt(1 << 25) + 1, 2):
        if p == 3 or flags[p // 2]:
            flags[p*p//2::p] = False
    assert int(flags.sum()) == 2063687
    scale = 1 << 58
    small = D(1)
    total = D(0)
    for first in range(0, len(flags), 1 << 19):
        primes = 2 * (first + np.flatnonzero(flags[first:first + (1 << 19)])) + 1
        for prime in primes[primes <= 256]:
            p = int(prime)
            small *= 1 - D(1 if p % 8 in (1, 3) else -1) / p
        primes = primes[primes > 256]
        split = np.isin(primes % 8, [1, 3])
        term = scale // primes
        for j in range(1, 6):
            signed = -term if j % 2 == 0 else np.where(split, -term, term)
            total += D(int(signed.sum())) / (j * scale)
            term //= primes
    rounding = D(3 * 2063687) / scale + D(1) / (5 * 256**5) + D("1e-40")
    pi = D("3.1415926535897932384626433832795028841971693993751")
    lo = pi / D(18).sqrt() * small * (total - rounding).exp() - D("1e-30")
    hi = pi / D(18).sqrt() * small * (total + rounding).exp() + D("1e-30")
    assert 0 < hi - lo < D("1e-9")
    print("actual sites per slot", lo, hi)
    return hi


def physical():
    assert A - 2 == 110730963
    assert 2**(R - 16 - 3 * SCAN) > 216 * 9 * 4096
    assert ADDRESS < SCAN and 2 * ADDRESS + 12 < A - 2
    assert (R - (A - 2)) - ADDRESS >= 10
    assert 2 * ADDRESS > (A - 2 + 1) // 2 + 26
    assert 720 * 8 * 4 * 64 * 2**16 < 2**37
    assert (ADDRESS + 10) < 2**26
    risk_log = 37 + 23 + 15 + R - (A - 2) + 3 * ADDRESS - (START_BITS - 28)
    assert risk_log < -160
    assert 23 + 2*SCAN + 12 + 5 < 110731000
    assert 49116055 < 2 * SCAN
    assert 24 * (1 << 14) * 2**10 < 2**30
    assert 25 + 15 + A - 2 + 49116055 - R < -6200000
    assert 2 * (54900002 - 55730954) + 30 < -1650000
    print("scan length bits, address bits, union exponent", SCAN, R - ADDRESS + 8, risk_log)
    assert risk_log + 4 < -160
    digit = 256 * 2**28 * (2 * 65535 * (-D(2)*154500**2/START_BITS).exp()
                            + 18 * (-D(2)*5000**2/(G-START_BITS)).exp())
    guard = 256 * (D(2)**(HEIGHT-3*A) + D(2)**(49116055+21-A) + D(2)**-86)
    assert guard < D(2)**-75 and digit < D(2)**-250
    assert D("12.05153") + D("7.382") / 16384 < PAIR
    print("extended digit and guard risk logs", float(digit.ln()/LN2), float(guard.ln()/LN2))


def budget(n, groups):
    slots = groups * 4 * n
    return (YEAR - 75*86400 - 4*groups*4700 - D(".0010003")*slots
            - 1 - D("2444125.938668") - D("2555016.357668"))


def calendar(mean):
    winner = (D(0), 0)
    for groups in range(56, 65):
        slots = groups * 4 * N
        net, _ = selection(4 * N * RATE, PAIR, groups, 6, FALSE)
        room = net - D(".50001") - D(2)**-160
        cap = int((slots * mean / room).to_integral_value(rounding=ROUND_CEILING))
        available = budget(N, groups)
        winner = max(winner, (available / cap, groups))
        if groups in (56, 57, 60, 64):
            print("quartets, slots, net, cap, seconds, seconds per site", groups, slots,
                  float(net), cap, float(available), float(available/cap))
    assert winner[1] == 64
    print("best", float(winner[0]), winner[1])


def dependent_costs():
    trials = 0
    for costs in ((0, 1, 100, 200), (300, 1, 2, 3), (10, 0, 1, 0)):
        for wins in (1, 2, 3):
            for length in range(1, 6):
                work = 0
                successes = 0
                for draw in product(range(4), repeat=length):
                    for item in draw:
                        work += costs[item]
                        if item < wins:
                            successes += 1
                            break
                assert work * wins == sum(costs) * successes
                assert successes == 4**length - (4-wins)**length
                trials += 4**length
    print("dependent stopped lists", trials)


def all_labels(mean):
    best = (D(0),)
    for n in [*range(16384, 65536, 1024), 65535]:
        mu = 4*n*RATE
        success = mu * (1 - D("1e-6")) - PAIR * mu**2 / 2
        fixed, stopped = (D(0),), (D(0),)
        first = None
        for groups in range(1, 257):
            chance = 1 - (1 - success)**groups
            # One aggregate 2^-60 charge covers the guard, digits and address.
            net = chance - D(".002002") - groups * FALSE * mu - D(2)**-60
            if first is None and net >= D(".5"):
                first = (groups, float(net))
            room = net - D(".50001")
            if room <= 0:
                continue
            available = budget(n, groups)
            per_group = 4*n*mean
            full = int((per_group * groups / room).to_integral_value(rounding=ROUND_CEILING))
            cap = int((per_group * chance / (success * room)).to_integral_value(rounding=ROUND_CEILING))
            assert cap <= full and net - per_group * chance / (success * cap) >= D(".50001")
            fixed = max(fixed, (available/full, n, groups, full, float(net)))
            stopped = max(stopped, (available/cap, n, groups, cap, float(net)))
        best = max(best, stopped)
        if n in (16384, 32768, 65535):
            print("first, fixed, stopped", n, first, fixed, stopped)
    speed, n, groups, cap, net = best
    print("grid", best, "slots, input bytes, seconds", 4*n*groups,
          groups * ((START_BITS + 1 + 86 + 7)//8), budget(n, groups))


if __name__ == "__main__":
    prefixes()
    common_minor()
    strips()
    line_counts()
    physical()
    mean = mean_sites()
    calendar(mean)
    dependent_costs()
    all_labels(mean)
