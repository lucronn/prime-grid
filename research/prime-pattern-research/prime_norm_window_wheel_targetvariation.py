"""Full-label angular decisions, wheel discrepancy and scalar run controls."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import isqrt

from prime_norm_window_wheel_bandpilot import coefficients, low_root, norm
from prime_norm_window_wheel_sectorcost import energy
from prime_norm_window_wheel_singleton import primes_to, sieve_square


PERIOD, WHEEL, CARRIES = 7, 5, 8
BLOCK = WHEEL*CARRIES
SIZE = BLOCK*PERIOD
RANKS = 5


def decisions(x, z, t, intercept, siblings):
    a, b = 12*x+3, 18*z-2
    rotating = a*(2*t-SIZE)+SIZE*b >= 0
    piecewise = a+max(b, 0)-max(3*t-SIZE, 0)+100 >= 0
    leading = (a >= 0) == (intercept < 4)
    joint = (a >= b) == (siblings[1] < siblings[3])
    return rotating, piecewise, leading, joint


def table(u, slope, rank):
    start = 3*u*u+7
    law = {}
    for j, unit, intercept in product(range(CARRIES), range(1, WHEEL), range(PERIOD)):
        base = start+8*u*u*j
        offset = ((unit-17-72*base)*pow(72*64*u*u, -1, WHEEL)) % WHEEL
        siblings = tuple(j+CARRIES*offset+BLOCK*((intercept+i*slope) % PERIOD)
                         for i in range(RANKS))
        t = siblings[rank]
        assert t not in law
        law[t] = intercept, siblings
    assert set(law) == {t for t in range(SIZE) if (17+72*(start+8*u*u*t)) % WHEEL}
    return law


def recover(t, slope, rank):
    high = t//BLOCK
    intercept = (high-rank*slope) % PERIOD
    indices = []
    for i in range(RANKS):
        delta = ((i-rank)*slope) % PERIOD
        indices.append(t+BLOCK*(delta-PERIOD*int(high >= PERIOD-delta)))
    return intercept, tuple(indices)


def sites(u):
    start = 3*u*u+7
    spacing = 8*u*u
    radius = isqrt(start+spacing*SIZE)+1
    direct, reduced = {}, {}
    for z in range(-radius, radius+1):
        root = low_root(start-norm(0, z), u.bit_length()-1)
        for x in range(root-((radius+root)//u)*u, radius+1, u):
            t, rem = divmod(norm(x, z)-start, spacing)
            if not rem and 0 <= t < SIZE:
                direct[x, z] = t
    for word in range(u):
        poly, (ox, oz, p, q, s, r) = coefficients(u, word, start)
        xb = ((radius+abs(ox))*abs(r)+(radius+abs(oz))*abs(s))//u**2
        yb = ((radius+abs(ox))*abs(q)+(radius+abs(oz))*abs(p))//u**2
        for a, b in product(range(-xb, xb+1), range(-yb, yb+1)):
            t, rem = divmod(energy(poly, a, b), 8)
            if not rem and 0 <= t < SIZE:
                reduced[ox+u*(p*a+s*b), oz+u*(q*a+r*b)] = t
    assert direct == reduced
    return direct


def targets(u):
    start = 3*u*u+7
    points = sites(u)
    labels = [17+72*(start+8*u*u*t) for t in range(SIZE)]
    primes = primes_to(isqrt(max(labels)))
    trial = [p for p, flag in enumerate(primes) if flag]
    actual = {t for t, n in enumerate(labels) if all(n % p for p in trial if p*p <= n)}
    assert all(Counter(points.values())[t] == 1 for t in actual)
    weights = sieve_square(41, 1)
    square = [sum(w for d, w in weights.items() if n % d == 0)**2 for n in labels]
    hits, checked = Counter(), 0
    for slope, rank in product(range(PERIOD), range(RANKS)):
        law = table(u, slope, rank)
        assert all(recover(t, slope, rank) == pair for t, pair in law.items())
        counts = [Counter() for _ in range(4)]
        for (x, z), t in points.items():
            derived = decisions(x, z, t, *recover(t, slope, rank))
            if t in law:
                assert derived == decisions(x, z, (labels[t]-17-72*start)//(72*8*u*u), *law[t])
                checked += 1
            for j, include in enumerate(derived):
                if include:
                    counts[j][t] += 1
        for j, count in enumerate(counts):
            successes = sum(count[t] for t in actual)
            assert successes <= sum(m*square[t] for t, m in count.items())
            hits[j] += successes
    print("u, sites, prime labels, allowed comparisons, repeated hits",
          u, len(points), len(actual), checked, list(hits.values()))


def wheel_checks():
    # Exact continuous and discrete averages including singleton contacts.
    cases = ties = 0
    top = 0
    for a, b, sign in product(range(-10, 301, 10), range(-10, 301, 10), (-1, 1)):
        lo, hi = sorted((a, b))
        inside = max(0, min(hi, SIZE)-max(lo, 0))
        area = inside if sign < 0 else SIZE-inside
        picks = [sign*(t-a)*(t-b) >= 0 for t in range(SIZE)]
        raw = sum(picks)
        changes = sum(x != y for x, y in zip(picks, picks[1:]))
        assert changes <= 2
        ties += a == b and 0 <= a < SIZE and sign < 0 and raw == 1 and area == 0
        runs = int(picks[0])+sum(y and not x for x, y in zip(picks, picks[1:]))
        assert runs <= changes+1
        for missing in range(5):
            allowed = raw-sum(picks[missing::WHEEL])
            assert abs(WHEEL*allowed-4*raw) <= 4*changes*WHEEL
            assert abs(WHEEL*allowed-4*area) <= 4*2*WHEEL
            top = max(top, abs(WHEEL*allowed-4*area))
            cases += 1
    assert ties > 0
    # One linear classifier of a binary feature can change at every integer.
    parity = [t % 2 > 0 for t in range(SIZE)]
    flips = sum(x != y for x, y in zip(parity, parity[1:]))
    assert flips == SIZE-1 and flips > 28*2
    print("wheel and run cases, isolated, max gap, parity changes",
          cases, ties, float(F(top, 4*SIZE)), flips)


def physical():
    positions = 9834280
    gain, ln2 = F(10289, 1000), F(6931, 10000)
    for k, a in product((0, 6900000), (0, 259000)):
        variation_bits = 5+k+259000-a
        length_bits = 132877108-a
        assert length_bits-variation_bits-48402919 >= 77315180
        assert length_bits-variation_bits-125717800-4 >= 299
    for name, threshold, cutoff, length in (
            ("low", 14, 125717800, 132877108),
            ("other panels", 20, 89770000, 96930927),
            ("unit", 43, 41368600, 48528008)):
        rate = 6*gain/(ln2*cutoff)
        chance = rate*positions/threshold
        assert chance < F(1, 2)-F(1, 10**6)
        tail_bits = length-7159005-cutoff-4
        assert tail_bits >= 299
        print(name, "cap per selected, at cutoff, half/rate, tail bits",
              float(rate), float(chance), float(1/(2*rate)), tail_bits)


if __name__ == "__main__":
    wheel_checks()
    targets(16)
    targets(32)
    physical()
