"""Two prefix proofs, small matched controls and filter prices for dirichlet_lift.md."""

from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import gcd
from random import Random

from bank_prefix import supply
from binary_rank import timed
from cubic_short import strong_filter
from cubic_sign_price import PAIR_ERROR, PROOF
from cycle_bit import SQUARE_SECONDS
from cyclic_trace import ROUNDS
from dyadic import N_BITS
from eta import BOUND
from inert_cube import POPULATION, inert_pool
from primitive import divisors
from probe import YEAR
from signed_price import FULL_BYTES, geometric
from signed_root import factors, run_controls
from structure import primes_through
from ternary_count import quotient


def prefixes(n):
    values = [0]
    for t in range(1, n):
        values.append((values[-1]+quotient(gcd(n, t))) % 3)
    return values


def prefix_checks():
    counts = Counter()
    worst = {}
    for n in (*range(5, 1024, 2), 1445, 1625, 1715, 3125, 3773, 3875):
        if n % 9 not in (2, 5):
            continue
        parts = factors(n)
        powers = [(p**j, quotient(p)) for p, e in parts for j in range(1, e+1)]
        slope = sum(q*pow(d, -1, 3) for d, q in powers) % 3
        h = prefixes(n)
        for x, value in enumerate(h):
            assert value == sum(q*(x//d) for d, q in powers) % 3
            assert (value+h[n-1-x]) % 3 == (n*slope-quotient(n)) % 3
        counts["endpoints"] += n
        loss = Q(n-h.count(0), n)
        if parts == [(n, 1)]:
            assert not loss
            counts["primes"] += 1
            continue
        p = min(d for d, q in powers if q)
        length = (p-1)//2
        hit = sum((h[(x+length) % n]-h[x]+n*slope*((x+length)//n)) % 3 != 0
                  for x in range(n))
        assert Q(hit, n) >= Q(length, p)-Q(length, p*p)
        assert 2*loss >= Q(hit-length, n)
        counts["windows"] += 1
        if len(parts) == 1:
            counts["proper powers"] += 1
            continue
        label = "repeated" if any(e > 1 for p, e in parts) else "squarefree"
        worst[label] = min(worst.get(label, (1, n)), (loss, n))
        if n*slope % 3 != quotient(n):
            assert 2*loss >= 1
            counts["reflection"] += 1
            continue
        u = parts[0][0]**parts[0][1]
        v = n//u
        a, b = v*((u-1)//2), u*((v-1)//2)
        detected = 0
        for x in range(n):
            delta = h[(x+a+b) % n]-h[(x+b) % n]-h[(x+a) % n]+h[x]
            wrap = int(x >= n-a)-int((x+b) % n >= n-a)
            assert delta % 3 == n*slope*wrap % 3
            detected += delta % 3 != 0
        assert detected == 2*min(a, b) and 4*loss >= Q(detected, n)
        counts["four translates"] += 1
    print("prefix checks", dict(counts), "minimum rejection", worst)


def carry_distances():
    counts = Counter()
    for m in (5, 7, 9):
        sizes = [p for p in range(3, m, 2) if gcd(p, m) == 1]
        lengths = {p: [m*u//p for u in range(p)] for p in sizes}
        best = {p: p*m for p in sizes}
        for tail in product(range(3), repeat=m-1):
            # The first correction may be fixed to zero by a common translation.
            g = (0,)+tail
            hist = [g.count(i) for i in range(3)]
            errors = []
            for v in reversed(g):
                errors.append(m-max(hist))
                hist[v] -= 1
                hist[(v+1) % 3] += 1
            for p, steps in lengths.items():
                best[p] = min(best[p], sum(errors[k] for k in steps))
                counts["corrections"] += 1
        for p, steps in lengths.items():
            distance = min(sum(min(abs(j-k), m-abs(j-k)) for j in steps) for k in steps)
            assert distance == best[p]
            assert distance >= Q(m*(p*p-1), 4*p)-Q(p-1, 2)
            counts["rectangles"] += 1
    print("carry minima", dict(counts))


def triple(n, counts):
    total = 0
    for d in divisors(n):
        total += len(divisors(n//d))
        counts["divisor scans"] += 1
    return total % 9 in (3, 6)


def filtered(n, counts):
    parts = factors(n)
    value = 0
    for p, e in parts:
        for j in range(1, e+1):
            counts["powers"] += 1
            if (n//p**j-1) % 101 == 0:
                value += quotient(p)
    return value % 3 == quotient(n)


def controls():
    times = Counter()
    with timed(times, "pool"):
        cases = inert_pool()
    with timed(times, "trial"):
        trial = primes_through(997)
    with timed(times, "draws"):
        rng = Random(20261217)
        words = [rng.getrandbits(164) for _ in range(ROUNDS)]

    def prefix(n, counts):
        h = prefixes(n)
        counts["prefix entries"] += n
        for i, word in enumerate(words):
            counts["queries"] += 1
            if h[word % n]:
                counts[f"failure {i+1}"] += 1
                return False
        return True

    run_controls(cases, "uniform", lambda n, counts: True, times["pool"])
    run_controls(cases, "TF997", lambda n, counts: all(n == p or n % p for p in trial),
                 times["pool"]+times["trial"])
    run_controls(cases, "triple", triple, times["pool"])
    run_controls(cases, "cofactor, factored", filtered, times["pool"])
    run_controls(cases, "prefix", prefix, times["pool"]+times["draws"])


def prices():
    size = POPULATION
    lower = supply(size)
    rate = Q(3, 4)+Q(1, 4*BOUND)
    delta = ROUNDS*PAIR_ERROR
    mean, second = geometric(rate, ROUNDS)
    cap = Q(404, 100)
    variance = size*(second-1+ROUNDS**2*delta)+3*size**2*ROUNDS**2*delta
    slack = size*(cap-mean-ROUNDS*delta)-ROUNDS
    overrun = variance/(variance+slack**2)
    false = size*(rate**ROUNDS+delta)
    assert slack > 0 and lower-overrun-false > Q(1, 2)
    print("prefix cap, overrun, false, lower, bytes",
          *map(float, (cap, overrun, false, lower-overrun-false)), ROUNDS*FULL_BYTES)
    cube_risk = size*8*(Q(1, BOUND**3)+Q(1, 60*BOUND**2))
    print("cube risk, lower", float(cube_risk), float(lower-cube_risk))
    length = N_BITS+28
    powers = length//28
    for bits in (64, 72, 80, 84, 86, 88, 96, 104, 112):
        per_input = Q(powers*length, 2**(bits-1))
        print("bits, cofactor union, mask-residue union", bits,
              float(size*per_input), float(size**2*per_input))
        if bits == 88:
            assert size*per_input < Q(1, 1000)
            print("88-bit lower", float(lower-size*per_input-Q(1, 2**95)))
    rho = Q(powers*length, 2**63)
    over = size*(rho+rho**2)/(Q(size, 25)-2)
    failure = size*rho**3
    print("three 64-bit rounds, overrun, false, lower", *map(float, (over, failure,
          lower-over-failure-Q(1, 2**95))))
    for ratio in (1, 2, 3):
        room = (YEAR-76)*86400-2*ratio*PROOF-size*Q(1, 1000)
        for cost in (1, Q(104, 100), cap):
            seconds = room/(size*cost)
            print("relative cost, cap, seconds, products", ratio, float(cost), float(seconds),
                  int(seconds/(ratio*SQUARE_SECONDS)))


def sample():
    rng = Random(20261217)
    counts = Counter()
    times = Counter()
    with timed(times, "bank"):
        for bits in (88, 64, 64, 64):
            for _ in range(4096):
                counts["proposals"] += 1
                n = (1 << (bits-1))+2*rng.getrandbits(bits-2)+1
                if strong_filter(n, rng, counts):
                    break
            else:
                raise AssertionError("sample exhausted")
    print("toy prime bank", dict(counts), "ms", 1000*times["bank"])


if __name__ == "__main__":
    prefix_checks()
    carry_distances()
    controls()
    prices()
    sample()
