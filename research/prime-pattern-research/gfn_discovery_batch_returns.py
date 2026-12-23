"""Necessary short tags for returning mixed updates under a finite cache."""

from collections import Counter, defaultdict
from decimal import Decimal
from itertools import combinations, product
from math import gcd, isqrt, prod

from gfn_discovery_batch_pairs import JOBS, PRICE, THRESHOLD, YEAR
from gfn_discovery_batch_pauses import SLOTS


def edge_limit(size, depth):
    """At most this many directed edges in any size-limited set of tags."""
    bounds = [(2*size, 0)]
    for steps in range(1, depth+1):
        total = 1 << steps
        deficit = 2*size*(total-size)
        missing = -(-deficit//(steps*total))
        bounds.append((2*size-missing, steps))
    return min(bounds)


def graphs():
    cases = 0
    signed_cases = 0
    for modulus in (4, 5, 7, 8, 9, 11, 12, 13):
        # Even and odd controls, where the graph is two-in and two-out.
        depth = modulus.bit_length()-1
        edges = [(x, (2*x+b) % modulus) for x in range(modulus) for b in (0, 1)]
        assert all(sum(y == v for _, y in edges) == 2 for v in range(modulus))
        for size in range(1, modulus+1):
            limit, _ = edge_limit(size, depth)
            for group in combinations(range(modulus), size):
                selected = set(group)
                assert sum(x in selected and y in selected for x, y in edges) <= limit
                counts = {b: sum((2*x+b) % modulus in selected for x in group)
                          for b in range(-2, 3)}
                for b in range(-2, 2):
                    assert counts[b]+counts[b+1] <= limit
                for k in (1, 2):
                    assert sum(counts[b] for b in range(-k, k+1)) <= k*limit+size
                    signed_cases += 1
                cases += 1
    # For the entire four-cycle alphabet there are eight edges. An extra
    # unjustified walk bit predicts fewer.
    assert edge_limit(4, 2)[0] == 8 > edge_limit(4, 3)[0]
    print("Subsets checked, physical crossing edge bound and walk", cases, edge_limit(SLOTS, 24))
    print("Signed checks, one and two", signed_cases,
          *(k*edge_limit(SLOTS, 24)[0]+SLOTS for k in (1, 2)))


def primes(limit):
    return [q for q in range(2, limit+1) if all(q % a for a in range(2, isqrt(q)+1))]


def replay(base, level, exponent):
    """True mixed powers, with outgoing tags checked on every coincidence."""
    modulus = base**level+1
    prefix = 1
    value = 3
    states = {}
    edges = {}
    sources = set()
    both = set()
    counts = Counter()
    for bit in map(int, bin(exponent)[3:]):
        source_tag = prefix % (2*level)
        edge_tag = 2*source_tag+bit
        result = value*value*(3 if bit else 1) % modulus
        assert value == pow(3, prefix, modulus)
        assert result == pow(3, 2*prefix+bit, modulus)
        if value in states:
            assert source_tag == states[value]
            counts["state"] += 1
        if (value, result) in edges:
            assert edge_tag == edges[value, result]
            counts["edge"] += 1
        counts["source tag"] += source_tag in sources
        counts["edge tag"] += edge_tag in both
        counts["steps"] += 1
        states[value] = source_tag
        edges[value, result] = edge_tag
        sources.add(source_tag)
        both.add(edge_tag)
        prefix = 2*prefix+bit
        value = result
    return counts


def panels():
    small = primes(255)
    for level, start in ((4, 5), (8, 65), (16, 125)):
        totals = Counter()
        for core in range(start, start+60, 2):
            if core % 3 == 0:
                continue
            powers = []
            exponents = []
            for p in small:
                if core % p == 0:
                    power = p
                    valuation = 1
                    while core % (power*p) == 0:
                        power *= p
                        valuation += 1
                    powers.append((p, power))
                    exponents.append(valuation)
            if gcd(*exponents) > 1:
                continue
            assert prod(v for _, v in powers) == core
            totals["raw"] += 1
            base = 16*core
            modulus = base**level+1
            struck = any(modulus % q == 0 for q in small)
            assert struck == any(pow(base, level, q) == q-1 for q in small if q % (2*level) == 1)
            if struck:
                continue
            totals["survivors"] += 1
            exponent = core**level//prod(p for p, _ in powers)
            totals.update(replay(base, level, exponent))
        print("Reduced L, raw, live, steps, repeated states, edges, source and edge tags",
              level, *(totals[key] for key in ("raw", "survivors", "steps", "state", "edge",
                                               "source tag", "edge tag")))

    # A supplied congruence forces the same directed edge at prefixes differing
    # by 4 modulo 8. This artificial exponent is separate from the three panels.
    assert 37 in small and 173 in small and 80**2+1 == 37*173
    delta = 4*9*43
    assert delta % 8 == 4 and delta % 36 == delta % 172 == 0
    assert pow(3, delta, 80**2+1) == 1
    exponent = 2*(delta+1)+1
    assert bin(exponent).startswith("0b11") and exponent % 2
    control = replay(80, 2, exponent)
    assert control["edge"] > 0
    print("Collision control, supplied exponent, true edge repeats", exponent, control["edge"])


def cache_trace(bits, depth, slots):
    """Give each new residency its own identifier. Permit in-place replacement."""
    modulus = 1 << depth
    source = 1
    live = {source: 0}
    trace = []
    for t, bit in enumerate(bits):
        token = live[source]
        target = (2*source+bit) % modulus
        if target not in live:
            if len(live) == slots:
                del live[next(iter(live))]
            live[target] = t+1
        weight = (t+2*source+bit) % 9
        trace.append((source, 2*source+bit, (token, live[target]), weight))
        source = target
    return trace


def block_checks():
    cases = repeats = failures = 0
    for depth, slots in ((2, 2), (3, 3), (4, 4)):
        directed = edge_limit(slots, depth)[0]
        for bits in product((0, 1), repeat=10):
            trace = cache_trace(bits, depth, slots)
            groups = defaultdict(list)
            for _, _, pair, mass in trace:
                if mass:
                    groups[pair].append(mass)
            discarded = sum(sum(values)-max(values) for values in groups.values())
            earliest = sum(sum(values[1:]) for values in groups.values())
            assert discarded <= earliest
            repeats += discarded > 0
            for width in (2, 3, 5, 10):
                blocks = [trace[j:j+width] for j in range(0, len(trace), width)]
                for tag, bound in ((0, slots), (1, directed)):
                    duplicates = 0
                    previous = set()
                    for block in blocks:
                        seen = set()
                        crossings = 0
                        for row in block:
                            pair, mass = row[2:]
                            if row[tag] in seen:
                                duplicates += 1
                            elif mass and pair in previous:
                                crossings += 1
                            seen.add(row[tag])
                            if mass:
                                previous.add(pair)
                        assert crossings <= bound
                    failures += discarded > 8*duplicates
                    assert earliest <= 8*(duplicates+(len(blocks)-1)*bound)
                    cases += 1
    assert failures and repeats
    print("Trace/tag/block checks, positive discarded traces, missing-cut failures",
          cases, repeats, failures)


def prices():
    length = 333_192_839-4*(1 << 23)
    assert (1 << 24) == 2*(1 << 23) and SLOTS == 199
    cuts = (length-1)//65_536
    budget = int(Decimal(YEAR)/PRICE)
    per_load = 39*SLOTS-21
    directed, _ = edge_limit(SLOTS, 24)
    print("Steps upper, block cuts, annual admissions", length, cuts, budget)
    for jobs in JOBS:
        core = jobs-1_124_438
        available = core*THRESHOLD-per_load*budget
        tolerable = (available-1)//(8*core)
        assert 8*core*tolerable < available <= 8*core*(tolerable+1)
        print("Jobs, returns allowed, source and directed duplicate gates",
              jobs, tolerable, tolerable-SLOTS*cuts, tolerable-directed*cuts)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable arithmetic checks")
    graphs()
    panels()
    block_checks()
    prices()
