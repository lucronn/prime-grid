"""Recover one or two prime residue classes from two divisibility counts."""

from hashlib import sha256
from math import gcd, prod
from random import Random
from sys import argv
from time import process_time

from flint import arb, ctx, fmpz
import numpy as np

from proth_cm58wrapguide import FIRST, M, N, SIZE, mask
from suffix import schedule

Q = 1_482_863
CAP = 10
DEPTH = 83_073_796


def group(i):
    s = (FIRST+6*i) % Q
    return min(s, Q-s)


def members(r, live):
    candidates = set()
    for s in (r, -r):
        first = (s-FIRST)*pow(6, -1, Q) % Q
        candidates.update(i for i in range(first, SIZE, Q) if live[i])
    return sorted(candidates)[:CAP]


def census(live):
    """Count by progression, and check all counts again by folding individual labels."""
    raw = np.frombuffer(live, dtype=np.uint8)
    blocks, rem = divmod(SIZE, Q)
    counts = raw[:blocks*Q].reshape(blocks, Q).sum(axis=0, dtype=np.uint16)
    counts[:rem] += raw[blocks*Q:]
    other = (-FIRST*pow(3, -1, Q)-np.arange(Q)) % Q
    index = np.flatnonzero(np.arange(Q) <= other)
    buckets = counts[index]+counts[other[index]]*(index != other[index])
    tags = group_array(index)
    by_tag = np.empty((Q+1)//2, dtype=np.uint16)
    by_tag[tags] = buckets
    assert len(tags) == len(by_tag) and by_tag.sum() == N
    independently = np.zeros_like(by_tag)
    for offset in range(0, SIZE, 1 << 20):
        i = np.flatnonzero(raw[offset:offset+(1 << 20)])+offset
        np.add.at(independently, group_array(i), 1)
    assert np.array_equal(independently, by_tag)
    for r in (0, 1, 13, Q//2, int(np.argmin(by_tag)), int(np.argmax(by_tag))):
        subset = members(r, live)
        assert len(subset) == min(CAP, by_tag[r]) and all(group(i) == r for i in subset)
    print("Residue buckets, min, max, under cap, SHA-256", len(tags), by_tag.min(),
          by_tag.max(), (by_tag < CAP).sum(), sha256(by_tag.astype("<u2")).hexdigest())
    used = np.minimum(by_tag, CAP)
    # Every integer in one bucket has the same projection to F_Q.
    c = 29*pow(2, M, Q) % Q
    residues = (1+c*(np.arange(len(used), dtype=np.int64)**2 % Q)) % Q
    powers = np.ones_like(residues)
    for shift in range(CAP.bit_length()-1, -1, -1):
        powers = powers*powers % Q
        powers = powers*np.where((used >> shift) & 1, residues, 1) % Q
    while len(powers) > 1:
        if len(powers) % 2:
            powers = np.append(powers, 1)
        powers = powers[::2]*powers[1::2] % Q
    return int(used.sum()), int(powers[0])


def group_array(i):
    s = (FIRST+6*i) % Q
    return np.minimum(s, Q-s)


def probabilities(active):
    """Exact binomial formulas evaluated with Arb enclosures."""
    best = N/(1+((active-1)*(active-2)/2)**0.5)
    print("Active, stationary mean", active, best)
    for value in ("1.5", "1.78825", "2.2"):
        p = arb(value)/N
        singles = active*p*(1-p)**(active-1)
        doubles = active*(active-1)*p*p*(1-p)**(active-2)/2
        assert singles+doubles > arb("0.5")
        print("Mean, one, two, sum", value, *(x.str(13) for x in (singles, doubles, singles+doubles)))
    selection = 31536000-(CAP+1)*2300000-1000
    print("Budget seconds after cap, verification and setup", selection)


def histogram(modulus, t):
    """Full count by whether a nontrivial gcd is 2 or 1 modulo three."""
    single = double = 0
    k = 1 << t
    for x in range(modulus):
        d = gcd(modulus, pow(x, k, modulus)+1)
        if d > 1:
            if d % 3 == 2:
                single += 1
            else:
                assert d % 3 == 1
                double += 1
    return single, double


def recover(counts, modulus, t):
    """Return zero, one or two prime residues. The guarantee assumes at most two."""
    a, b = (v*pow(modulus, -1, Q) % Q for v in counts)
    k = pow(2, t, Q)
    if not b:
        return [] if not a else [k*pow(a, -1, Q) % Q]
    total = (a+2*b) % Q
    disc = (total*total-4*b) % Q
    delta = pow(disc, (Q+1)//4, Q)
    if (delta*delta-disc) % Q:
        return None
    roots = [(total+d)*pow(2, -1, Q) % Q for d in (-delta, delta)]
    return sorted(k*pow(y, -1, Q) % Q for y in roots)


def decode(counts, modulus, m, t):
    primes = recover(counts, modulus, t)
    if primes is None:
        return None
    inv = pow(29*pow(2, m, Q), -1, Q)
    tags = []
    for p in primes:
        square = (p-1)*inv % Q
        root = pow(square, (Q+1)//4, Q)
        if (root*root-square) % Q:
            return None
        tags.append(min(root, Q-root))
    return sorted(tags)


def expand(factors, modulus, t):
    """Independent CRT counts for supplied hits. The subset weights are integer counts."""
    k = pow(2, t, Q)
    cofactor = modulus*pow(prod(factors), -1, Q) % Q
    counts = [0, 0]
    for subset in range(1, 1 << len(factors)):
        weight = cofactor
        for j, p in enumerate(factors):
            weight = weight*(k if subset >> j & 1 else p-k) % Q
        counts[1-subset.bit_count() % 2] += weight
    return tuple(c % Q for c in counts)


def exhaustive():
    for value, hits in ((7**3, []), (257, [257]), (7**2*353, [353]), (257*353, [257, 353])):
        counts = histogram(value, 4)
        assert expand(hits, value, 4) == counts
        assert recover(counts, value, 4) == hits
        print("Exhaustive modulus, counts, factors", value, counts, hits)


def reduced():
    """Check the CRT event counts and the underlying gcd in each possible support."""
    for m, start, stop in ((127, 0, 12), (311, 0, 12), (311, 0, 64), (679, 69, 159)):
        t = m-2
        labels = list(range(start, stop))
        values = [1+(29*(FIRST+6*i)**2 << m) for i in labels]
        assert max(values) < 1 << (2*(t+1))
        a = prod(values)
        hits = [p for p in values if fmpz(p).is_prime()]
        assert len(hits) <= 2
        exact = [0, 0]
        for subset in range(1, 1 << len(hits)):
            fixed = 0
            weight = a//prod(hits)
            selected = 1
            for j, p in enumerate(hits):
                if subset >> j & 1:
                    root = pow(3, (p-1) >> (t+1), p)
                    fixed += a//p*(root*pow(a//p, -1, p) % p)
                    weight *= 1 << t
                    selected *= p
                else:
                    weight *= p-(1 << t)
            d = gcd(a, int(pow(fmpz(fixed % a), 1 << t, fmpz(a)))+1)
            assert d == selected
            exact[1 if d % 3 == 1 else 0] += weight
        counts = tuple(v % Q for v in exact)
        assert expand(hits, a, t) == counts
        recovered = decode(counts, a, m, t)
        assert recovered == sorted(group(i) for i, p in zip(labels, values) if p in hits)
        print("Reduced M, first, length, counts, groups", m, start, stop-start, counts, recovered)


def propose(counts, modulus, live):
    """Use one decoded tag. A third prime may invalidate the two-hit assumption."""
    tags = decode(counts, modulus, M, DEPTH)
    if not tags:
        return []
    return members(tags[0], live)


def planted(live, modulus):
    """Check recovery on the full progression using simulated hidden indices."""
    rng = Random(2026121857)
    cases = [[], [0], [1, 2], [0, 0], [Q//2], [Q//2, Q//2]]
    for j in range(4096):
        tags = [rng.randrange((Q+1)//2) for _ in range(1+j % 2)]
        if j % 10 == 1:
            tags[1] = tags[0]
        cases.append(sorted(tags))
    for expected in cases:
        ps = []
        for r in set(expected):
            labels = members(r, live)
            assert len(labels) >= expected.count(r)
            for i in rng.sample(labels, expected.count(r)):
                ps.append((1+29*(FIRST+6*i)**2*pow(2, M, Q)) % Q)
        counts = expand(ps, modulus, DEPTH)
        got = decode(counts, modulus, M, DEPTH)
        assert expected == got
        assert propose(counts, modulus, live) == (members(expected[0], live) if expected else [])
    print("Planted cases, repeated residues", len(cases),
          sum(len(t) == 2 and t[0] == t[1] for t in cases))


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 192
    started = process_time()
    assert schedule(M, 63).order_bits == DEPTH+1
    assert M % 3 and fmpz(Q).is_prime() and Q % 4 == 3
    assert fmpz(-58).jacobi(Q) == -1 and (Q*Q).bit_length() == 41
    exhaustive()
    reduced()
    before = process_time()
    live = mask()
    loaded = process_time()
    active, residue = census(live)
    assert active == 7_401_259
    print("Modulus projection", residue)
    probabilities(active)
    after = process_time()
    planted(live, residue)
    if len(argv) == 3:
        print("Indices to verify", propose(tuple(map(int, argv[1:])), residue, live))
    print("CPU, controls, mask, census, planted, total",
          before-started, loaded-before, after-loaded, process_time()-after, process_time()-started)

