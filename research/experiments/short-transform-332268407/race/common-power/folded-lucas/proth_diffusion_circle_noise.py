"""How much omission noise can a single norm-one sum tolerate?"""
from collections import Counter
from functools import reduce
from hashlib import sha256
from itertools import combinations
from math import comb, gcd, prod
from operator import xor
from random import Random
from time import process_time

from flint import arb, ctx, fmpz

from proth_diffusion_circle import EXPONENT, Circle, binary, proper_splits
from proth_eta_band31 import DIGEST, FILE, LE

POOL = 11_648_887
FIELD_SIZE = 1 << 54
PROOFS = 13
DEPTHS = ((1, 2), (49, 100), (19, 40), (37, 80), (9, 20), (2, 5), (1, 3))


def envelope(n, q, p, e, guesses):
    """Bounds for an observer of the XOR alone, allowing at least three guesses."""
    assert guesses >= 3
    r = p + (1-p)*e
    clear = n*p*(1-r)**(n-2)*(1-r+(n-1)*(r-p/2))
    # Ignore the upper limit on k in the shifted binomial tail.
    tail = 1-(1-r)**(n+1)-(n+1)*r*(1-r)**n
    error = 2*q*guesses*p/(n*(n+1)*(1-r)**2)
    return clear, error*tail, error


def moments(circle, values, words):
    zero = circle.field.zero()
    sums = [zero]*words
    parity = 0
    for z in values:
        parity ^= 1
        step = z*z
        power = z
        for j in range(words):
            sums[j] = sums[j]+power
            power = power*step
    return parity, sums


def recurrence(circle, samples):
    """Berlekamp-Massey in characteristic two. Return the monic locator."""
    zero = circle.field.zero()
    one = circle.field.one()
    size = len(samples)
    current = [one]+[zero]*size
    previous = current.copy()
    degree, delay, last = 0, 1, one
    for i, term in enumerate(samples):
        discrepancy = term
        for j in range(1, degree+1):
            discrepancy += current[j]*samples[i-j]
        if discrepancy.is_zero():
            delay += 1
            continue
        backup = current.copy()
        scale = discrepancy/last
        for j in range(size+1-delay):
            if not previous[j].is_zero():
                current[j+delay] += previous[j]*scale
        if 2*degree <= i:
            degree = i+1-degree
            previous, last, delay = backup, discrepancy, 1
        else:
            delay += 1
    return circle.polys(current[:degree+1][::-1])


def recover(circle, parity, odd):
    """Recover at most twice as many distinct contributors as odd moments."""
    positive = [circle.field(parity)]
    for j in range(1, 2*len(odd)+1):
        if j % 2:
            positive.append(odd[j//2])
        else:
            positive.append(positive[j//2]**2)
    negative = [z**(1 << circle.bits) for z in positive[:0:-1]]
    locator = recurrence(circle, negative+positive)
    if locator.degree() > 2*len(odd):
        return []
    roots = [z for z, _ in locator.roots() if z**circle.size == 1]
    if len(roots) != locator.degree() or moments(circle, roots, len(odd)) != (parity, odd):
        return []
    return sorted(circle.representative(z) for z in roots)


def expanded_control():
    circle = Circle(3)
    tags = [circle.character(j) for j in range(1, circle.size+1)]
    tests = 0
    for size in range(5):
        for indices in combinations(range(1, circle.size+1), size):
            answer = moments(circle, [tags[j-1] for j in indices], 2)
            assert recover(circle, *answer) == list(indices)
            tests += 1
    circle = Circle(27)
    rng = Random(271407)
    for size in range(15):
        indices = sorted(rng.sample(range(1, circle.size+1), size))
        tags = [circle.character(j) for j in indices]
        answer = moments(circle, tags, 7)
        assert recover(circle, *answer) == indices
    print("Four-position exhaustive and fourteen-position planted checks", tests, 15)


def archive_check():
    """Build the moments from separate factor tags and recover 14 real eliminations."""
    circle = Circle(27)
    end = circle.endpoint(EXPONENT)
    records = FILE.read_bytes()
    assert sha256(records).hexdigest() == DIGEST
    selected = {}
    for i, p in LE.iter_unpack(records):
        if end-circle.size <= i < end:
            selected[i] = p
            if len(selected) == 14:
                break
    assert len(selected) == 14
    tags = []
    modulus = circle.prime
    scale = circle.character(3*pow(2, EXPONENT, modulus))
    for i, p in selected.items():
        assert fmpz(p).is_prime()
        remainder = (1+(2+3*i)*pow(2, EXPONENT, p*modulus)) % (p*modulus)
        cofactor, rem = divmod(remainder, p)
        assert rem == 0
        tags.append(circle.character(p)*circle.character(cofactor)/scale)
    parity, odd = moments(circle, tags, 7)
    decoded = sorted(end-r for r in recover(circle, parity, odd))
    assert decoded == sorted(selected)
    print("Recovered archived composite positions", decoded)


def expanded_probability(ppb):
    """Only credit lists within capacity. Test first 13 if there are 14."""
    p = arb(150)/10**9
    r = p+(1-p)*arb(ppb)/10**9
    miss = (1-p)*(arb(ppb)/10**9)/r
    result = arb(0)
    missed = arb(1)
    for k in range(1, 15):
        if k <= PROOFS:
            missed *= miss
        result += comb(POOL, k)*r**k*(1-r)**(POOL-k)*(1-missed)
    assert result.is_finite()
    return result

def thresholds():
    billion = 10**9
    p = arb(150)/billion

    def row(ppb):
        return envelope(POOL, FIELD_SIZE, p, arb(ppb)/billion, PROOFS)

    for ppb in ("0", "22.60", "22.71", "22.77", "1000"):
        lower, tail, _ = row(ppb)
        print("False passes per billion, win lower and upper", ppb,
              lower.str(13), (lower+tail).str(13))
    assert row("22.60")[0] > arb(1)/2
    assert row("22.71")[0]+row("22.77")[1] < arb(1)/2
    assert row("22.77")[0]+row(4000)[2] < arb(1)/2
    assert PROOFS*p/(p+(1-p)*4000/billion) < arb(1)/2
    assert expanded_probability("992.41") > arb(1)/2 > expanded_probability("992.42")
    for ppb in (0, 500, 750, "992.41", "992.42", 1000):
        print("Expanded word, false passes per billion, win estimate", ppb,
              expanded_probability(ppb).str(13))
    # Perfect removal through X^alpha. The only possible residuals are semiprimes.
    for ppb in ("22.60", "22.71"):
        ratio = (1-p)*arb(ppb)/150
        alpha = 1/(1+ratio.exp())
        print("Rough-number model alpha, bits", alpha.str(13), (332192837*alpha).str(13))


def small_optimum():
    """Enumerate the optimal three guesses for each word under a rational input law."""
    circle = Circle(3)
    n = circle.size
    tags = [binary(circle.character(j)) for j in range(1, n+1)]
    counts = Counter(reduce(xor, subset, 0) for subset in combinations(tags, 2))
    assert len(counts) == comb(n, 2)
    # Each label has 1 prime, 1 false-pass and 6 absent outcomes, all equally weighted.
    # Conditional on support B, any chosen contributor independently has prime chance 1/2.
    guesses = [sum(1 << j for j in subset) for subset in combinations(range(n), 3)]
    wins = [[0]*len(guesses) for _ in range(1 << 6)]
    mass = 0
    for mask in range(1 << n):
        size = mask.bit_count()
        word = reduce(xor, (v for j, v in enumerate(tags) if mask >> j & 1), 0)
        absent = 6**(n-size)
        mass += absent*2**size
        for j, guess in enumerate(guesses):
            missed = size-(guess & mask).bit_count()
            wins[word][j] += absent*(2**size-2**missed)
    assert mass == 8**n
    optimum = sum(map(max, wins))
    lower, extra, _ = envelope(n, 64, arb(1)/8, arb(1)/7, 3)
    assert lower <= arb(optimum)/mass <= lower+extra
    print("Small optimal wins / total, uniform three-guess rate",
          optimum, mass, 1-(7/8)**3)


def split_limits(n, factors):
    """Minimum prime and all smaller proper unitary divisors. Check both definitions."""
    blocks = [p**a for p, a in factors]
    assert prod(blocks) == n
    divisors = [1]
    for d in blocks:
        divisors += [x*d for x in divisors]
    smaller = sorted(d for d in divisors if d > 1 and d*d < n)
    assert len(smaller) == 2**(len(blocks)-1)-1
    assert all(n % d == 0 and gcd(d, n//d) == 1 for d in smaller)
    return min(p for p, _ in factors), smaller


def passes(n, factors):
    """Use one exact root for each rational depth. Evaluate both screens."""
    smallest, divisors = split_limits(n, factors)
    flags = []
    for a, b in DEPTHS:
        cutoff = int((fmpz(n)**a).root(b))
        assert cutoff**b <= n**a < (cutoff+1)**b
        perfect = smallest > cutoff
        parity = sum(d <= cutoff for d in divisors) % 2 == 0
        assert not perfect or parity
        flags.append((perfect, parity))
    return flags


def direct_trial():
    """Compute seven truncated sums without factoring inputs or using prime labels."""
    circle = Circle(5)
    character = [circle.character(i) for i in range(circle.prime)]
    for a, b in ((49, 100), (1, 3)):
        times = Counter()
        stats = Counter()
        for m in range(11, 24, 2):
            for j in range(1, 6):
                end = circle.endpoint(m)+circle.prime*j
                assert 3*end < 1 << m
                first = end-circle.size
                start = process_time()
                bound = 1+((2+3*(end-1)) << m)
                limit = int((fmpz(bound)**a).root(b))
                scale = character[3*pow(2, m, circle.prime) % circle.prime]
                # Every odd positive moment below 33 of the complete circle vanishes.
                # Its zeroth moment contributes 1 in characteristic two.
                tags = (character[d % circle.prime]*character[y % circle.prime]/scale
                        for d, y in proper_splits(m, first, end, limit)
                        if d**b <= (d*y)**a)
                parity, odd = moments(circle, tags, 7)
                answer = recover(circle, 1-parity, odd)
                times["scan_decode"] += process_time()-start
                start = process_time()
                numbers = {r: 1+((2+3*(end-r)) << m) for r in range(1, circle.size+1)}
                hits = {r for r, n in numbers.items() if pow(3, (n-1)//2, n) == n-1}
                times["proth"] += process_time()-start
                expected = []
                for r, n in numbers.items():
                    factors = [(int(p), e) for p, e in fmpz(n).factor()]
                    _, divisors = split_limits(n, factors)
                    if sum(d**b <= n**a for d in divisors) % 2 == 0:
                        expected.append(r)
                assert moments(circle, [character[r] for r in expected], 7) == (1-parity, odd)
                if len(expected) <= 14:
                    assert answer == expected
                assert hits.issubset(expected)
                stats.update(labels=circle.size, primes=len(hits), nonempty=bool(hits),
                             overflow=len(expected)>14, wins=bool(hits.intersection(answer[:PROOFS])))
        print("Direct trial", a, b, stats, "CPU ms", {k: round(t*1000, 3) for k, t in times.items()})

def reduced():
    circle = Circle(5)
    tags = [circle.character(r) for r in range(1, circle.size+1)]
    counters = {depth: [Counter(), Counter()] for depth in DEPTHS}
    labels = primes = intervals = nonempty = 0
    uniform = Counter()
    for m in (55, 57, 59, 61):
        base = circle.endpoint(m)
        for j in range(1, 65):
            end = base+j*circle.prime
            hits = set()
            observed = {depth: [[], []] for depth in DEPTHS}
            for r in range(1, circle.size+1):
                n = 1+((2+3*(end-r)) << m)
                assert 3*end < (1 << m)
                test = pow(3, (n-1)//2, n) == n-1
                assert test == bool(fmpz(n).is_prime())
                factors = [(int(p), a) for p, a in fmpz(n).factor()]
                assert all(fmpz(p).is_prime() for p, _ in factors)
                flags = passes(n, factors)
                assert flags[0] == (test, test)
                labels += 1
                if test:
                    hits.add(r)
                for depth, values in zip(DEPTHS, flags, strict=True):
                    for k, included in enumerate(values):
                        if included:
                            observed[depth][k].append(r)
            intervals += 1
            primes += len(hits)
            nonempty += bool(hits)
            for budget in (3, PROOFS):
                uniform[budget] += 1-comb(circle.size-len(hits), budget)/comb(circle.size, budget)
            for depth, pair in observed.items():
                for positions, counts in zip(pair, counters[depth], strict=True):
                    assert hits.issubset(positions)
                    word = sum((tags[r-1] for r in positions), circle.field.zero())
                    choices = circle.decode(word, m)
                    # decode() uses the first interval. The same r gives the actual offset.
                    queue = [base-i for group in choices for i in group]
                    assert len(queue) <= 3
                    recovered = any(r in hits for r in queue)
                    if len(positions) <= 2:
                        assert recovered == bool(hits)
                    parity, odd = moments(circle, [tags[r-1] for r in positions], 7)
                    assert odd[0] == word
                    expanded = recover(circle, parity, odd)
                    if len(positions) <= 14:
                        assert expanded == positions
                    counts.update(false_passes=len(positions)-len(hits),
                                  overfull=len(positions)>2, successes=recovered,
                                  guaranteed=bool(hits) and len(positions)<=2,
                                  expanded_three=any(r in hits for r in expanded[:3]),
                                  expanded_win=any(r in hits for r in expanded[:PROOFS]),
                                  expanded_overflow=len(positions)>14)
    print("Intervals, labels, primes, nonempty, expected uniform wins",
          intervals, labels, primes, nonempty, uniform)
    print("Depth,", *counters[DEPTHS[0]][0].keys())
    for depth, pair in counters.items():
        print(depth, *(tuple(cnt.values()) for cnt in pair))


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 128
    thresholds()
    small_optimum()
    expanded_control()
    archive_check()
    direct_trial()
    reduced()
