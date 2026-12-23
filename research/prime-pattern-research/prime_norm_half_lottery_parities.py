"""Actual signed folds, screened XOR rankings and repeated-diagonal controls."""

from collections import Counter
from fractions import Fraction
from math import comb, gcd, isqrt, prod
from random import Random
from time import process_time_ns

from flint import arb, fmpz

from prime_norm_half_lottery_anchors import unary
from prime_norm_half_lottery_inert import bit, indices, packed
from prime_norm_half_lottery_lines import interval, second
from prime_norm_half_lottery_orbits import sites
from prime_norm_half_lottery_relabel import binary_rank
from prime_norm_half_lottery_tails import folded_product
from structure import primes_through


PANELS = {
    "coprime": (5, 7, 11, 13, 17),
    "nested": (2, 4, 8, 16, 32),
    "overlap": (6, 10, 15, 21, 35),
    "repeat": (5, 5, 7, 10, 14),
    "even": (5, 7, 11, 13),
}
WHEEL = 5*7*11


def first(u):
    return u*(3*u-1)//2


def complete_runs():
    checks = Counter()
    for q in range(1, 129):
        odd = q//(q & -q)
        m = odd
        while m % 3 == 0:
            m //= 3
        for start in (-17, 0, 31):
            left = packed(first(u) % q for u in range(start, start+q*(1+int(q % 2 == 0))))
            right = packed(second(t) % q for t in range(start, start+q))
            assert right == packed(x for x in range(q) if (32*x+9) % odd == 0)
            expected = 0 if q % 2 == 0 else packed(x for x in range(q) if (24*x+1) % m == 0)
            assert left == expected
            checks["full runs"] += 2
            folded = folded_product(indices(left), indices(right), q)
            assert all((96*s+31) % m == 0 for s in indices(folded))
            checks["full products"] += 1
    print("complete", dict(checks))


def reduction(terms, periods, scale):
    annihilator = 1
    for q in periods:
        annihilator ^= annihilator << (scale*q)
    length = len(terms)
    assert annihilator.bit_length() == 1+scale*sum(periods) <= length
    remainder = (1 << length)-1
    while remainder.bit_length() >= annihilator.bit_length():
        remainder ^= annihilator << (remainder.bit_length()-annihilator.bit_length())
    return [terms[j] for j in indices(remainder)]


def masked_runs():
    checks = Counter()
    for scale in (2, 4, 8):
        limit = 3473393*scale**2//4-1
        left = [first(u) for u in reversed(interval(3, -1, -2*limit))]
        right = [second(t) for t in reversed(interval(8, 3, -limit))]
        for periods in [*PANELS.values(), (64*scale,), tuple(range(1, 16))]:
            assert sum(periods) <= 64*scale
            xs = reduction(left, periods, 2)
            ys = reduction(right, periods, 1)
            assert all(2*x > limit for x in xs+ys)
            assert 0 in left and 0 in right and 0 not in xs+ys
            for q in periods:
                for old, new in ((left, xs), (right, ys)):
                    original = packed(x % q for x in old)
                    assert original == packed(x % q for x in new)
                    checks["naive cuts differ"] += original != packed(x % q for x in old[:len(new)])
                    checks["unary equalities"] += 1
                assert folded_product(xs, ys, q) == folded_product(left, right, q)
                checks["identical tables"] += 1
    print("masked", dict(checks))


def prime_flags(limit):
    """Eratosthenes directly in 96x+31, including the small primes themselves."""
    flags = bytearray([1])*(limit+1)
    for p in primes_through(isqrt(96*limit+31))[2:]:
        start = -31*pow(96, -1, p) % p
        if 96*start+31 == p:
            start += p
        if start <= limit:
            flags[start::p] = bytes((limit-start)//p+1)
    assert all(flag == fmpz(96*x+31).is_prime() for x, flag in enumerate(flags))
    return flags


def column(x, periods):
    word = 0
    for q in periods:
        word = (word << q) | (1 << (x % q))
    return word


def remainder(word, pivots):
    while word:
        index = word.bit_length()-1
        if index not in pivots:
            break
        word ^= pivots[index]
    return word


def span(limit, counts, flags, periods, pool):
    wheel = WHEEL*prod(periods)
    mark_basis, prime_basis = {}, {}
    for x in range((7*limit+7)//8):
        if counts[x] % 2 == 0 or gcd(96*x+31, wheel) > 1:
            continue
        word = column(x, periods)
        for basis in (mark_basis, prime_basis) if flags[x] else (mark_basis,):
            tail = remainder(word, basis)
            if tail:
                basis[tail.bit_length()-1] = tail
    late = [column(x, periods) for x in pool if gcd(96*x+31, wheel) == 1]
    ranks = [len(basis) for basis in (mark_basis, prime_basis)]
    misses = [sum(bool(remainder(word, basis)) for word in late)
              for basis in (mark_basis, prime_basis)]
    assert binary_rank(late) <= ranks[0]+misses[0]
    return (*ranks, *misses, len(late))


def ranking(scores, labels):
    """Prime yield at fixed budget with expectation over uniform cutoff ties."""
    n = len(labels)
    k = n//8
    cutoff = sorted(scores, reverse=True)[k-1]
    higher = sum(s > cutoff for s in scores)
    ties = sum(s == cutoff for s in scores)
    fraction = Fraction(k-higher, ties)
    good = sum(y for s, y in zip(scores, labels) if s > cutoff)
    good += fraction*sum(y for s, y in zip(scores, labels) if s == cutoff)
    recall = good/sum(labels)
    return tuple(round(float(x), 6) for x in (good, recall, recall*n/k, sum(labels)-good))


def controls(scores, labels, rng):
    n = len(labels)
    selector = packed(i for i, s in enumerate(scores) if s)
    total = selector.bit_count()
    assert total >= n//8
    truth = packed(i for i, y in enumerate(labels) if y)
    observed = (truth & selector).bit_count()
    shifts = []
    for _ in range(1, n):
        truth = (truth >> 1) | ((truth & 1) << (n-1))
        shifts.append((truth & selector).bit_count())
    shuffled = list(labels)
    random_counts = []
    for _ in range(511):
        rng.shuffle(shuffled)
        random_counts.append(sum(s*y for s, y in zip(scores, shuffled)))
    for name, null in (("shuffled", random_counts), ("cyclic", shifts)):
        null.sort()
        edge = len(null)//40
        factor = n/(total*sum(labels))
        print(name, "central 95%", round(null[edge]*factor, 6), round(null[-edge-1]*factor, 6),
              "at least observed", sum(x >= observed for x in null), "of", len(null))


def alias_checks(pool, counts, flags, words, periods):
    """Count surviving odd columns before XOR and check the divisibility witnesses."""
    effective = sorted(q for q, k in Counter(periods).items() if k % 2)
    wheel = prod(primes_through(max(periods)))
    stats = Counter()
    # Build whole turn sets in byte arrays so long empty prefixes are inexpensive.
    masks = {}
    for q in effective:
        rows = [bytearray((len(counts)+7)//8) for _ in range(q)]
        for x, count in enumerate(counts):
            if count % 2:
                rows[x % q][x//8] |= 1 << (x % 8)
        for residue, row in enumerate(rows):
            masks[q, residue] = int.from_bytes(row, 'little')
    for s in pool:
        aliases = 0
        replies = 0
        for q in periods:
            answer = bit(words[q], s % q)
            replies ^= answer
            if q in effective:
                aliases ^= masks[q, s % q]
        assert bit(aliases, s) == len(periods) % 2 * (counts[s] % 2)
        assert aliases.bit_count() % 2 == replies
        off = aliases.bit_count()-bit(aliases, s)
        stats["off-target terms"] += off
        stats["nonempty"] += int(off > 0)
        stats["even nonempty"] += int(off > 0 and off % 2 == 0)
        stats["right"] += replies == counts[s] % 2
        if not flags[s]:
            continue
        for q in effective:
            upper = (s-1)//2
            start = upper-(upper-s) % q
            for x in range(start, (s+3)//4-1, -q):
                if not flags[x]:
                    continue
                assert 4*(96*x+31) > 96*s+31 >= 2*(96*x+31)
                if gcd((s-x)//q, wheel) == 1:
                    assert all(((s-x) % r == 0) == (q % r == 0) for r in effective)
                    stats["witnesses"] += 1
                    break
            stats["witness tasks"] += 1
    return tuple(stats[key] for key in ("off-target terms", "nonempty", "even nonempty",
                                        "right", "witnesses", "witness tasks"))


def panel(limit, rng):
    start = process_time_ns()
    xs, ys = unary(limit)
    counts = [0]*(2*limit+1)
    for x in xs:
        for y in ys:
            counts[x+y] += 1
    flags = prime_flags(limit)
    pool = [x for x in range((7*limit+7)//8, limit+1) if gcd(96*x+31, WHEEL) == 1]
    labels = [flags[x] for x in pool]
    assert all(counts[x] == sum(1 for _ in sites(x)) for x in pool)
    assert all(counts[x] == 1 for x in range(limit+1) if flags[x])
    print("limit, candidates, budget, primes, composite marks", limit, len(pool), len(pool)//8,
          sum(labels), sum(counts[x] % 2 for x in pool)-sum(labels))
    prepared = process_time_ns()
    deeper = [p for p in primes_through(97) if p > 11]
    sieve = [int(all((96*x+31) % p for p in deeper)) for x in pool]
    sieved = process_time_ns()
    print("random", ranking([0]*len(pool), labels), "sieve", ranking(sieve, labels))
    words = {}
    fold_start = process_time_ns()
    words = {q: folded_product(xs, ys, q) for q in set().union(*PANELS.values())}
    folded = process_time_ns()
    for q in words:
        assert words[q] == packed(r for r in range(q) if sum(counts[r::q]) % 2)
    # A period above the clip gives every late column its own unused coordinate.
    assert all(0 <= s < limit+1 for s in pool)
    assert all(x < min(pool) for x in range((7*limit+7)//8))
    print("oversize misses", sum(gcd(96*x+31, limit+1) == 1 for x in pool))
    for name, periods in PANELS.items():
        votes = [sum(bit(words[q], s % q) for q in periods) for s in pool]
        single = [bit(words[max(periods)], s % max(periods)) for s in pool]
        parity = [v % 2 for v in votes]
        assert all((v+2*y) % 2 == z and (v+y) % 2 == z ^ y
                   for v, y, z in zip(votes, single, parity))
        assert folded_product(xs, ys, max(periods)) ^ words[max(periods)] == 0
        print(name, "xor", ranking(parity, labels), "vote/single",
              ranking(votes, labels), ranking(single, labels),
              "span", span(limit, counts, flags, periods, pool),
              "aliases", alias_checks(pool, counts, flags, words, periods))
        if name == "coprime":
            controls(parity, labels, rng)
    print("CPU ms, labeling and checks, sieve, tables, audits",
          *(round(t/1e6, 3) for t in (prepared-start, sieved-prepared, folded-fold_start,
                                      process_time_ns()-folded)))


def diagonal():
    step, center = 96, 31
    primes = (5, 7, 11, 13, 17, 19, 23, 29)
    wheel = 37
    modulus = wheel*prod(p*p for p in primes)
    offset = 2*modulus
    while not fmpz(center+step*offset).is_prime():
        offset += 1
    label = center+step*offset
    words = [b for b in range(256) if b.bit_count() == 4
             and sum(i for i in range(8) if bit(b, i)) % 8 == 0]
    shifts = []
    for b in words:
        u = 0
        for j, p in enumerate(primes):
            other = modulus//(p*p)
            u += bit(b, j)*(label-p)*other*pow(step*other, -1, p*p)
        shifts.append(u % modulus)
    rows = []
    for b, u in zip(words, shifts):
        row = 0
        for i, (c, v) in enumerate(zip(words, shifts)):
            value = label+step*(v-u)
            assert 0 < value and value % wheel == label % wheel
            if b != c:
                forced = [p for j, p in enumerate(primes) if bit(b, j) and not bit(c, j)]
                assert len(forced) >= 2 and all(value % (p*p) == p for p in forced)
            row |= int(fmpz(value).is_prime()) << i
        rows.append(row)
    assert binary_rank(rows) == len(words) > 1
    print("prime diagonal", label, "rank", len(rows), "crosses", len(rows)*(len(rows)-1))


def support_check():
    matrices = 0
    equality = 0
    for n in range(1, 5):
        for pattern in range(1 << (n*(n-1))):
            rows = []
            for i in range(n):
                word = (pattern >> (i*(n-1))) & ((1 << (n-1))-1)
                below = word & ((1 << i)-1)
                rows.append(below | (1 << i) | ((word-below) << 1))
            price = binary_rank(rows)*sum(row.bit_count() for row in rows)
            assert price >= n*n
            equality += price == n*n
            matrices += 1
    print("unit-diagonal matrices, tight", matrices, equality)


def constants():
    log_x = 64*arb(2).log()
    lower = arb(".75")/(arb("1.782")*log_x*(1+1/(2*log_x**2)))
    assert lower > arb(".00948") and -lower.log() < arb("4.66")
    tail = (arb(1).exp()*arb("4.66")/32)**32
    assert tail < arb(2)**-42 and 2**7*(lower-tail) > arb("1.2")
    assert 96*401408 > 2**25 and 332192808*arb(2).log() < 2**28
    assert 31*64+71 == 2055
    assert 332192806-2-28-69 == 332192707
    assert 1985+30+332192808//2 < 332192699
    assert 31*pow(223, -1, 192) % 192 == 1 and 223 % 384 != 31
    initial_bits = 22889252+71
    prime_bits = 50000000
    length_bits = 110000000
    prime_count = prime_bits-initial_bits-29
    assert prime_count > prime_bits//2+70
    assert prime_bits+2*(initial_bits+length_bits+1) < 332192781
    alias_bits = prime_count+length_bits-67
    print("clean density, tail, lower composite exponent", float(lower), float(tail), alias_bits)
    top = 2**29
    third = top//3
    availability = (top-30-isqrt(top)*29-2*third-30)//29-33000000//28
    assert availability > 3200000
    j = 2**21
    assert comb(j, 5) > j*2**77
    distortion = max(Fraction(2**(29*d), comb(j, d)) for d in range(2, 6))
    assert distortion < 2**47
    assert 166096762-33000000-58*j == 11461946
    print("auxiliary prime supply, max multiplicity", availability, float(distortion))
    for bits, axes in ((221461780, 3200000), (166096762, 2250000)):
        log_mod = 33000000+58*axes
        assert bits-log_mod > 1000000
        rank_bits = axes-2*axes.bit_length()
        depth = (rank_bits-2)//67
        assert axes*(axes+1) < 2**(axes-rank_bits)
        assert rank_bits >= 67*depth+2
        print("anchor bits, axes, lcm, slack, rank bits, tree depth",
              bits, axes, log_mod, bits-log_mod, rank_bits, depth)


if __name__ == "__main__":
    constants()
    complete_runs()
    masked_runs()
    diagonal()
    support_check()
    random = Random(198)
    for clip in (8191, 16381, 32749, 65521):
        panel(clip, random)

