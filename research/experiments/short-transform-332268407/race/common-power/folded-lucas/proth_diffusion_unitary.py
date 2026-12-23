"""Unordered coprime splits, exact binary projections and one-word prime locations."""

from array import array
from collections import Counter
from functools import cache
from itertools import combinations_with_replacement
from math import comb, gcd
from random import Random
from statistics import median
from time import process_time

from flint import arb, ctx, fmpz, nmod_poly

from proth_cm58wraplogband import CASES, ELL, divisor_band, power, survivors, table

PAIR_PRIME = 23_300_723
TRIPLE_PRIME = 1_832_029
TRIPLE_SIZE = 6
ORDER = TRIPLE_PRIME**2-1
LOW_MASK = (1 << 22) - 1
HIGH_MASK = (1 << 23) - 1
BITS = {9: 45, 10: 55, 11: 64}


@cache
def coefficients(rounds):
    """Coefficients of the selector polynomial, in ascending order."""
    modulus = 1 << BITS[rounds]
    poly = [1]
    denominator = 1
    for j in range(1, rounds+1):
        root = 1 << j
        poly = [(a-root*b) % modulus for a, b in zip([0]+poly, poly+[0])]
        denominator *= 1-root
    inverse = pow(denominator, -1, modulus)
    return tuple(c*inverse % modulus for c in poly)


def project(readings):
    rounds = len(readings)-1
    return sum(c*x for c, x in zip(coefficients(rounds), readings)) % (1 << BITS[rounds])


def unitary_pairs(pairs):
    return {n: [(a, b) for a, b in row if 1 < a < b and gcd(a, b) == 1]
            for n, row in pairs.items() if n > 1}


def diffuse(splits, weights, rounds):
    """Track only one scalar per round after applying the label weights."""
    mask = (1 << BITS[rounds])-1
    values = dict.fromkeys(splits, 1)
    readings = [sum(weights.values()) & mask]
    for j in range(rounds):
        values = {
            n: (values[n] + (sum(values[a]*values[b] for a, b in row) << j)) & mask
            for n, row in splits.items()
        }
        readings.append(sum(weight*values[n] for n, weight in weights.items()) & mask)
    return readings


def lane(rank):
    assert 1 <= rank <= LOW_MASK+HIGH_MASK
    return rank if rank <= LOW_MASK else (rank-LOW_MASK) << 22


def first_rank(word):
    low = word & LOW_MASK
    if low:
        return low
    return LOW_MASK+(word >> 22) if word else None


def pair_code(rank):
    assert 0 <= rank < PAIR_PRIME
    return rank+(2*PAIR_PRIME-1)*(rank*rank % PAIR_PRIME)


def generator_power(exponent):
    """Raise 1+alpha to a power, with alpha^2=7 over the triple field."""
    p = TRIPLE_PRIME
    a, b = 1, 0
    for bit in bin(exponent % ORDER)[2:]:
        a, b = (a*a+7*b*b) % p, 2*a*b % p
        if bit == "1":
            a, b = (a+7*b) % p, (a+b) % p
    return a, b


@cache
def triple_codes():
    """Construct the complete codebook by two linear passes in the base field."""
    p = TRIPLE_PRIME
    assert pow(7, (p-1)//2, p) == p-1
    assert generator_power(p+1) == (p-6, 0)
    assert all(generator_power(ORDER//int(q)) != (1, 0) for q, _ in fmpz(ORDER).factor())
    logarithm = array("I", [0])*p
    powers = array("I", [0])*(p-1)
    x = 1
    for j in range(p-1):
        logarithm[x] = j
        powers[j] = x
        x = -6*x % p
    codes = array("Q", [0])*p
    a, b = 1, 0
    skipped = 0
    for r in range(p+1):
        if a:
            bucket = powers[(logarithm[b]-logarithm[a]) % (p-1)] if b else 0
            exponent = (r-(p+1)*logarithm[a]) % ORDER
            codes[bucket] = exponent + ORDER*((exponent-bucket) % p)
        else:
            skipped += 1
        a, b = (a+7*b) % p, (a+b) % p
    assert skipped == 1 and codes[0] == 0 and codes.count(0) == 1
    return codes


def encode(bucket, size):
    return pair_code(bucket) if size == 2 else triple_codes()[bucket]


def unpack(word, size):
    """Recover all buckets including multiplicities. Drop zero padding."""
    if size == 2:
        p = PAIR_PRIME
        squares, total = divmod(word, 2*p-1)
        product = (total**2-squares)*pow(2, -1, p) % p
        poly = [product, -total, 1]
    else:
        p = TRIPLE_PRIME
        a, b = generator_power(word)
        total = word % p
        pairs = (a-1)*pow(7, -1, p) % p
        product = (b-total)*pow(7, -1, p) % p
        poly = [-product, pairs, -total, 1]
    roots = nmod_poly(poly, p).roots()
    if sum(int(e) for _, e in roots) != size:
        return None
    result = sorted(int(r) for r, e in roots for _ in range(int(e)) if r)
    if sum(encode(r, size) for r in result) != word:
        return None
    return result


def controls():
    assert fmpz(PAIR_PRIME).is_prime() and fmpz(TRIPLE_PRIME).is_prime()
    assert (2*PAIR_PRIME-1)**2 <= 1 << 55
    assert 3*(TRIPLE_PRIME*ORDER-1) < 1 << 64
    start = process_time()
    codes = triple_codes()
    initial = TRIPLE_SIZE*sum(codes) % (1 << 64)
    assert initial == 7_634_203_544_488_124_868
    print("Triple codes, CPU seconds, initial reading", len(codes), process_time()-start, initial)
    for rounds, bits in BITS.items():
        for omega in range(1, 65):
            powers = [pow(2, j*(omega-1), 1 << bits) for j in range(rounds+1)]
            assert project(powers) == int(omega == 1)
    print("55-bit coefficients", coefficients(10))
    # The rows include repeated powers and up to four different prime factors.
    for n in (5, 25, 65, 833, 10_241, 5*7*11*13):
        divisors = {a for a in range(1, n+1) if n % a == 0}
        splits = unitary_pairs(table({0: divisors}))
        paths = diffuse(splits, {n: 1}, 10)
        roots = [x for x in range(1, n//2+1) if x*x % n == 1]
        assert paths == [len(roots)**j for j in range(11)]
        assert project(paths) == int(len(fmpz(n).factor()) == 1)
    # A large multiplicity stress, beyond the small progression examples.
    for omega in (11, 12, 13, 15, 23, 31):
        for rounds, bits in BITS.items():
            # Count coprime splits by choosing how many entire prime powers go left.
            counts = [1]*(omega+1)
            observed = [1]
            for j in range(rounds):
                new = counts.copy()
                for r in range(2, omega+1):
                    internal = sum(comb(r, h)*counts[h]*counts[r-h] for h in range(1, r))
                    new[r] = (counts[r]+((internal//2) << j)) % (1 << bits)
                counts = new
                observed.append(counts[-1])
            assert project(observed) == 0
    rng = Random(332_192_807)
    for capacity, prime in ((2, PAIR_PRIME), (3, TRIPLE_PRIME)):
        total = 0
        for k in range(capacity+1):
            edges = [1, 2, prime//2, prime-2, prime-1]
            cases = list(combinations_with_replacement(edges, k))
            if k:
                cases.extend(sorted(rng.randrange(1, prime) for _ in range(k)) for _ in range(2048))
            for ranks in cases:
                word = sum(encode(r, capacity) for r in ranks)
                assert unpack(word, capacity) == list(ranks)
                total += 1
        print("Planted words, capacity and count", capacity, total)
    for _ in range(2048):
        low = rng.randrange(1, LOW_MASK+1)
        high = [LOW_MASK+rng.randrange(1, HIGH_MASK+1) for _ in range(rng.randrange(1, 12))]
        assert first_rank((lane(low)+sum(map(lane, high))) % (1 << 45)) == low
        assert first_rank(lane(high[0])) == high[0]


def replay():
    labels = hits = errors = 0
    windows = Counter()
    for m, width in CASES:
        live = survivors(m, width)
        groups, _ = divisor_band(m, width, live)
        splits = unitary_pairs(table(groups))
        names = list(live.values())
        primes = {n for n in names if pow(3, (n-1)//2, n) == n-1}
        assert primes == {n for n in names if fmpz(n).is_prime()}
        labels += len(names)
        hits += len(primes)
        # Deliberately remove balanced splits before all rounds.
        largest = max(names)
        clipped = {n: [(a, b) for a, b in row if a**3 <= largest]
                   for n, row in splits.items()}
        for n in names:
            assert project(diffuse(splits, {n: 1}, 9)) == int(n in primes)
            false_pass = project(diffuse(clipped, {n: 1}, 9))
            errors += int(false_pass == 1 and n not in primes)
        for rounds, size in ((9, 2), (10, 2), (11, 3)):
            bucket_size = TRIPLE_SIZE if rounds == 11 else 1
            for start in range(len(names)):
                part = names[start:start+1+start%size]
                if rounds == 9:
                    # Cross the boundary between the two rank fields.
                    given = [LOW_MASK+j for j in range(len(part))]
                    weights = {n: lane(r) for n, r in zip(part, given)}
                    truth = [r for n, r in zip(part, given) if n in primes]
                    word = project(diffuse(splits, weights, rounds))
                    assert first_rank(word) == (min(truth) if truth else None)
                else:
                    buckets = [(start+j)//bucket_size+1 for j in range(len(part))]
                    weights = {n: encode(b, size) for n, b in zip(part, buckets)}
                    truth = [b for n, b in zip(part, buckets) if n in primes]
                    word = project(diffuse(splits, weights, rounds))
                    assert unpack(word, size) == truth
                windows[rounds, len(truth)] += 1
    assert (labels, hits, errors) == (323, 189, 105)
    print("Survivors, primes, balanced-split false passes", labels, hits, errors)
    print("Decoded (rounds, number of primes) windows", sorted(windows.items()))


def benchmark():
    trials = []
    for _ in range(5):
        timings = [0.0]*5
        for m, width in CASES:
            live = survivors(m, width)
            names = list(live.values())
            weights = {n: pair_code(r) for r, n in enumerate(names, 1)}
            start = process_time()
            groups, parity = divisor_band(m, width, live)
            pairs = table(groups)
            indexed = process_time()
            splits = unitary_pairs(pairs)
            word = project(diffuse(splits, weights, 10))
            projected = process_time()
            previous = power(pairs)
            old = process_time()
            direct = [n for n in names if pow(3, (n-1)//2, n) == n-1]
            end = process_time()
            assert word == sum(weights[n] for n in direct) % (1 << 55)
            assert direct == [n for n in names if previous[n] == ELL]
            assert direct == [n for i, n in live.items() if parity[i]]
            for j, value in enumerate((indexed-start, projected-indexed, old-projected,
                                       end-old, projected-start)):
                timings[j] += 1000*value
        trials.append(timings)
    print("Median CPU ms, index, new, previous, Proth, index+new",
          *(round(median(t), 5) for t in zip(*trials)))


def exact_count_term(clean, total, t):
    """Prior 31-bit model, allowing joint bounds only through order thirteen."""
    lo, hi = arb(165)/10**9, arb(167)/10**9
    other = total-t
    last = 9 if t == 3 else 11
    loss = sum(comb(other, j)*hi**j*comb(t+j, 2)/((1 << 31)-t-j-1)
               for j in range(0, last+1, 2))
    chance = (1-hi)**other-comb(other, last+1)*hi**(last+1)-loss
    return comb(clean, t)*lo**t*chance


def model():
    def term(n, t):
        return exact_count_term(n-1057, n, t)
    lanes = term(LOW_MASK, 1)+exact_count_term(HIGH_MASK-1057, LOW_MASK+HIGH_MASK, 1)
    pair = sum(term(8_500_000, t) for t in (1, 2))
    triple = sum(term(TRIPLE_SIZE*(TRIPLE_PRIME-1), t) for t in (1, 2, 3))
    print("Conditional floors for lanes, pairs, triples", *(x.str(15) for x in (lanes, pair, triple)))
    assert min(lanes, pair, triple) > arb("0.5")
    print("31-bit input counts", LOW_MASK+HIGH_MASK, 8_500_000, TRIPLE_SIZE*(TRIPLE_PRIME-1))


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 128
    controls()
    replay()
    benchmark()
    model()
