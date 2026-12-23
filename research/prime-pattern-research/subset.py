"""Carry parity, central subset slices and rational shifts in subset.md."""

from collections import Counter
from fractions import Fraction as Q
from math import ceil, comb, exp, factorial, gcd, isqrt, log, log1p, prod
from time import perf_counter

from binary_rank import BASE, composite_witness, prime_certificate, timed
from order_check import matrix_trace
from overlap import MIN_SURVIVORS, RAW, SIEVE, sieve_size
from overlap_check import factor
from primitive import divisors, rotate
from probe import DAYS, HI, LO, M, YEAR, correction, inverse_product
from smooth import row_rank
from structure import primes_through


def euler(n, indices):
    result = 1
    for i in indices:
        result ^= rotate(result, i, n)
    return result


def evaluations(start, indices, n):
    """Products at Boolean weights in increasing binary mask order."""
    values = [start]
    for i in indices:
        values += [v ^ rotate(v, i, n) for v in values]
    return values


def rank_and_collapse():
    counts = Counter()
    for n in range(7, 128, 8):
        powers = [1 << i for i in range(n.bit_length())]
        negatives = [n-i for i in powers]
        fixed = set(range(1, n)) - set(powers) - set(negatives)
        assert len(fixed) == n-1-2*len(powers)
        c = euler(n, fixed)
        odds = sum(1 << j for j in range(1, n, 2))
        rows = []
        for v in evaluations(c, powers, n):
            columns = evaluations(v, negatives, n)
            rows.append(sum(((w & odds).bit_count() % 2) << j for j, w in enumerate(columns)))
            counts["Boolean evaluations"] += len(columns)
        degree = sum(gcd(n, j) == 1 for j in range(n))
        assert row_rank(rows) == (degree if fixed else n)
        counts["rank"] += 1
        if not fixed:
            assert n == 7
            counts["empty fixed set"] += 1
            continue
        r = (1 << n.bit_length()) - n
        folded = 0
        for j in range(-(r//2), r//2+1):
            folded ^= rotate(c, 2*j, n)
        assert folded == euler(n, range(1, n))
        interval = sum((c >> (2*j)) & 1 for j in range((r+1)//2, n//2+1))
        assert interval % 2 == (folded & odds).bit_count() % 2
        counts["all ones"] += 1
    print("two binary sets", dict(counts))


def slice_controls(n, projector, counts):
    """Compare cardinality-by-cardinality DP with the predicted Fourier values."""
    odds = sum(1 << j for j in range(1, n, 2))
    slices = [1] + [0]*(n-1)
    for i in range(1, n):
        for j in range(i, 0, -1):
            slices[j] ^= rotate(slices[j-1], i, n)
    assert slices[n//2] == projector
    strata = {}
    powers = []
    for d in divisors(n):
        support = factor(d, BASE)
        repeated = d // prod(p for p, _ in support)
        strata[d] = sum(1 << i for i in range(n) if gcd(i, d) == repeated)
        if len(support) == 1 and support[0][0] % 4 == 3:
            powers.append(d)
    previous = 0
    for j, state in enumerate(slices):
        predicted = 0
        for d, mask in strata.items():
            if comb(n//d-1, j//d) % 2:
                predicted ^= mask
        assert predicted == state
        bit = (state & odds).bit_count() % 2
        adjacent = (n//2)*comb(n, j)
        adjacent += sum(comb(n//d, j//d) for d in powers if j % d == 0)
        assert (bit ^ previous) == adjacent % 2
        previous = bit
        counts["slices"] += 1


def weight(p):
    power = p*p - 1
    return (power & -power) // 8


def shift_controls():
    counts = Counter()
    for n in range(3, 256, 2):
        projector = euler(n, range(1, n))
        odds = sum(1 << j for j in range(1, n, 2))
        g = [(rotate(projector, j, n) & odds).bit_count() % 2 for j in range(n)]
        for j in range(n):
            assert g[j-1] ^ g[j] == (projector >> j) & 1
            counts["adjacent shifts"] += 1
        support = factor(n, BASE)
        radical = prod(p for p, _ in support)
        roots = divisors(radical)
        order = sum(weight(p) for p, _ in support)
        for s in range(1, 9):
            for a in range(1, 1 << s, 2):
                parity = sum((a*d) >> s for d in roots) % 2
                assert g[(a*n) >> s] ^ g[0] == parity
                counts["dyadic shifts"] += 1
            if len(support) == 1 or s == 1:
                continue
            h = 1 << (s-2)
            values = [g[(pow(5, j, 1 << s)*n) >> s] for j in range(h)]
            assert any(values) == (order <= h)
            if order <= h:
                if 2*order > h:
                    assert any(values[:h//2])
                    counts["first level"] += 1
                for _ in range(h-order):
                    values = [v ^ values[j-1] for j, v in enumerate(values)]
                assert set(values) == {1}
                counts["nonzero panels"] += 1
            else:
                counts["zero panels"] += 1
        if n <= 31:
            slice_controls(n, projector, counts)
    print("shift and subset size controls", dict(counts))


def population():
    totals = Counter()
    cost = Counter()
    primes = primes_through(1024)
    for m in range(6, 11):
        with timed(cost, "generation and TF7"):
            raw = [(k << m)-1 for k in range(2**(m-1)+1, 2**m, 2)]
            initial = [n for n in raw if all(n % p for p in BASE if p <= 7)]
        with timed(cost, "TF97"):
            deep = {n for n in initial if all(n % p for p in BASE if p > 7)}
        with timed(cost, "factors and coefficients"):
            facts = {n: factor(n, primes) for n in initial}
            squarefree = {n for n, rows in facts.items() if all(e == 1 for _, e in rows)}
            local = {n for n in squarefree if all(gcd(n, j) == 1 for j in range(1, 98))}
            assert local == deep & squarefree
        with timed(cost, "labels"):
            positives = {n for n in raw if all(n % i for i in range(2, isqrt(n)+1))}
            assert positives <= local
        for n in initial:
            start = perf_counter()
            witness = composite_witness(n)
            if witness is None:
                a = prime_certificate(n, -1)
            elapsed = perf_counter() - start
            assert (witness is None) == (n in positives)
            cost["test base"] += elapsed
            if n in deep:
                cost["test deep"] += elapsed
            if n in local:
                cost["test local"] += elapsed
            if witness is None:
                with timed(cost, "replay"):
                    assert matrix_trace(a, 1, (n+1)//4, n) == 0
            if len(facts[n]) == 2 and n in squarefree:
                p, q = facts[n][0][0], facts[n][1][0]
                s = weight(p).bit_length()+2
                if s < m:
                    assert weight(p) == weight(q)
                    for j in range(1, s+1):
                        parity = sum(d >> j for d in (1, p, q, n)) % 2
                        assert parity == (j == s)
                    totals["semiprimes"] += 1
                else:
                    totals["precision boundary"] += 1
        totals.update(raw=len(raw), initial=len(initial), squarefree=len(squarefree),
                      local=len(local), deep=len(deep), primes=len(positives))
    print("TF7 population", dict(totals))
    common = cost["generation and TF7"] + cost["replay"]
    for method, extra in (("base", 0), ("deep", cost["TF97"]),
                          ("local", cost["factors and coefficients"])):
        print(method, "seconds through replay", round(common+extra+cost["test "+method], 6))
    print("labels", round(cost["labels"], 6))


def tree():
    count = 160*2*M
    threshold = Q(11, 40)
    mean = Q(comb(12, 6), 2**12) + Q(1, 2**SIEVE-1)
    assert count < 2**36 and 1-Q(2*M, SIEVE*2**SIEVE) > Q(4, 5)
    assert 2*count*(threshold-mean)**2 > 2*M*HI+128
    assert count*(1-3*threshold)/36 > 2*M*HI
    print("balanced tree variables", count, "moment upper", float(mean))


def small_factor_sums():
    """Harmonic bounds for all primes and for the two negative classes of (2/p)."""
    bits = (M-69)//9
    assert M-2-7*bits >= 2*bits+66
    assert sum(Q(27, 2)**j/factorial(j) for j in range(32)) > Q(bits, SIEVE)
    offset = Q(141, 100)/(SIEVE*LO)
    error = Q(3, 2**(SIEVE//2))
    mass = Q(68, 5)
    assert Q(27, 2) + offset + error < mass
    assert sum(Q(11, 10)**j/factorial(j) for j in range(7)) > 3
    derivative = Q(22, 30)*Q(15, 7)/(SIEVE*LO)
    assert derivative < Q(88, 1000)
    assert sum(Q(1, factorial(j)) for j in range(9)) > Q(2718, 1000)
    inv_e = Q(1000, 2718)
    integral = Q(29, 36) + inv_e - inv_e**2/2
    difference = 2*integral + 3/(SIEVE*LO) + 3/(bits*LO) + derivative + error
    negative = Q(804, 100)
    assert (mass+difference)/2 < negative
    harmonic = sum(negative**i * (mass-negative)**j / (factorial(i)*factorial(j))
                   for j in range(4) for i in range(8-2*j))
    gram = 2*(1+Q(1, 2**36))/(bits*LO)
    print("small factor bound", bits, float(harmonic), float(gram*harmonic))
    return gram*harmonic*(1+Q(1, 2**64))


def survival(bits):
    assert 94 <= bits <= 15_000_100
    assert 62*84 + 17*bits + 18*8 + 128 < M-2
    return (1-correction(8, 8))/inverse_product(bits)


def full_block():
    # In a band of length 2^u the prime fraction is at most 6/(u-64)
    # for u>=71. Sum this with the trivial bound on the shorter bands.
    assert 4*(1+Q(1, 2**36))/LO < 6 and M < 2**28
    band_sum = 71 + 6*28*HI
    # For a large prime, its complementary divisor fixes the progression.
    # Up to three extra upper bands have no guaranteed full term.
    scale = 2*(2*(band_sum+3+4)+2)
    assert Q(68, 1000) + Q(5**63, factorial(63)) + Q(1, 2**(2000-62*SIEVE)) < Q(69, 1000)
    assert (2003+4) * Q(6, M-2120) < Q(1, 10_000)
    after_trial = scale*Q(69, 1000) + Q(1, 1000)
    for s, multiplier in ((51, scale), (47, after_trial)):
        bound = RAW*multiplier*s / (8*2**(s-2))
        print("panel precision", s, "block risk", float(bound))
        assert bound < Q(1, 1000)
    outputs = MIN_SURVIVORS * 2**(47-2)
    print("materialized years", float(outputs / (8*320*10**9*86400*YEAR)))
    print("TF26 composite call mean upper", float(RAW*after_trial*47/4))


def bounds():
    sieve_size()
    tree()
    assert (M-1) % 11 == 0 and M % 2 == 0
    square = Q(1, 2**SIEVE) + Q(1, 2**256)
    short = small_factor_sums()
    base = Q(68, 1000) + Q(1, 2**255)
    # Signed shifts normalized by their first term. Repetitions are allowed.
    size = (2*M+3)*sum(comb(4*M+j-1, j) for j in range(7))
    size += (M+65)*M*(2**65+1)
    assert size + SIEVE*2**SIEVE < 3*2**194
    assert 2**2120 + SIEVE*2**SIEVE < 3*2**2119
    assert (M-2) - 2120 - 40 - 5 > 166_094_200
    prior = exp(0.5772156649015329)*SIEVE/(2*M)
    raw_prime = 4*(1+Q(1, 2**36)) / ((M-2-64)*LO)
    for name, remaining, threshold in (
        ("modular indices", survival(2121)-square, 100),
        ("literal positions", survival(196)-square, 10),
        ("five dyadic levels", Q(57, 1000)-square-short, 2),
        ("literal plus dyadic", survival(196)-square-short, 10),
    ):
        gain = 1+(square+short)/remaining if name == "five dyadic levels" else base/remaining
        assert 1 < gain < threshold
        tests = ceil(log(0.5)/log1p(-prior*float(gain)))
        print(name, "survival", float(remaining), "gain cap", float(gain),
              "12-test cap", float(12*raw_prime/remaining), "model trials", tests,
              "years", float((tests+1)*DAYS/YEAR))
    full_block()


if __name__ == "__main__":
    bounds()
    rank_and_collapse()
    shift_controls()
    population()
