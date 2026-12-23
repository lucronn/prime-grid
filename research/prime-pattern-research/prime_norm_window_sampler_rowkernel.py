"""Two prime proposals from independently reproducible, adaptive grid scores."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, factorial

from flint import arb, ctx

from prime_norm_prefix import H
from prime_norm_window_sampler_bulk import START_BITS
from prime_norm_window_sampler_cubic import pi
from prime_norm_window_sampler_occupancy import V_MIN, interval
from prime_norm_window_sampler_rails import pair_limits
from prime_norm_window_sampler_rowclock import ROWS, WIDTH

N = ROWS * WIDTH
TWO = arb(2)
EARLY = 22
DEPTH = 35
WINDOW = 100_000
# Local sites per score, shared sites, order, log-product cutoff.
PLANS = (
    (25, 0, 16_550, 15_385_000),
    (25, 90_000, 15_000, 15_360_000),
    (25, 260_000, 12_000, 15_350_000),
    (49, 0, 9_200, 15_320_000),
    (64, 0, 7_200, 15_300_000),
    (0, 1_048_576, 0, 15_180_000),
)


def transfer(n, k, level, bits):
    """Count stopped adaptive records, including the first crossing prime."""
    ln2 = TWO.log()
    a, z = EARLY * ln2, DEPTH * ln2
    cutoff = 2**EARLY
    assert n < cutoff
    reciprocal = ((z + 1/(2*z)) / (a - 1/(2*a))).log()
    mean = n * (1 + TWO**-EARLY) * (DEPTH - EARLY + 2*DEPTH/(2*a*a - 1))
    assert level > mean
    tail = (level * (level/mean).log() - level + mean) / (DEPTH * ln2)
    factor = arb(cutoff + 1) / (cutoff - n)
    log_cost = 3*level + DEPTH + (1 + 2*factor)*n*reciprocal/ln2
    margin = START_BITS - H//2 - 30 - bits - WINDOW - 14 - log_cost
    assert tail > 2*k + 500 and margin > 2*k + 10_000
    assert 113_000_000 + bits + WINDOW + 3*level + DEPTH < H - 34
    print("sites, tail bits and endpoint bits left after 2k", n,
          float(tail - 2*k), float(margin - 2*k))
    if k == PLANS[0][2]:
        # Independent unconditional upper square, using the same record cutoff.
        sieve = 84_000_000
        gap = START_BITS - bits - WINDOW - 14 - 3*level - DEPTH - 2*sieve
        assert gap > 2*k + 5_000
        return arb.const_euler().exp() * (z + 1/(2*z)) / (sieve * ln2)


def inverse_norms(size, alpha, order):
    """Inverses of the exact squared Hahn norms, with Q_j(0) = 1."""
    value = arb(1) / comb(size + alpha + 1, alpha + 1)
    yield value
    for j in range(order):
        value *= (size - j) * (2*j + alpha + 3) * (j + alpha + 1)**2
        value /= (size + j + alpha + 2) * (2*j + alpha + 1) * (j + 1)**2
        yield value


def rank_mass(order):
    masses = []
    for alpha in (0, 1):
        size = N - 1 - alpha
        kernel = sum(inverse_norms(size, alpha, order))
        assert 0 < kernel < 1
        masses.append(1/kernel)
    return sum(masses)


def uniform_pair(theta_low):
    """Lower bound as a multiple of twice the same unknown prime density."""
    core = (ROWS - 6) * (WIDTH - 6)
    low, _ = interval(DEPTH)
    assert low > arb(".56")
    # Within a row a public prime sees different roots at distinct sites.
    assert WIDTH < 2**20
    assert TWO**(200*(DEPTH + 1) + 1 - START_BITS) + arb(2)**200/factorial(200) < TWO**-352
    assert -2*low.log() < 2
    walk = arb("1.849e-10")
    inflation = (1 + walk)/(1 - walk)
    guard = ROWS * (1 + 2*ROWS) * TWO**-64
    p_high = 1 / (arb(V_MIN)*(H - 34)*TWO.log()) + TWO**-150
    _, pair_high = pair_limits(False, p_high, arb(1))
    mean = core * low
    variance = N * inflation * (arb(1)/4 + WIDTH*TWO**-350)
    prime_second = (N*p_high)**2 + N*inflation*(p_high + (WIDTH - 1)*pair_high)
    tiny = TWO**-100
    lost = (N*guard + tiny/theta_low) / mean
    extra = (variance + (prime_second + tiny)/theta_low) / mean**2
    relative = (1 - lost)**2 / (1 + extra) - tiny/(2*theta_low)
    print("mean floor, survival variance, prime second moment, uniform ratio",
          *map(float, (mean, variance, prime_second, relative)))
    assert relative > arb(".9999995")
    return relative


def physical():
    assert N == 25_165_824 < 2**25 and ROWS < 2**14
    bits = sum(g * (pi(2**g) - pi(2**(g-1))) for g in range(21, EARLY + 1))
    assert bits == 4_632_698
    ln_y = 3*TWO.log() + 209_590_327*arb(3).log()
    assert 3 + 110_730_949 + 2**21 + START_BITS + 60 < ln_y/TWO.log() - 364_000
    z = DEPTH*TWO.log()
    low = arb.const_euler().exp()*(z - 1/(2*z))/ln_y
    high = arb.const_euler().exp()*(z + 1/(2*z))/ln_y
    print("surviving-site density bounds", float(low), float(high))
    uniform = uniform_pair(low)
    tiny = TWO**-100
    for sites, shared, k, level in PLANS:
        n = (2*k + 2)*sites + shared + 1
        upper = transfer(n, k, level, bits)
        # A single shared tree can give the two choices directly.
        mass = rank_mass(k) if sites else arb(2)
        cap = high*mass + tiny
        ratio = (mass + tiny/low) / (2*uniform)
        print("sites/score, shared, k, total mass, success cap, relative cap",
              sites, shared, k, *map(float, (mass, cap, ratio)))
        if upper is not None:
            unconditional = upper*mass + tiny
            print("unconditional cap", float(unconditional))
            assert unconditional < arb("1.486e-6")
            assert ratio < arb("1.000122") and cap < arb("3.757e-7")
        if not sites:
            assert N == 24*shared
            assert cap*24 < arb("9.02e-6")


def hahn(size, alpha, j, x):
    """Average the signed statistic over literal subsets, without replacement."""
    total = F(0)
    for sample in combinations(range(size), j):
        hits = sum(i < x for i in sample)
        total += F((-1)**hits * comb(j, hits), comb(alpha + hits, hits))
    return total / comb(size, j)


def exact_rank_checks():
    inner_products = ranks = 0
    for population in range(3, 13):
        order = population - 2
        kernels = {}
        for alpha in (0, 1):
            size = population - 1 - alpha
            weights = [comb(x + alpha, alpha) for x in range(size + 1)]
            basis = []
            total = F(0)
            mixture = [F(0)] * (size + 1)
            for j, inverse in enumerate(inverse_norms(size, alpha, order)):
                values = [hahn(size, alpha, j, x) for x in range(size + 1)]
                assert values[0] == 1
                basis.append(values)
                norm = F(factorial(size+j+alpha+1)*factorial(size-j),
                         (2*j+alpha+1)*factorial(size)**2*comb(j+alpha, j)**2)
                assert inverse.overlaps(arb(norm.denominator)/norm.numerator)
                for i, row in enumerate(basis):
                    dot = sum(w*v*u for w, v, u in zip(weights, values, row))
                    assert dot == (norm if i == j else 0)
                    inner_products += 1
                total += 1/norm
                mixture = [u + v/norm for u, v in zip(mixture, values)]
                kernels[alpha, j] = ([v/total for v in mixture], 1/total)
        for k in range(order + 1):
            first, a = kernels[0, k]
            second, b = kernels[1, k]
            weights = [first[0]**2]
            for rank in range(1, population):
                weights.append(first[rank]**2 + rank*second[rank-1]**2)
            assert sum(weights) == a + b
            assert all(v >= int(rank < 2) for rank, v in enumerate(weights))
            ranks += population
    print("exact inner products and rank inequalities", inner_products, ranks)


def path(word, target, ordinal):
    """Revisit earlier primes and roots, abort immediately after a crossing."""
    seen = [[] for _ in word]
    known = {}
    code = {}
    replies = []
    cost = 0
    for step in range(15):
        index = (step + sum(replies)) % len(word)
        p = (5, 7, 11)[index]
        root = (step*step + 3*sum(replies) + 1) % p
        if root == target[index]:
            hit = False
        elif index in known:
            hit = known[index] == root
        else:
            if root not in seen[index]:
                seen[index].append(root)
            rank = seen[index].index(root)
            hit = word[index] == (rank if ordinal else root)
            if hit:
                known[index] = root
                code[index] = rank
                cost += p.bit_length()
        replies.append(hit)
        if cost > 5:
            break
    return tuple(replies), tuple(sorted(code.items())), cost > 5


def exact_path_checks():
    for target in ((None, None, None), (2, 3, 4)):
        choices = [[x for x in range(p) if x != t]
                   for p, t in zip((5, 7, 11), target)]
        direct = Counter(path(word, target, False) for word in product(*choices))
        ranks = [range(len(options)) for options in choices]
        assert direct == Counter(path(word, target, True) for word in product(*ranks))
        assert len({code for _, code, _ in direct}) == len(direct)
        crossed = sum(flag for _, _, flag in direct)
        assert 0 < crossed < len(direct)
        print("adaptive records and crossing records", len(direct), crossed)


if __name__ == "__main__":
    with ctx.workprec(192):
        physical()
        exact_rank_checks()
    exact_path_checks()
