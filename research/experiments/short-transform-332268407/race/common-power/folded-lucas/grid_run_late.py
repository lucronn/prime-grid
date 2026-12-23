"""Joint exponents and obstructions on the fourfold Proth layers."""

from collections import Counter
from itertools import combinations
from math import gcd, lcm, prod
from statistics import median
from time import process_time

from flint import ctx, fmpz, nmod_mat
import numpy as np

from grid_divisor_runs import CAP, layer, read_table
from grid_proth_windows import exclusions
from proth_binary_interval import COUNT, LIMIT, POWER, offset
from proth_interval_nodes import interval


LAYERS = 32
WIDTH = 332_192_904
FIBER = 68_939_749


def selectors(y):
    """Clear the denominators of all 32 Lagrange functions simultaneously."""
    products = [1]
    large = set()
    for d in range(1, LAYERS):
        value = 4**d-1
        factors = fmpz(value).factor()
        assert all(p.is_prime() for p, _ in factors)
        assert prod(int(p)**k for p, k in factors) == value
        large.update(int(p) for p, _ in factors if p > LIMIT)
        products.append(products[-1]*value)
    assert large == {715_827_883, 2_147_483_647}
    for p in sorted(large):
        a = int((-y) % p)
        print("Large denominator prime and first offset", p, a)
        for _ in range(LAYERS):
            assert a > LIMIT or a % 6 != 5
            a = 4*a % p
    denominator = products[-1]
    assert denominator.bit_length() == 992
    weights = []
    for t in range(LAYERS):
        right = LAYERS-1-t
        coefficient, rem = divmod(denominator, products[t]*products[right])
        assert rem == 0
        weights.append((-1)**right * coefficient * 4**(t*(t+1)//2))
    return denominator, weights


def interpolation(denominator, weights):
    """Compare a full joint Proth exponent against all individual powers."""
    tested = primes = grids = 0
    common = lcm(*(i for i in range(1, 72, 2) if i % 3))**2
    m = common.bit_length() | 1
    for a in range(5, 72, 6):
        w = (common//a) << m
        moduli = [1+(w << (2*t)) for t in range(LAYERS)]
        modulus = prod(moduli)
        if gcd(modulus, denominator) != 1:
            continue
        grids += 1
        inverse = pow(denominator, -1, modulus)
        seed, root = 0, 3
        for t, n in enumerate(moduli):
            projector = weights[t]*(modulus//n)*inverse % modulus
            assert projector % n == 1 and projector % (modulus//n) == 0
            seed = (seed + projector*root) % modulus
            if t+1 < LAYERS:
                root = pow(root, 4, modulus)
        joint = pow(seed, w//2, modulus)
        for n in moduli:
            direct = pow(3, (n-1)//2, n)
            assert joint % n == direct
            prime = bool(fmpz(n).is_prime())
            assert (direct == n-1) == prime
            primes += prime
            tested += 1
    assert (grids, tested, primes) == (4, 128, 3)
    print("Joint grids, individual decisions and primes", grids, tested, primes)


def pair_timings():
    """Rotate two single powers, the linear seed and one synchronized product."""
    for m, repeats in ((257, 15), (1025, 9), (4097, 6)):
        n = (fmpz(5) << m) + 1
        other = 4*n-3
        exponent = (n-1)//2
        modulus = n*other
        seed = 3+104*n
        assert seed % n == 3 and seed % other == 81

        def separate():
            return pow(fmpz(3), exponent, n), pow(fmpz(3), 4*exponent, other)

        def shifted():
            value = pow(seed, exponent, modulus)
            return value % n, value % other

        def synchronized():
            value = pow(fmpz(3), exponent, modulus)
            return value % n, pow(value, 4, other)

        expected = separate()
        methods = [separate, shifted, synchronized]
        timings = [[], [], []]
        for k in range(repeats):
            for i in range(3):
                j = (i+k) % 3
                start = process_time()
                result = methods[j]()
                timings[j].append(1000*(process_time()-start))
                assert result == expected
        print("n bits, separate, shifted, synchronized ms", n.bit_length(),
              *(round(median(row), 5) for row in timings))


def order_primes():
    selected = []
    start = 162*(CAP//162+1)+1
    for q in range(start, 71_000_000, 162):
        if fmpz(q).is_prime() and pow(3, (q-1)//3, q) != 1:
            selected.append(q)
            if len(selected) == 2400:
                return selected
    raise AssertionError("Insufficient order primes")


def new_hits(y):
    """Yield (layer, previous mask size, [(label, prime divisor), ...])."""
    primes = order_primes()
    product = prod(primes)
    common = int(y % product)
    q = np.asarray(primes, dtype=np.int64)
    a = np.asarray([(-common) % p for p in primes], dtype=np.int64)
    old_q, old_y = read_table()
    old = exclusions()[:, 0]
    for t in range(1, LAYERS):
        keep = np.ones(COUNT, dtype=bool)
        keep[layer(old_q, old_y, t)[1]] = False
        keep[old[old//COUNT == t] % COUNT] = False
        a = 4*a % q
        use = (a <= LIMIT) & (a % 6 == 5)
        labels = a[use]//6
        live = keep[labels]
        pairs = list(zip(labels[live].tolist(), q[use][live].tolist()))
        assert len(set(j for j, _ in pairs)) == len(pairs)
        yield t, int(keep.sum()), pairs


def collisions(y):
    """Check order incompatibilities with a new prime table on the earlier masks."""
    positions = {}
    sizes = []
    for t, size, pairs in new_hits(y):
        sizes.append(size)
        for j, q in pairs:
            positions.setdefault(q, []).append((t, j))
    assert sum(sizes) == 255_797_744 and min(sizes) >= 8_251_000
    coverage = Counter()
    product = prod(positions)
    reduced = int(y % product)
    for q, hits in positions.items():
        cofactor = q-1
        while cofactor % 3 == 0:
            cofactor //= 3
        period = (q-1)//cofactor
        assert period >= 81
        for t, j in hits:
            assert (offset(j) + (reduced << (2*t))) % q == 0
        for (a, _), (b, _) in combinations(hits, 2):
            if pow(4, b-a, period) != 1:
                coverage[a, b] += 1
    expected = {(a, b) for a, b in combinations(range(1, LAYERS), 2) if b-a > 1}
    assert set(coverage) == expected
    assert min(coverage.values()) == 10 and max(coverage.values()) == 51
    count = sum(map(len, positions.values()))
    assert count == 8994
    print("Matching primes, distinct new hits, unresolved higher", len(positions),
          count, sum(sizes)-count)
    print("Incompatible pairs, total witnesses", len(coverage), sum(coverage.values()))
    print("Nine labels for the rank test", positions[FIBER])
    for t, j in positions[FIBER]:
        assert (1 + ((y//offset(j)) << (2*t))) % FIBER == 0
    return positions[FIBER]


def phase_ranks(hits):
    """Every late phase at nine labels sharing one divisor, over its prime field."""
    p = FIBER
    assert p % 81 == 1 and p % 243 != 1
    d = (p-1)//81
    assert d & -d == 4 and d//4 < LIMIT
    base = pow(3, d, p)
    assert pow(base, 81, p) == 1 and pow(base, 27, p) != 1
    assert len({pow(2, a, 81) for a in range(54)}) == 54
    tags = [pow(4, t, p) for t, j in hits]
    assert len(set(tags)) == 9
    powers = [[pow(tag, j, p) for j in range(8)] for tag in tags]
    rows = [[pow(base, 4**t, p) for t, j in hits]]
    for _ in range(62):
        rows.append([x*x % p for x in rows[-1]])
    assert rows[54] == rows[0]
    for a in range(54):
        assert nmod_mat(rows[a:a+9], p).rank() == 9
        poly = [b + [v] for b, v in zip(powers, rows[a])]
        ratio = [b[:4] + [(v*x) % p for x in b[:4]] for b, v in zip(powers, rows[a])]
        assert nmod_mat(poly, p).rank() == 9
        assert nmod_mat(ratio, p).rank() == 8
    print("Phases, time rank, polynomial degree, rational degree", 54, 9, 8, 4)


def tail_bounds():
    count = 8_251_000
    lower = 332_192_815
    loss = sum(2*((4**d*LIMIT-5)//3) for d in range(2, 14))
    capacity = 14*count*lower-loss
    forced_bits = (capacity-2)//3
    degree = (forced_bits-1)//WIDTH
    assert 3*forced_bits+1 < capacity
    assert degree*WIDTH+1 <= forced_bits < 2**54
    print("LCM bits, scalar threshold, polynomial degree", capacity, forced_bits, degree)
    alternative = 450_000_000_000_000
    height = 2*alternative + WIDTH + (alternative+1).bit_length()
    assert height < 2**50 and 3*height+1 < count*lower
    print("Y/A degree excluded on 51 consecutive states", alternative)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    h, y = interval()
    assert y == h << POWER and h.bit_length() == 145_228_641
    interpolation(*selectors(y))
    pair_timings()
    phase_ranks(collisions(y))
    tail_bounds()
    print("CPU seconds", process_time()-start)
