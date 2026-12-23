"""Directed calendar and reduced Boolean controls for the paired norm reader."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import isqrt

from flint import fmpz


K = 166_096_420
P = 2**61-1
LENGTH = 2**21-1
WIDTH = 24_106
BLOCKS = (LENGTH+WIDTH-1)//WIDTH
READS = ROUNDS = 6
COLORS = 62**2


def coordinates(n):
    """List positive first coordinates directly, enumerating second in each form."""
    rows = []
    for a, b in ((4, 3), (1, 6)):
        xs = []
        for y in range(1, isqrt((n-1)//b)+1):
            t = n-b*y*y
            x = isqrt(t//a)
            if a*x*x == t:
                xs.append(x)
        assert len(set(xs)) == len(xs)
        rows.append(xs)
    return rows


def signed(n):
    """Half divisor sums on a nonsquare in the target class."""
    ordinary = second = 0
    for d in range(1, isqrt(n)+1):
        if n % d == 0:
            ordinary += 1 if d % 3 == 1 else -1
            second += 1 if d % 24 in (1, 5, 7, 11) else -1
    return ordinary, second


def norm_checks():
    total = Counter()
    for start in (0, 1024):
        stats = Counter()
        for i in range(start, start+1024):
            n = 31+96*i
            x, u = coordinates(n)
            assert (len(x), len(u)) == signed(n)
            if fmpz(n).is_prime():
                assert len(x) == len(u) == 1
                stats["prime"] += 1
            elif not x or not u:
                stats["empty"] += 1
            else:
                assert len(x) % 2 == len(u) % 2
                if len(x) % 2:
                    stats["odd composite"] += 1
                else:
                    assert min(len(x), len(u)) >= 2
                    stats["rectangle"] += 1
        print("first index, label counts", start, dict(stats))
        total.update(stats)
    assert len(total) == 4 and total.total() == 2048


def abort_checks():
    # 0 empty, 1 occupied composite, 2 prime. Multiplicities are immaterial here.
    stats = Counter()
    for length in range(1, 7):
        for row in product(range(3), repeat=length):
            z = row.count(2)
            for width in range(1, length+1):
                singleton = bad = False
                collisions = 0
                for start in range(0, length, width):
                    block = row[start:start+width]
                    prime = block.count(2)
                    active = len(block)-block.count(0)
                    singleton |= prime == 1 and active == 1
                    bad |= prime >= 2
                    collisions += prime*(active-1)
                good = singleton and not bad
                assert good-bad >= z-z*(z-1)//2-collisions
                stats["rows and widths"] += 1
                stats["abort"] += bad
                stats["abort and singleton"] += bad and singleton
                stats["partial"] += length % width != 0
    assert all(stats.values())
    print("coupling", dict(stats))


def tensor(x, u, bits):
    """Flatten the outer product of the augmented coordinate vectors."""
    left = x | (1 << bits)
    right = u | (1 << bits)
    return sum(right << ((bits+1)*j) for j in range(bits+1) if (left >> j) & 1)


def colors():
    pairs = list(combinations(range(4), 2))
    affine_mask = tensor(3, 3, 2) ^ sum(1 << j for j in (0, 1, 3, 4))
    for xs, us in product(pairs, repeat=2):
        entries = [tensor(x, u, 2) for x, u in product(xs, us)]
        counts = Counter()
        additive = Counter()
        for matrix in range(512):
            pattern = tuple((key & matrix).bit_count() % 2 for key in entries)
            linear = tuple((key & matrix & affine_mask).bit_count() % 2 for key in entries)
            counts[pattern] += 1
            additive[linear] += 1
        assert len(counts) == 16 and set(counts.values()) == {32}
        assert len(additive) == 8 and set(additive.values()) == {64}
    collisions = 0
    for a, b in combinations(range(16), 2):
        hits = sum((a % 4-b % 4+(a//4-b//4)*t) % 7 == 0 for t in range(7))
        assert hits <= 1
        collisions += hits
    assert collisions
    print("rectangle matrices, missing additive patterns, digit collisions",
          512*len(pairs)**2, 8*len(pairs)**2, collisions)


def locate(keys, width, matrices, cap):
    """Consume only filtered existence and uncolored location bits from toy input."""
    cost = 0

    def ask(test):
        nonlocal cost
        if cost == cap:
            raise OverflowError
        cost += 1
        return any(test(i, key) for i, key in keys)

    for r, matrix in enumerate(matrices):
        yes = ask(lambda i, key: (key & matrix).bit_count() % 2)
        if r == 0 or yes:
            other = ask(lambda i, key: (key & matrix).bit_count() % 2 == 0)
            if yes == other:
                return None, cost
    lo, hi = 0, width
    while hi-lo > 1:
        mid = (lo+hi)//2
        if ask(lambda i, key: lo <= i < mid):
            hi = mid
        else:
            lo = mid
    return lo, cost


def location_checks():
    matrices = [1 << 8]*ROUNDS
    stats = Counter()
    for width in (1, 2, 7, 8, WIDTH, LENGTH-(BLOCKS-1)*WIDTH):
        assert locate([], width, matrices, 2) == (None, 2)
        grid = [(0, tensor(x, u, 2)) for x, u in product((1, 2), repeat=2)]
        assert locate(grid, width, [1]*ROUNDS, 2) == (None, 2)
        assert locate(grid, width, matrices, 30)[0] == 0
        for i in sorted({0, width//2, width-1}):
            key = [(i, tensor(1, 2, 2))]
            for color in (matrices, [0]*ROUNDS):
                found, cost = locate(key, width, color, 30)
                assert found == i and cost <= 2*ROUNDS+(width-1).bit_length()
                assert locate(key, width, color, cost) == (found, cost)
                try:
                    locate(key, width, color, cost-1)
                except OverflowError:
                    stats["exhaustions"] += 1
                else:
                    raise AssertionError("late exhaustion")
                stats["singletons"] += 1
    print("location checks", dict(stats))


def excess_weights(n, limit):
    """Coefficient recurrence after substituting 16t for z and removing (7/8)^n."""
    values = [1]
    for j in range(1, limit+1):
        numerator = 2*(j-1)*values[-1]
        if j >= 2:
            numerator += (64*n-j+2)*values[-2]
        if j >= 3:
            numerator -= 32*n*values[-3]
        if j >= 4:
            numerator += 256*(j-4)*values[-4]
        value, remainder = divmod(numerator, j)
        assert remainder == 0 and value >= 0
        values.append(value)
    return values


def history_checks():
    # A known active rectangle is split on 14 patterns; 0000 and 1111 recurse.
    limit = 18
    known = [F(0)]*(limit+1)
    for j in range(2, limit+1):
        known[j] = (14*(j == 2)+known[j-1]+known[j-2])/16
    first = [F(7, 8)]+[p/8 for p in known[1:]]
    prior = [F(1)]+[F(0)]*limit
    for n in range(1, 7):
        prior = [sum(prior[i]*first[j-i] for i in range(j+1)) for j in range(limit+1)]
        for j, value in enumerate(excess_weights(n, limit)):
            assert prior[j] == F(7, 8)**n*value/16**j
    print("direct work probabilities", 6*(limit+1))


def failure(n, budget):
    """Return an upper bound on the probability n multiple roots exceed budget."""
    if n <= 430:
        assert budget >= 1144
        return F(1, 2**46)
    excess = budget-2*n
    if excess < 0:
        return F(1)
    scaled = 0
    for a in excess_weights(n, excess):
        scaled = scaled*16+a
    return 1-F(scaled*7**n, 8**n*16**excess)


def calendar(cap):
    hit = F(".26347447784")-F(".06941920653")/2-(WIDTH-1)*F(".000004743")
    assert (1-hit)**(READS-1) > F(".5")
    z = F("1.3")
    known = 14*z*z/(16-z-z*z)
    initial = z*z*(7+known)/8
    assert initial**430/z**1144 < F(1, 2**46)
    assert BLOCKS == 87 and fmpz(P).is_prime()
    degree = (K-1)//60
    assert F(2*degree, P) < F(1, 2**38)
    overhead = 2*ROUNDS+(WIDTH-1).bit_length()
    bad = F(1, 2**38)+F(1, 2**(3*ROUNDS))
    previous = F(1)
    bound = 0
    weights = []
    for i in range(READS):
        losses = [failure(n, cap-overhead)+n*bad for n in range(i*BLOCKS, (i+1)*BLOCKS)]
        weight = sum(max(0, 1-loss) for loss in losses)/BLOCKS
        assert 0 <= weight <= previous
        weights.append(round(float(weight), 10))
        previous = weight
        bound += hit*(1-hit)**i*weight
    bias = F(1, 2**122)+F(READS*BLOCKS, 2**128)
    bound -= READS*F(".000000156412")+F(".002002")+F(1, 2**60)+bias
    assert (bound >= F(".502")) == (cap == 1172)
    print("cap, row weights, net floor", cap, weights, int(bound*10**12)/10**12)
    if cap == 1172:
        extra_bits = 2*61+READS*128+READS*BLOCKS*ROUNDS*COLORS
        bits = READS*(64*(K+400)+K+365)+extra_bits
        print("raw bits added, total bytes, seconds per query", extra_bits, (bits+7)//8,
              tuple((s*100//cap)/100 for s in (16_092_986, 17_641_911)))


if __name__ == "__main__":
    norm_checks()
    abort_checks()
    colors()
    location_checks()
    history_checks()
    calendar(1171)
    calendar(1172)
