"""Negative Pell norms, triangular inversion and shared high-digit extraction."""

from collections import Counter
from fractions import Fraction as Q
from math import expm1, gcd, isqrt, log1p
from time import perf_counter

from binary_rank import timed
from dyadic import B, LIMIT, N_BITS, ORDINARY, SMALL, low_counts, prove, recover
from dyadic_check import replay
from overlap_check import factor
from reciprocal import checksum
from structure import primes_through
from theta_block import binomial, local_model
from theta_decode import Field


SCALE = range(17, 26, 2)


def inverse(b, n):
    """Solve 2u²+u=b² modulo 2^(n-3) using inverse square roots."""
    radicand = 1+8*b*b
    z, precision = 1, 3
    while precision < n:
        precision = min(n, 2*precision-2)
        z = z*((3-radicand*z*z)//2) % (1 << precision)
    return ((radicand*z-1)//4) % (1 << (n-3))


def cone(b, u, d):
    """Return every lift of the signed coordinate giving 0 < |4u+1| < 2b."""
    lower = -(b//2)
    for v in range(lower+(u-lower) % d, (b+1)//2, d):
        yield (b*b-v*(2*v+1))//d, abs(4*v+1), 2*b


def height(n, limit):
    return isqrt(((limit << n)-2)//4)


def triangular(n, limit):
    d = 1 << (n-3)
    for b in range(1, height(n, limit)+1):
        for pair in cone(b, inverse(b, n), d):
            if pair[0] <= limit:
                yield pair


def floor_sum(count, modulus, slope, intercept):
    """Sum floor((slope*i+intercept)/modulus) for 0 <= i < count."""
    total = 0
    while True:
        a, slope = divmod(slope, modulus)
        b, intercept = divmod(intercept, modulus)
        total += a*count*(count-1)//2+b*count
        count, intercept = divmod(slope*count+intercept, modulus)
        if not count:
            return total
        slope, modulus = modulus, slope


def high_digits(q, c, root, stop):
    """Locate nonempty intervals in one affine row using two floor sums."""
    modulus = 2*q*q
    slope = 2*c*pow(4*root+1, -1, q) % q
    delta = 2*q*slope

    def prefix(count):
        upper = floor_sum(count, modulus, q-delta, c-1-2*root)
        lower = floor_sum(count, modulus, -q-delta, -c-1-2*root)
        return upper-lower

    stack = [(0, stop, 0, prefix(stop))]
    while stack:
        start, end, before, after = stack.pop()
        if before == after:
            continue
        if end-start == 1:
            b = c+q*start
            u = root+q*slope*start
            pairs = list(cone(b, u, q*q))
            assert len(pairs) == after-before
            yield from pairs
        else:
            mid = (start+end)//2
            found = prefix(mid)
            stack.append((mid, end, found, after))
            stack.append((start, mid, before, found))


def shared(n, limit, stats):
    if n % 2 == 0:
        raise ValueError("This split requires odd n")
    q = 1 << ((n-3)//2)
    last = height(n, limit)
    for c in range(q):
        root = inverse(c, n)
        stop = (last-c)//q+1
        stats["prefixes"] += 1
        for pair in high_digits(q, c, root, stop):
            stats["lifted"] += 1
            if pair[0] <= limit:
                yield pair


def predicted(parts, primitive):
    """Count oriented ideal classes, allowing general nonsquare N=7 mod 8."""
    choices = 1
    for p, e in parts:
        if p % 8 in (3, 5):
            if primitive or e % 2:
                return 0
        else:
            choices *= 2 if primitive else e+1
    assert choices % 2 == 0
    return choices//2


def scaling():
    primes = primes_through(isqrt(LIMIT << max(SCALE)))
    for n in (*SMALL[::2], *SCALE):
        stats = Counter()
        start = perf_counter()
        points = list(triangular(n, LIMIT))
        cut = perf_counter()
        combined = list(shared(n, LIMIT, stats))
        end = perf_counter()
        assert sorted(points) == sorted(combined)
        for primitive in (False, True):
            counts = Counter(k for k, x, y in points if not primitive or gcd(x, y) == 1)
            for k in range(1, LIMIT+1):
                parts = factor((k << n)-1, primes)
                assert counts[k] == predicted(parts, primitive)
        print("n, full b, prefixes, lifted, accepted, direct and shared seconds", n,
              height(n, LIMIT), stats["prefixes"], stats["lifted"], len(points),
              cut-start, end-cut)


def compare():
    times, tests, hits = (Counter() for _ in range(3))
    seen = set()
    with timed(times, "common"):
        primes = primes_through(97)
    with timed(times, "setup"):
        field = Field(12)
        z = field.generator(65)
    for n in SMALL:
        with timed(times, "common"):
            pool = []
            for k in range(1, LIMIT+1):
                value = (k << n)-1
                if value in seen:
                    continue
                seen.add(value)
                if all(value % p for p in primes if p <= LIMIT):
                    pool.append(k)
        with timed(times, "TF97"):
            deeper = [k for k in pool if all(((k << n)-1) % p for p in primes if p > LIMIT)]
        with timed(times, "inverse"):
            table = low_counts(n, LIMIT, set(pool))
            exact = [k for k in pool if (table[k]+(k > 1)) % 2]
        with timed(times, "Pell"):
            points = list(triangular(n, LIMIT))
        selections = {"uniform": pool, "TF97": deeper, "inverse": exact}
        for name in ("ordinary", "primitive"):
            with timed(times, name):
                parity = bytearray(LIMIT+1)
                for k, x, y in points:
                    if name == "ordinary" or gcd(x, y) == 1:
                        parity[k] ^= 1
                selections[name] = [k for k in pool if parity[k]]
        assert selections["primitive"] == exact
        with timed(times, "extract"):
            value = checksum(field, z, (k-1 for k in selections["primitive"]))
            proposals = recover(field, z, 65, value, pool)
            selections["first"] = next(iter(proposals), ())[:1]
        for name, selected in selections.items():
            with timed(times, name+" proof"):
                certified = [k for k in selected if prove(n, k)]
                assert all(replay(n, k) for k in certified)
            if name != "first":
                assert certified == exact
            tests[name] += len(selected)
            hits[name] += len(certified)
    for name in tests:
        seconds = times["common"]+times[name]+times[name+" proof"]
        if name in ("ordinary", "primitive", "first"):
            seconds += times["Pell"]
        if name == "first":
            seconds += times["setup"]+times["primitive"]+times["extract"]
        lift = hits[name]*tests["uniform"]/(hits["uniform"]*tests[name]) if tests[name] else None
        print(name, "tested, certified, misses, lift, seconds", tests[name], hits[name],
              hits["uniform"]-hits[name], lift, seconds)


def budget():
    low = Q(17_810_724*27, 10**7*(N_BITS+27))
    high = Q(17_810_724*27, 10**7*N_BITS)
    exact = local_model(ORDINARY, 2, low, high)
    # Model H as locally uniform among units modulo p^2 for each p>B.
    # For a residue class of spacing 30 sum the first term and integral tail.
    risk = ORDINARY*8*(Q(1, B*B)+Q(1, 30*B))
    assert exact-risk > Q(55, 100)
    print("primitive success, square risk, ordinary lower model",
          float(exact), float(risk), float(exact-risk))
    for count in (1282, 4_026_262):
        print("restricted supply, any prime, through two", count,
              -expm1(count*log1p(-float(low))), binomial(count, 2, low))
    print("square subset rate multiplier for 50%",
          -expm1(log1p(-0.5)/1282)/float(low))


if __name__ == "__main__":
    budget()
    scaling()
    compare()
