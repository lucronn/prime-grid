"""Price sparse grouped contributions and check their two ordinary prime-row moments."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import reduce
from math import factorial, gcd, isqrt, lcm, prod
from operator import xor

from prime_cube_compact import LOG_LO, LOG_HI
from prime_moment_row import evaluate
from prime_row_origin import H
from prime_row_shared import LENGTH, SCALE
from prime_scalar_intervals import floor_masks, norm_mask
from structure import primes_through
from theta_decode import Field


def separate(anchor, step, n, v, bits, *, paired=False):
    """The two high words are computed from different sides of the product."""
    w = (step & -step).bit_length()-1
    size = 1 << bits
    scale = pow(step >> w, -1, size)
    residue = anchor*pow(n, -1, size << w) % (size << w)
    first = -n*(residue >> w)*scale % size
    multiplier = n if paired else anchor*pow(v, -1, size)
    second = multiplier*(v >> w)*scale % size
    return (first+second) % size


def proper_terms(anchor, step, length):
    bits = length.bit_length()
    result = []
    for u, mask in floor_masks(anchor, step, length).items():
        if u == 1:
            continue
        for i in range(length):
            if mask >> i & 1:
                other = (anchor+step*i)//u
                n, v = (u, other) if u % 4 == 1 else (other, u)
                assert n % 4 == 1 and v % 4 == 3
                assert separate(anchor, step, n, v, bits) == i
                result.append((n, v, i))
    return result


def decode(bins, length, mode="exact"):
    size = length+1
    word = (1 << length)-1
    for positions in bins.values():
        count = len(positions) % size
        if count % 2 == 0:
            continue
        value = sum(positions) % size
        if mode != "parity":
            value = value*pow(count, -1, size) % size
        if mode == "opposite":
            value = -value % size
        if value == length:
            return None
        word ^= 1 << value
    return word


def rows():
    stats, collisions = Counter(), Counter()
    for length in (3, 7, 15):
        wheel = lcm(96, prod(primes_through(length+1)))
        field = Field(length.bit_length())
        phases = (1,) if length == 3 else (1, 3 if length == 7 else 7)
        points = [field.power(field.generator(), k) for k in phases]
        for multiple in (1, 5, 11, 17):
            step = wheel*multiple
            count = 0
            for anchor in range(31, step, 96):
                if anchor <= length*length or gcd(anchor, wheel) > 1:
                    continue
                terms = proper_terms(anchor, step, length)
                target = norm_mask(anchor, step, length)
                stats["proper pairs"] += len(terms)
                for b in range(1, 13):
                    bins = defaultdict(list)
                    partial = defaultdict(list)
                    for n, v, i in terms:
                        bins[n % (1 << b)].append(i)
                        if n < v:
                            partial[n % (1 << b)].append(i)
                    mixed = any(len(set(values)) > 1 for values in bins.values())
                    actual = decode(bins, length)
                    if not mixed:
                        assert actual == target
                        stats["clean"] += 1
                        stats["clean repeated"] += any(len(values) > 1 for values in bins.values())
                        stats["parity errors"] += decode(bins, length, "parity") != target
                        stats["sign errors"] += decode(bins, length, "opposite") != target
                        stats["missing orientation"] += decode(partial, length) != target
                    else:
                        collisions[b] += 1
                        stats["mixed"] += 1
                        stats["mixed errors"] += actual != target
                        stats["invalid"] += actual is None
                    for point in points:
                        wrong = actual is None or evaluate(field, actual, point) != evaluate(field, target, point)
                        stats["phase errors"] += wrong
                        stats["phases"] += 1
                        assert not wrong or mixed
                    stats["row widths"] += 1
                count += 1
                if count == 16:
                    break
    print("rows", dict(stats), "mixed by width", dict(collisions))
    assert stats["clean repeated"] and stats["mixed errors"] and stats["invalid"]
    assert stats["sign errors"] and stats["missing orientation"]
    planted = {1: [1, 1, 1]}
    assert decode(planted, 7) == 127 ^ 2
    assert decode(planted, 7, "parity") == 127 ^ 8


def repeated_control():
    stats = Counter()
    example = None
    for a in range(1000):
        anchor = 31+96*a
        terms = proper_terms(anchor, 480, 3)
        for width in range(1, 6):
            bins = defaultdict(list)
            for n, v, i in terms:
                bins[n % (1 << width)].append(i)
            if any(len(set(values)) > 1 for values in bins.values()):
                continue
            if decode(bins, 3) != decode(bins, 3, "parity"):
                assert decode(bins, 3) == norm_mask(anchor, 480, 3)
                stats["clean parity errors"] += 1
                if example is None:
                    example = anchor, width, dict(bins)
    print("extra count control", dict(stats), example)
    assert example is not None


def high_words():
    stats = Counter()
    for w in (5, 8, 12, 21, 64, 128, 180):
        step = 3 << w
        for n in range(5, 34, 4):
            for slot in (0, 1, 2, 2**20, LENGTH-1):
                multiple = (pow(2**(w-1), -1, n)-6*slot) % n
                if multiple % 2 == 0:
                    multiple += n
                anchor = (multiple << (w-1))-1
                v, rem = divmod(anchor+slot*step, n)
                assert not rem and v > 0 and v % 4 == 3
                assert separate(anchor, step, n, v, 21, paired=True) == slot
                if w < 21:
                    stats["short-stride errors"] += separate(anchor, step, n, v, 21) != slot
                    assert separate(anchor, step, n, v, w) == slot % (1 << w)
                else:
                    assert separate(anchor, step, n, v, 21) == slot
                width = min(w-1, 128)
                assert n % (1 << width) == -pow(v, -1, 1 << width) % (1 << width)
                stats["products"] += 1
                stats["full mirror"] += width == 128
    assert stats["short-stride errors"]
    print("unary weights", dict(stats))


def tail_grid():
    stats = Counter()
    for bits in range(4, 13):
        size = 1 << bits
        maximum = 4*size
        groups = defaultdict(list)
        for u in range(3, maximum+1, 2):
            key = u % size if u % 4 == 1 else -pow(u, -1, size) % size
            groups[key].append(u)
        for group in groups.values():
            for index, u in enumerate(group):
                seen = Counter()
                for v in group[index+1:]:
                    cross = u % 4 != v % 4
                    if cross:
                        assert (u*v+1) % size == 0
                    else:
                        assert (v-u) % size == 0
                    start = u+1+(-pow(u, -1, size)-u-1) % size if cross else u+size
                    assert v == start+seen[cross]*size
                    if cross and not seen[cross]:
                        assert u*v >= size-1
                        stats["first mixed"] += 1
                    else:
                        stats["tail"] += 1
                    seen[cross] += 1
        stats["widths"] += 1
    print("progressions", dict(stats))


def root_ceiling(n, degree):
    value = isqrt(n)
    if degree == 4:
        value = isqrt(value)
    return value + (value**degree != n)


def collision_price():
    # Verify tau(x) <= 9*x^(1/4) by the local maxima, without floating roots.
    ratio = F(1)
    for p in primes_through(15):
        e = 0
        while (e+2)**4 > p*(e+1)**4:
            e += 1
        ratio *= F((e+1)**4, p**e)
    assert ratio < 9**4
    rho = F(SCALE, 2084512095583978506)
    assert rho < F(".03458") and rho > F(1, 38)
    odd_mass = 2*rho+F(3**17, factorial(17))
    assert odd_mass < F(".06917") and 1+352*LOG_HI < 246
    assert sum(F(3**j, factorial(j)) for j in range(10)) > 19
    assert (1+155611+LENGTH)**16 < 2**352
    assert (1+F(LENGTH, 2**32)+F(1, 2**400))*(1+F(1, 2**365)) < F("1.25")*F(".803")
    # Equal small coordinates need a common prime at the anchor and slope.
    equal = F("1.25")*2*F("1.25506")/(2**21*21*LOG_LO)
    assert equal < F(".000000103")
    log_u = H//2*LOG_HI
    tails = rho*(2*246*(log_u+20000)+odd_mass*(log_u**2+40000*log_u))
    for bits in (95, 96, 100, 112, 128):
        size = 1 << bits
        cutoff = 2**(28 if bits <= 100 else 40)
        first = F(18*root_ceiling(cutoff, 4), isqrt(isqrt((size-1)**3)))
        first += F(2, isqrt(size*cutoff))
        loss = F("1.25")*LENGTH**2*(first+tails/size)+equal
        if bits == 128:
            assert loss < F(1, 10**5)
        print("bits, total collision upper, four/three reads after cap", bits,
              float(loss), float(F(".51778068")-4*loss-F(".012")),
              float(F(".51935079")-3*loss-F(".012")))
    return rho, log_u, loss


def price():
    rho, log_u, loss = collision_price()
    mean = LENGTH*(rho*(log_u+20000)+F(1, 2**400))/F(".803")
    for reads, prior in ((4, F(".51778068")), (3, F(".51935079"))):
        cap = int(reads*mean/F(".012"))+1
        net = prior-reads*loss-F(".012")
        assert net > F(".5")
        print("reads, expected count upper/read, total cap, conditional chance",
              reads, float(mean), cap, float(net))
        for arithmetic in (F("1.313"), 2, 4, 8):
            seconds = cap*(arithmetic+F(".025"))/10**9+reads*60
            if arithmetic == F("1.313"):
                assert seconds < 16096586
            print("ns, decoder seconds ceil, remaining seconds floor", float(arithmetic),
                  int(seconds)+1, 16096586-int(seconds)-1, 17645511-int(seconds)-1)
    assert 2**(128-2) > 8*320*10**9*17645511


if __name__ == "__main__":
    rows()
    repeated_control()
    high_words()
    tail_grid()
    price()
