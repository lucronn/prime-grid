"""Check exponent divisibility and integral lines in the two-exponent CM grid."""
from math import gcd, prod
from time import process_time

from flint import arb, ctx, fmpz, fmpz_poly

from grid_sphere_autoec import CUTOFF, LEVEL, candidate, label_mod, trace_mod
from grid_strip_holdout import small_primes

NEARBY = LEVEL+72
FACTORS = (7, 17, 19, 139, 151)
X = fmpz_poly([0, 1])


def classes():
    """At this level, only split primes can strike through 401."""
    residues = {}
    for p in small_primes(CUTOFF):
        if p in (2, 7):
            continue
        if p % 7 in (3, 5, 6):
            assert pow(2, NEARBY, p) != 1
            continue
        roots = [x for x in range(p) if (x*x-x+2) % p == 0]
        assert len(roots) == 2
        positions = set()
        for root in roots:
            ratio = (1-root)*pow(root, -1, p) % p
            z = pow(root, NEARBY, p)
            for b in range(p-1):
                if z == p-1:
                    positions.add(b)
                z = z*ratio % p
        assert positions == {i for i in range(p-1) if label_mod(NEARBY, i, p) == 0}
        if positions:
            residues[p-1] = sorted(positions)
    assert residues[28] == [0, 7] and residues[136] == [0, 51, 68, 119]
    return residues


def screen():
    """Count only new rejections after excluding every prime through 401."""
    assert LEVEL == 332_192_831 and fmpz(LEVEL).is_prime() and LEVEL > 2**28
    assert NEARBY == 7*prod(FACTORS) and all(fmpz(p).is_prime() for p in FACTORS)
    assert NEARBY % 24 == 23 and CUTOFF == 401
    log10_size = NEARBY*arb(2).log()/arb(10).log()
    assert log10_size+(arb(15)/16).log()/arb(10).log() > 100_000_028
    assert log10_size+arb(2).log()/arb(10).log() < 100_000_029
    primes = classes()
    stages = [primes] + [{p: [0]} for p in FACTORS]
    counts = [0]*len(stages)
    end = NEARBY//2+1
    block = 1 << 19
    for start in range(0, end, block):
        length = min(block, end-start)
        mask = bytearray(length)
        if start == 0:
            mask[0] = 1
        for i, table in enumerate(stages):
            for step, rows in table.items():
                for h in rows:
                    first = (h-start) % step
                    mask[first::step] = bytes([1])*len(range(first, length, step))
            if not start and not i:
                assert all(not mask[b] for b in (19, 139, 604))
            counts[i] += mask[::4].count(0)+mask[3::4].count(0)
    assert counts == [37_869_097, 37_869_097, 37_869_097, 35_875_980, 35_617_888, 35_381_991]
    print("Level, striking primes, survivors after trial division and each exponent", NEARBY,
          len(primes), counts)
    print("Extra eliminations", counts[0]-counts[-1])


def full_example():
    """Expand the smaller norm, then check the original trace directly modulo it."""
    b, power = 604, 151
    level, offset = NEARBY//power, b//power
    assert power*level == NEARBY and power*offset == b
    c, d = fmpz(1), fmpz(0)
    for bit in bin(level-2*offset)[2:]:
        c, d = c*c-2*d*d, d*(2*c+d)
        if bit == "1":
            c, d = -2*d, c+d
    factor = (fmpz(1) << level)+1+((2*c+d) << offset)
    assert factor.bit_length() == 2_199_954
    remainder = 1+pow(fmpz(2), NEARBY, factor)+(trace_mod(NEARBY-2*b, factor) << b)
    assert remainder % factor == 0
    assert all(label_mod(NEARBY, b, p) for p in small_primes(CUTOFF) if p > 2)
    print("Level, label, exponent, factor bits, low 64 bits", NEARBY, b, power,
          factor.bit_length(), hex(int(factor % (1 << 64))))


def line(level, b, r, s):
    """Replace lambda by lambda + (r + s lambda) X and take the formal norm."""
    norm = 2+(r+4*s)*X+(r*r+r*s+2*s*s)*X*X
    trace = 1+(2*r+s)*X
    older, current = fmpz_poly([2]), trace
    for _ in range(1, level-2*b):
        older, current = current, trace*current-norm*older
    return 1+norm**b*current+norm**level


def exception(level, b, r, s):
    if (r, s) == (1, 1):
        return 1+X
    if (r, s) == (1, -2) and (level-2*b) % 3 == 0:
        return 1-7*X+7*X*X
    return fmpz_poly([1])


def controls():
    rays = ((0, 1), (1, 0), (1, 1), (1, -2), (1, 31),
            (2, -1), (2, 3), (3, 1), (4, -1), (5, -3))
    checked = exceptional = 0
    for level in (23, 47):
        for b in range(3, level//2+1):
            if b % 4 not in (0, 3):
                continue
            n = candidate(level, b)[0]
            for r, s in rays:
                assert gcd(r, s) == 1 and (r <= 2 or (r+4*s) % 7 == 0)
                reduced = (r+4*s) % 7 == 0
                energy = r*r if reduced else 7*r*r
                assert energy <= 28
                polynomial = line(level, b, r, s)
                drop = exception(level, b, r, s)
                residual, remainder = divmod(polynomial, drop**2)
                assert not remainder and drop[0] == 1 and residual[0] == n
                assert residual.factor() == (1, [(residual, 1)])
                checked += 1
                exceptional += drop.degree() > 0
    print("Reduced factorizations and unit exceptions", checked, exceptional)

    # Positive controls when the exponent gcd assumption is deliberately reversed.
    products = 0
    for level in range(23, 336, 24):
        for b in range(3, level//2+1):
            d = gcd(level, b)
            if d == 1 or b % 4 not in (0, 3):
                continue
            n = candidate(level, b)[0]
            smaller = line(level//d, b//d, 1, 0)
            value = int(smaller[0])
            assert 1 < value < n and n % value == 0
            assert not line(level, b, 1, 0) % smaller
            products += 1
    print("Positive polynomial and integer divisibility checks", products)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 128
    start = process_time()
    controls()
    screen()
    full_example()
    print("CPU seconds", round(process_time()-start, 3))
