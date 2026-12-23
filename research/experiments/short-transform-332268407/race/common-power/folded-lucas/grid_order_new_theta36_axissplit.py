"""Check the two-input digit split for the complete sampled locator."""
from math import gcd, isqrt, prod
from random import Random
from time import process_time

from flint import ctx, fmpz

from grid_order_new_theta36_axisfive import address_word, unranker
from grid_order_new_theta36_axisparity import tag
from grid_strip_holdout import small_primes


def size_checks():
    """Sieve the two needed progressions independently of the locator."""
    limit = 80_000_000
    counts = []
    for residue in (3, 5):
        flags = bytearray([1]) * (limit // 8)
        for prime in small_primes(isqrt(limit)):
            if prime == 2:
                continue
            first = (-residue * pow(8, -1, prime)) % prime
            # Start at or above p² so that p itself survives.
            minimum = max(0, (prime**2 - residue + 7) // 8)
            first = minimum + (first - minimum) % prime
            if first < len(flags):
                flags[first::prime] = bytes(1 + (len(flags) - 1 - first) // prime)
        counts.append(sum(flags[(37 - residue) // 8 + 1:]))
    assert counts == [1_167_551, 1_167_570]
    dimension = 1_000_000
    assert min(counts) >= dimension
    pair_bits = 4 * dimension * (limit - 1).bit_length()
    low_bits = 110_621_920
    slope_bits = 221_243_946 - 106
    losses = (pair_bits + low_bits - slope_bits, pair_bits + 43 - low_bits)
    assert max(losses) + 2 <= -2_621_875
    assert (529 - 50) * 2 > 1000 - 50  # More than half have density >= .05.
    assert 1 / (20 * 7 * 50) - 2**-100 > 2**-13
    print("Primes above 37 in classes 3 and 5, exponents of trim ratios", counts, losses)


def combine(classes):
    """CRT for the small example, with pairwise coprime odd moduli."""
    total = prod(classes)
    return sum(a * (total // m) * pow(total // m, -1, m)
               for m, a in classes.items()) % total


def classify(n, trial_primes):
    """Certify an exact parity bit or leave the example undecided."""
    assert n % 8 == 1
    if fmpz(n).is_prime():
        return 1
    # A single p to exponent one forces the cofactor to be a square
    # for this nonsquare to carry an extra mark.
    for p in trial_primes:
        if n % p == 0 and n % (p*p) and isqrt(n // p)**2 != n // p:
            return 0
    return None


def reduced():
    """Make an actual diagonal minor with 16 columns and 50-bit tags."""
    pairs = ((11, 13), (19, 29), (43, 37), (59, 53))
    primes = [p for pair in pairs for p in pair]
    for left, right in pairs:
        assert left % 8 == 3 and right % 8 == 5
        assert pow(-1, (left-1)//2, left) == left - 1
        assert all(pow(c, (right-1)//2, right) == right-1 for c in (-2, 2))
    q, wheel = 67, 30
    modulus = prod(primes)**2
    period = 8 * wheel * modulus
    block = 1 << period.bit_length()
    span = block * modulus * (1 << 18)
    rng = Random(378_615)
    codes = [tag(j, 25) for j in (1, 2, 3, 19, 513, 1 << 24, (1 << 25)-1)]
    seed = [rng.getrandbits(96) for _ in range(51)]
    ranks = [address_word(seed, code) for code in codes]
    trial_primes = tuple(small_primes(5000))

    def columns(base):
        steps = []
        for p, r in pairs:
            width = (p*r)**2
            steps.append(period // width * rng.randrange(width))
        return [(base + sum(step for j, step in enumerate(steps) if a >> j & 1))
                % period for a in range(1 << len(pairs))]

    low_z, low_v = columns(0), columns(7)
    assert len(set(zip(low_z, low_v))) == 16

    def line(hz, hv, col):
        z = hz * block + low_z[col]
        v = 1 + hv * block + low_v[col]
        assert 0 <= z < span and 1 <= v <= span
        return 1 + q * (span + z), q * v

    def labels(start, stride):
        _, address = unranker(start, stride, (2, 3, 5))
        return [start + address(rank) * stride for rank in ranks]

    def row_for(a):
        high_z, high_v = {}, {}
        for j, pair in enumerate(pairs):
            other = a ^ (1 << j)
            for p in pair:
                m = p**2
                start, stride = line(0, 0, other)
                inverse = pow(q * block, -1, m)
                high_z[m] = (p - start) * inverse % m
                high_v[m] = -stride * inverse % m
        z_class, v_class = combine(high_z), combine(high_v)
        for _ in range(5000):
            hz = z_class + modulus * rng.randrange(1 << 18)
            hv = v_class + modulus * rng.randrange(1 << 18)
            start, stride = line(hz, hv, a)
            if gcd(start, stride, wheel) != 1:
                continue
            values = labels(start, stride)
            if not fmpz(values[0]).is_prime():
                continue
            bits = [classify(n, trial_primes) for n in values]
            if None not in bits and sum(bits) == 1:
                return hz, hv
        raise AssertionError("No certified diagonal entry")

    rows = [row_for(a) for a in range(16)]
    assert len(set(rows)) == 16
    masks = []
    checked = 0
    for a, (hz, hv) in enumerate(rows):
        mask = 0
        for b in range(16):
            start, stride = line(hz, hv, b)
            assert gcd(start, stride, wheel) == 1
            for j, pair in enumerate(pairs):
                if (a ^ b) >> j & 1:
                    for p in pair:
                        assert start % (p*p) == p and stride % (p*p) == 0
            word = 0
            for n, code in zip(labels(start, stride), codes):
                mark = classify(n, trial_primes)
                assert mark is not None
                if mark:
                    word ^= code
                checked += 1
            assert bool(word) == (a == b)
            mask |= (word & 1) << b
        masks.append(mask)
    assert masks == [1 << a for a in range(16)]
    print("Fully certified slot bits, first output coordinate row masks", checked, masks)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    started = process_time()
    size_checks()
    reduced()
    print("CPU seconds", round(process_time() - started, 3))
