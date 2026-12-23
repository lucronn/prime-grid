"""Check a single shared-prime divisor sum, its required targets and its limits."""

from array import array
from hashlib import sha256
from math import comb, factorial, isqrt, prod
from random import Random
from sys import byteorder
from time import process_time

from flint import arb, ctx, fmpz, nmod_mat, nmod_poly

from proth_eta import CLEAN, EXPONENT, LIMIT, MASK, mask_check, special_multipliers


def sample_modulus():
    """Use a reproducible stream in the replay only."""
    rng = Random(20261217)
    while True:
        p = rng.getrandbits(64) | (1 << 63) | 1
        if fmpz(p).is_prime():
            return p


def divisor_sum(n):
    return prod((int(p)**(int(e)+1)-1)//(int(p)-1) for p, e in fmpz(n).factor())


def fourth_power(series, size, p):
    poly = nmod_poly(series, p)
    square = poly.mul_low(poly, size)
    return square.mul_low(square, size)


def small_controls(p, count=10_000):
    size = 24*count
    theta = [0]*size
    theta[0] = 1
    for i in range(1, isqrt(size-1)+1):
        theta[i*i] = 2
    squares = fourth_power(theta, size, p)

    triangular = [0]*(size//2)
    for i in range(isqrt(size)+1):
        k = i*(i+1)//2
        if k < len(triangular):
            triangular[k] = 1
    triangles = fourth_power(triangular, len(triangular), p)

    # Expand the level-two Eisenstein combination by its odd-divisor rows.
    odds = [0]*size
    for d in range(1, size, 2):
        for i in range(d, size, d):
            odds[i] += d
    prime_count = 0
    for n in range(17, size, 24):
        expected = divisor_sum(n)
        assert odds[n] == expected
        assert squares[n] == 8*expected % p
        assert triangles[(n-1)//2] == expected % p
        prime = bool(fmpz(n).is_prime())
        assert (expected % p == (n+1) % p) == prime
        prime_count += prime
    assert prime_count == 2657
    print("Small inputs", count, "primes", prime_count, "composites rejected", count-prime_count)
    # Force a collision on a rough semiprime outside the fixed list.
    a = LIMIT+3
    b = 126*p-a
    assert a < b and fmpz(a).is_prime() and fmpz(b).is_prime()
    assert a*b % 24 == 17
    assert (1+a)*(1+b) % p == (1+a*b) % p
    print("Constructed composite passing at the fixed prime", a*b)


def rank_controls(p, width=64):
    for exponent in (3, 7, 13):
        rows = [[divisor_sum(1+((2+3*(i*width+j)) << exponent))
                 for i in range(width)] for j in range(width)]
        rank = nmod_mat(rows, p).rank()
        assert rank == width
        print("Exponent", exponent, "square section matrix dimension and rank", width, rank)
    depths = 32
    chain = [[divisor_sum(1+((2+3*t) << exponent)) for t in range(depths)]
             for exponent in range(1, 2*depths, 2)]
    rank = nmod_mat(chain, p).rank()
    assert rank == depths
    print("Consecutive odd exponent matrix dimension and rank", depths, rank)


def targets(p):
    """Stream only the known right side n_t+1, sorted by ascending clean label."""
    mask_check()
    mask = bytearray(MASK.read_bytes())
    for t in special_multipliers():
        mask[t//8] &= ~(1 << (t % 8))
    base = pow(2, EXPONENT, p)
    offset, stride = (2+2*base) % p, (3*base) % p
    positions = [tuple(i for i in range(8) if byte & (1 << i)) for byte in range(256)]
    digest = sha256()
    count = total = label_sum = 0
    chunk = 1 << 15
    for start in range(0, len(mask), chunk):
        labels = [8*j+i for j, byte in enumerate(mask[start:start+chunk], start)
                  for i in positions[byte]]
        values = array("Q", ((offset+stride*t) % p for t in labels))
        assert values.itemsize == 8
        if labels:
            for index in (0, -1):
                assert values[index] == (2+(2+3*labels[index])*base) % p
        count += len(labels)
        total += sum(values)
        label_sum += sum(labels)
        if byteorder == "big":
            values.byteswap()
        digest.update(values)
    assert count == CLEAN
    assert total % p == (2*count+(2*count+3*label_sum)*base) % p
    assert digest.hexdigest() == "1837a4db14ac577a6aabb610d502546467564075d6867f8a333b9c39ed913ff9"
    print("Target offset and stride", offset, stride)
    print("Clean targets", count, "bytes", 8*count, "sum modulo p", total % p)
    print("Little-endian target SHA-256", digest.hexdigest())


def bounds():
    size_bits = EXPONENT+28
    assert 1+size_bits*arb(2).log() < 2**29
    low, high = arb(149)/10**9, arb(151)/10**9
    mean = CLEAN*high
    loss = mean**13/factorial(13)
    for k in range(2, 13):
        loss += mean**k*comb(k, 2)/(factorial(k)*(LIMIT-k-1))
    found = 1-(1-low)**CLEAN-loss
    assert found > arb("0.58028")
    for bits in (56, 58, 64):
        x = arb(2)**bits
        lower = x/x.log()-arb("1.25506")*(x/2)/(x/2).log()
        bad = (size_bits+29-1)//(bits-1)
        risk = CLEAN*bad/lower
        if bits == 64:
            assert bad == 5_272_902 and lower > 150_740_000_000_000_000
            assert risk < arb("0.000204")
        assert found-risk > arb("0.50")
        print("Bits", bits, "max bad", bad, "prime count exceeds", lower.floor().unique_fmpz(),
              "risk bound", float(risk), "modeled floor", float(found-risk))
    remaining = 365*86400-1000-2*2_256_001
    cost = 1000+2*2_256_001+arb("4.5")*CLEAN
    assert cost < 365*86400
    print("Available seconds per label", remaining/CLEAN, "projected total at 4.5", float(cost))


if __name__ == "__main__":
    ctx.prec = 128
    ctx.threads = 1
    start = process_time()
    modulus = sample_modulus()
    assert modulus == 15_605_926_965_467_053_921
    print("Replay prime", modulus)
    bounds()
    small_controls(modulus)
    rank_controls(modulus)
    target_start = process_time()
    targets(modulus)
    print("Target CPU seconds", round(process_time()-target_start, 3))
    print("Total CPU seconds", round(process_time()-start, 3))
