"""Check a fixed base-two screen for all proposals of the flat prime grid."""
from collections import Counter
from math import gcd, isqrt, prod
from statistics import median
from time import process_time

from flint import arb, ctx, fmpz

from grid_reciprocal_flat import ANY_ROWS, BITS, HEIGHT, LEAVES, MIN_W, N, T, TRIALS


def sign(n):
    return 1 if n % 8 in (1, 7) else n-1


def shifted(n, word_bytes):
    """2^floor(n/2) mod n, using only squares and shifts in the main loop."""
    raw = (n//2).to_bytes((n.bit_length()+6)//8, "big")
    head = (len(raw)-1) % word_bytes+1
    x = 1 << int.from_bytes(raw[:head], "big")
    for i in range(head, len(raw), word_bytes):
        for _ in range(8*word_bytes):
            x = x*x % n
        x <<= int.from_bytes(raw[i:i+word_bytes], "big")
    return x % n


def median_ms(check, values):
    samples = []
    for _ in range(5):
        start = process_time()
        result = [check(n) for n in values]
        samples.append(process_time()-start)
    return result, round(1000*median(samples), 4)


def flat_control():
    q, wheel, v = 29*31, 2310, 13
    labels = []
    shared = []
    for c in range(wheel):
        if gcd(1+q*c, wheel) != 1:
            continue
        offset = (c+1) % v
        z = (v*c-offset) % wheel
        wrap, remainder = divmod(v*c-z-offset, wheel)
        assert remainder == 0 and (z+offset) % 2 == 0
        row = [1+q*(c+wheel*d) for d in range(1, 5)]
        modulus = prod(row)
        unit = pow(2, q, modulus)
        common = pow(unit, z//2, modulus)
        step = pow(unit, wheel//2, modulus)
        correction = pow(unit, (offset+1)//2, modulus)
        for d, n in enumerate(row, 1):
            x = common*correction*pow(step, v*d+wrap, n) % n
            assert x == pow(2, v*(n//2), n)
            assert shifted(n, 1) == pow(2, n//2, n)
            labels.append(n)
            shared.append(x == sign(n))
    truth = [bool(fmpz(n).is_prime()) for n in labels]

    def one_factor(n):
        x = pow(2, v*(n-1)//29, n)
        return pow(x, 29, n) == 1 and gcd(x-1, n) == 1

    previous, old_ms = median_ms(one_factor, labels)
    direct, direct_ms = median_ms(lambda n: pow(2, n//2, n) == sign(n), labels)
    fermat = [n for n, prime in zip(labels, truth, strict=True)
              if not prime and pow(2, n-1, n) == 1]
    missed = sum(prime and not hit for prime, hit in zip(truth, previous, strict=True))
    assert fermat == [2_184_571] and missed == 20
    assert len(labels) == 1920 and sum(truth) == 626 and sum(previous) == 607
    assert direct == shared == truth
    print("Labels, primes, one-factor passes, missed primes, Fermat composites",
          len(labels), sum(truth), sum(previous), missed, fermat)
    print("One-factor and standalone base-two CPU ms", old_ms, direct_ms)
    # Check word alignment at and around 16-bit boundaries on larger integers.
    for bits in (511, 512, 513, 1023, 1024, 1025, 4095, 4096, 4097):
        n = (1 << bits)-159
        assert shifted(n, 2) == pow(2, n//2, n)


def branch_control():
    """Exercise all four cases of the proof on actual small Fermat pseudoprimes."""
    q, height, cutoff = 7, 1 << 24, 64
    histogram = Counter()
    examples = {}
    for h in range(2*(cutoff**2//(2*q)+1), 500_000//q, 2):
        n = 1+q*h
        if pow(2, n-1, n) != 1 or fmpz(n).is_prime():
            continue
        d = next((j for j in range(cutoff, isqrt(height)+1) if n % j == 0), None)
        if d is None:
            p = max(int(p) for p, _ in fmpz(n).factor())
            b = n//p
            assert p > isqrt(height) and 1 < b < cutoff and pow(2, b-1, p) == 1
            branch = "outside"
        else:
            r = next(j for j in range(1, d) if pow(2, j, d) == 1)
            assert (n-1) % r == 0 and gcd(d, r) == 1
            if r % q == 0:
                assert any((p-1) % q == 0 for p, _ in fmpz(d).factor())
                branch = "shared"
            elif r < cutoff:
                assert (2**r-1) % d == 0
                branch = "small"
            else:
                assert h % r == 0
                branch = "large"
        histogram[branch] += 1
        examples.setdefault(branch, n)
    assert histogram == {"small": 25, "shared": 21, "large": 3, "outside": 1}
    print("Pseudoprimes by branch and first examples", dict(histogram), examples)


def bounds():
    two = arb(2)
    log_two = two.log()
    raw = TRIALS*T
    assert raw == 250_000_000 and MIN_W == 221_243_946 and BITS == 512
    assert HEIGHT % 2 == 0 and HEIGHT == N+44
    half = HEIGHT//2
    divisor_bits = 1 << 22
    assert 2*divisor_bits < half
    order_bits = 576
    assert order_bits-64 == BITS
    # Bounding the Euler product over all primes dividing 2^r-1.
    assert arb(3)**(arb(127)/128) > 2
    product_bits = 2*128*(two**(arb(order_bits)/128)-1)/log_two
    assert product_bits < 8000
    small = two**(order_bits+8000-divisor_bits//128)
    harmonic = 1+half*log_two
    shared = LEAVES*(harmonic+two**(half-MIN_W))/two**(BITS-1)
    large = harmonic/two**BITS
    rounding = two**(half-MIN_W)
    outside = two**(64+2*divisor_bits-MIN_W)
    total = raw*(shared+large+small+rounding+outside)
    assert total < two**arb("-438.5986")
    print("Log2 upper bounds across all raw positions, shared, large, small, total",
          *(float((raw*x).log()/log_two) for x in (shared, large, small)),
          float(total.log()/log_two))

    squares = 16*((HEIGHT-2)//16)
    shifts = squares//16
    assert squares == 332_192_848 and shifts == 20_762_053
    lower = 16*((N-1)//16)
    bytes_per_residue = (N+7)//8
    years = ANY_ROWS*T*2*bytes_per_residue*lower/320e9/31_557_600
    print("Maximum standalone squares and block shifts", squares, shifts)
    print("T4 read/write years for one full standalone pass", round(years, 3))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 128
    flat_control()
    branch_control()
    bounds()
