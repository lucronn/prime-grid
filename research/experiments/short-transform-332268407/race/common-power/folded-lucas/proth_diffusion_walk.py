"""A four-state modular walk, its smooth-order projection, and independent checks."""

from bisect import bisect_right
from hashlib import sha256
from math import gcd, isqrt, lcm, prod
from struct import pack
from time import process_time

from flint import arb, ctx, fmpz

from proth_eta import COUNT, EXPONENT, special_multipliers
from proth_eta_artin import WHEEL, clear, odd_divisors, odd_part, selected
from proth_eta_shift_extract import STOP, shift_mask


CAP = 1 << 40
ODD = odd_part(EXPONENT * lcm(*range(1, 62)))
E = ODD << 26
HITS = [
    (40_748_031, 17_824_967_159), (23_817_581, 22_320_266_723),
    (6_998_130, 22_501_231_199), (62_344_120, 24_213_747_199),
    (25_012_921, 24_297_534_143), (29_265_469, 28_210_861_799),
    (30_006_548, 29_752_613_603), (9_070_414, 32_174_858_239),
    (39_043_830, 33_030_819_799), (17_543_353, 42_614_576_639),
    (3_422_013, 42_901_973_599), (32_166_715, 45_585_060_863),
    (23_661_490, 63_566_432_159), (4_953_998, 72_734_414_591),
    (36_100_503, 126_556_185_599), (8_500_834, 158_381_336_959),
]
MASK_SHA = "e09838d76fe2d306acda983cef97311140c7125691e25ec4a3bcd45dcb85c842"


def skew(n, steps=E, stay=3):
    """Imaginary part of (stay+i)^steps modulo n, using one square per bit."""
    x, y = 1, 0
    for bit in bin(steps)[2:]:
        x, y = (x - y) * (x + y) % n, 2 * x * y % n
        if bit == "1":
            x, y = (stay * x - y) % n, (x + stay * y) % n
    return y


def checked_mask(before):
    for t, q in HITS:
        assert selected(before, t) and STOP < q < CAP and q % 4 == 3
        assert E % (q + 1) == 0 and all(q % j for j in range(3, isqrt(q) + 1, 2))
        residue = (1 + (2 + 3 * t) * pow(2, EXPONENT, q * q)) % (q * q)
        assert residue and residue % q == 0
        assert skew(q) == skew(q, stay=2) == 0
    after = clear(before, HITS)
    assert sha256(after).hexdigest() == MASK_SHA
    assert int.from_bytes(after, "little").bit_count() == 4_798_646
    return after


def walk_mask():
    return checked_mask(shift_mask())


def projection():
    factors = [(int(p), int(e)) for p, e in fmpz(ODD).factor()]
    tried = primes = nonsplit = 0
    rows = []
    for d in odd_divisors(factors, CAP // 2):
        first = max(1, ((STOP + 1) // d).bit_length())
        last = min(26, (CAP // d).bit_length() - 1)
        for a in range(first, last + 1):
            q = (d << a) - 1
            tried += 1
            if gcd(q, WHEEL) != 1 or not fmpz(q).is_prime():
                continue
            primes += 1
            nonsplit += q % 4 == 3
            h = q - pow(2, q - 1 - EXPONENT, q)
            if h % 3 == 2 and h < 3 * COUNT:
                rows.append((h // 3, q))
    return tried, primes, nonsplit, sorted(rows)


def divisors(factors):
    items = [1]
    for p, e in factors:
        items = [item * p**j for item in items for j in range(e + 1)]
    return sorted(items)


def prime_test(q):
    """Deterministic strong probable-prime bases for the bounded second scan."""
    d = odd_part(q - 1)
    for base in (2, 3, 5, 7, 11, 13):
        x = int(pow(fmpz(base), d, q))
        if x == 1 or x == q - 1:
            continue
        for _ in range((q - 1).bit_length() - d.bit_length() - 1):
            x = x * x % q
            if x == q - 1:
                break
        else:
            return False
    return True


def independent_projection():
    left = divisors([(2, 25), (3, 3), (5, 2), (7, 2), (11, 1), (13, 1)])
    right = divisors([(p, 2 if p == 31 else 1)
                      for p in (17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 10715897)])
    assert 2 * left[-1] * right[-1] == E and gcd(2 * left[-1], right[-1]) == 1
    tried = primes = nonsplit = 0
    rows = []
    for x in left:
        a = 2 * x
        lo = bisect_right(right, (STOP + 1) // a)
        hi = bisect_right(right, CAP // a)
        for y in right[lo:hi]:
            q = a * y - 1
            tried += 1
            if gcd(q, WHEEL) != 1 or not prime_test(q):
                continue
            primes += 1
            nonsplit += q % 4 == 3
            w = int(pow(fmpz(2), EXPONENT, q))
            t = -(1 + 2 * w) * pow(3 * w, -1, q) % q
            if t < COUNT:
                rows.append((t, q))
    return tried, primes, nonsplit, sorted(rows)


def circular_product(a, b, n):
    answer = [0] * 4
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            answer[(i + j) % 4] += x * y
    return [x % n for x in answer]


def projected_checks(rows):
    modulus = prod(q**2 for _, q in rows)
    state = [1, 0, 0, 0]
    jump = [3, 1, 0, 0]
    length = E
    while length:
        if length % 2:
            state = circular_product(state, jump, modulus)
        jump = circular_product(jump, jump, modulus)
        length //= 2
    diff = (state[1] - state[3]) % modulus
    assert diff == skew(modulus)
    w = pow(2, EXPONENT, modulus)
    print("Projection bits, skew zeros", modulus.bit_length(),
          sum(diff % q == 0 for _, q in rows))
    for t, q in HITS:
        assert gcd(modulus, 1 + (2 + 3 * t) * w, diff) == q
        assert diff % (q * q) != 0
        print("Label, divisor, v2(q+1), cofactor mod q, skew/q mod q",
              t, q, ((q + 1) & -(q + 1)).bit_length() - 1,
              ((1 + (2 + 3 * t) * w) // q) % q, diff // q % q)


def scaled_trials():
    for n in (17, 41, 77, 161, 257):
        state = [1, 0, 0, 0]
        for j in range(64):
            assert (state[1] - state[3]) % n == skew(n, j)
            state = [(3 * state[i] + state[i - 1]) % n for i in range(4)]
    wheel = int(fmpz.primorial_ui(1024))
    cases = walk = binary = both = 0
    for power in (31, 61, 127, 251):
        for t in range(256):
            n = 1 + ((2 + 3 * t) << power)
            if gcd(n, wheel) > 1:
                continue
            a = gcd(n, skew(n))
            b = gcd(n, pow(2, E, n) - 1)
            assert n % a == n % b == 0
            cases += 1
            walk += 1 < a < n
            binary += 1 < b < n
            both += 1 < a < n and 1 < b < n
    print("Scaled survivors, walk factors, binary factors, both", cases, walk, binary, both)


@ctx.workprec(112)
def ceilings():
    cutoff = arb(STOP - 1)
    scale = 64
    bins = [1]
    factors = fmpz(E).factor()
    for p, e in factors:
        offsets = [(int(p)**(j * scale)).bit_length() - 1 for j in range(int(e) + 1)]
        new = [0] * (len(bins) + offsets[-1])
        for offset in offsets:
            for i, count in enumerate(bins):
                new[i + offset] += count
        bins = new
    assert sum(bins) == prod(int(e) + 1 for _, e in factors)
    step = arb(2).root(scale)
    ratio = step**len(factors)
    total = arb(0)
    for i, count in enumerate(bins):
        if count:
            lo = step**i
            hi = lo * ratio
            if hi < 29:
                continue
            naive = hi / (29 * cutoff)
            spaced = 2 / cutoff + 2 * (1 + hi * naive).log() / lo
            harmonic = 2 * (1 + (hi / 29).log()) / (lo - 3)
            total += count * min(naive, spaced, harmonic)
    print("All-order divisors, log gain, gain", sum(bins), float(total), float(total.exp()))
    assert 5**29 < 2**68 and total.exp() < arb("1.209")


if __name__ == "__main__":
    ctx.threads = 1
    clock = process_time()
    before = shift_mask()
    special = special_multipliers()
    start = process_time()
    result = projection()
    print("Scan counts, CPU seconds", result[:3], round(process_time() - start, 3), flush=True)
    assert result[:2] == (1_221_841, 170_190)
    rows = result[-1]
    assert len(rows) == 126 and not any(t in special for t, _ in rows)
    assert sorted(((t, q) for t, q in rows if selected(before, t)), key=lambda v: v[1]) == HITS
    start = process_time()
    assert independent_projection() == result
    print("Second enumeration CPU seconds", round(process_time() - start, 3), flush=True)
    checked_mask(before)
    print("Records and mask SHA-256", sha256(b"".join(pack("<IQ", *r) for r in HITS)).hexdigest(),
          MASK_SHA)
    projected_checks(rows)
    scaled_trials()
    ceilings()
    print("Total CPU seconds", round(process_time() - clock, 3))
