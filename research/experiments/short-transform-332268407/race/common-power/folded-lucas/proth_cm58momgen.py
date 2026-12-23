"""Prime multipliers with alternating exact failure probabilities."""

from fractions import Fraction
from hashlib import sha256
from math import gcd, isqrt
from re import finditer
from time import process_time

from flint import ctx, fmpz

from proth_cm58renew import weight

M = 332_192_807
FIRST = 3_073
START = 46_995_891
STOP = 66_462_439
SIZE = STOP - START
BASE = FIRST + 6 * START
TRIAL = 21
SPLIT = (31, 37, 47, 59, 61)
PERIODS = (1, 256, 87_000, 1 << 18, 89_088_000)
MASK_HASH = "960b2d24714c210699f6274bdadb12edd2eaac190010e877d72ec1bc9b74392f"


def clear(mask, offset, step):
    mask[offset::step] = bytes(1 + (len(mask) - 1 - offset) // step)


def primes(limit):
    sieve = bytearray(b"\x01") * (limit + 1)
    for p in range(2, isqrt(limit) + 1):
        if sieve[p]:
            clear(sieve, p * p, p)
    return (p for p in range(2, limit + 1) if sieve[p])


def starts(p, exponent=M, first=BASE):
    assert exponent % 2 == 1
    if p in (2, 3, 29) or pow(-58, (p - 1) // 2, p) != 1:
        return
    square = -pow(29 * pow(2, exponent, p), -1, p) % p
    root = int(fmpz(square).sqrtmod(p))
    for sign in (-1, 1):
        offset = (sign * root - first) * pow(6, -1, p) % p
        assert (1 + 58 * pow(4, exponent // 2, p) * (first + 6 * offset)**2) % p == 0
        yield offset


def profiles():
    end = BASE + 6 * (SIZE - 1)
    assert (1 << 28) < BASE < end < (1 << 29)
    assert 29 * (BASE - 6)**2 < (1 << 61) < 29 * BASE**2
    assert 29 * end**2 < (1 << 62) < 29 * (end + 6)**2
    prime = bytearray(b"\x01") * SIZE
    for p in primes(isqrt(end)):
        if p > 3:
            clear(prime, -BASE * pow(6, -1, p) % p, p)
    tags = prime.copy()
    for p in primes(1 << TRIAL):
        for offset in starts(p):
            clear(tags, offset, p)
    for p in SPLIT:
        for offset in starts(p):
            for pos in range(offset, SIZE, p):
                if prime[pos] and weight(START + pos) >= 1 << 139:
                    assert tags[pos] != 1
                    tags[pos] = 2
    print("prime, rough, high", prime.count(1), tags.count(1), tags.count(2))
    assert sha256(tags).hexdigest() == MASK_HASH
    return tags


def incidence(size, bits, trial, top):
    cost = Fraction(0)
    for b in range(trial, top):
        visits = 2 * (1 + (size - 1) // (1 << b)) if b < 29 else 1
        cost += Fraction(2 * visits, b)
    return cost + Fraction(size * bits, top * (1 << top))


def approximation():
    full = incidence(1 << 26, M + 63, 24, 53)
    assert full + Fraction(1, 1 << 100) < Fraction(27, 10)
    wheel = 8 * 3 * 5 * 7 * 29
    allowed = sum(gcd(a, wheel) == 1 and
                  (1 if a % 8 in (1, 3) else -1) * pow(a, 14, 29) % 29 == 1
                  for a in range(wheel))
    assert allowed == 2688 and wheel > 9 * allowed
    lower = (1 << 24) - wheel
    count = (M + 63) // 24
    rho = Fraction(17, 80)
    assert Fraction(lower, lower + 9 * count) > (1 - rho)**9
    tail = Fraction(27, 10) * Fraction(5, 4) * (1 << 140) * rho**65 / (1 - rho)
    assert tail < Fraction(1, 8)
    print("full bound, real tail", float(full), float(tail))


def controls():
    cutoff = 256
    units = [Fraction(1)] * 512
    for p in primes(cutoff):
        for start in starts(p, 19, FIRST):
            for pos in range(start, len(units), p):
                units[pos] *= Fraction(p - 1, p)
    for i, estimate in enumerate(units):
        n = 1 + (29 << 19) * (FIRST + 6 * i)**2
        failure = 1 - Fraction(int(fmpz(n).euler_phi()), n - 1)
        error = Fraction(1, n - 1)
        for p, _ in fmpz(n).factor():
            if p > cutoff:
                error += Fraction(1, int(p))
        for j in (1, 2, 5):
            assert abs(failure**j - (1 - estimate)**j) <= j * error
    print("progression controls", len(units))


def transitions(tags, period):
    stride = period // gcd(period, 6)
    changes = mismatches = 0
    if 2 * stride >= SIZE:
        # At most two indices per residue.
        for pos in range(SIZE - stride):
            changes += tags[pos] + tags[pos + stride] == 3
        mismatches = changes
    else:
        for offset in range(stride):
            events = tags[offset::stride].translate(None, b"\x00")
            changes += events.count(b"\x01\x02") + events.count(b"\x02\x01")
            mismatches += min(events.count(1), events.count(2))
    return changes, mismatches


def independent(tags):
    """Check the critical rows by a forward scan and try direct trial division."""
    prev = changes = paired = 0
    stride = PERIODS[-1] // 6
    rough = []
    for event in finditer(b"[\x01\x02]", tags):
        pos = event.start()
        tag = tags[pos]
        changes += prev != 0 and prev != tag
        prev = tag
        if pos + stride < SIZE and tag + tags[pos + stride] == 3:
            s = BASE + 6 * pos
            assert fmpz(s).is_prime() and fmpz(s + PERIODS[-1]).is_prime()
            high = pos if tag == 2 else pos + stride
            mult = BASE + 6 * high
            assert any((1 + 29 * pow(2, M, p) * mult**2) % p == 0 for p in SPLIT)
            assert weight(START + high) >= 1 << 139
            if paired % 1000 == 0:
                rough.append(BASE + 6 * (pos if tag == 1 else pos + stride))
            paired += 1
    assert changes == 446_024 and paired == 7_003
    for p in primes(1 << TRIAL):
        c = 29 * pow(2, M, p)
        assert all((1 + c * s**2) % p != 0 for s in rough)
    print("forward scan", changes, paired, "direct rough checks", len(rough))


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    controls()
    approximation()
    cost = incidence(SIZE, M + 62, TRIAL, 51)
    omitted = int(256 * cost)
    print("block bound, exceptions", float(cost), omitted)
    tags = profiles()
    for period in PERIODS:
        changes, mismatches = transitions(tags, period)
        stride = period // gcd(period, 6)
        penalty = omitted if 2 * stride >= SIZE else 2 * omitted
        print(period, stride, changes, mismatches, changes - penalty, mismatches - omitted)
    independent(tags)
    print("cpu", process_time() - start)
