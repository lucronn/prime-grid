"""Test the ten-plane lift on the actual parity pilot's first timed state."""

from hashlib import sha256
from itertools import product
from math import isqrt, prod

from gmpy2 import mpz

from gfn_discovery_parity_grid import LOW, N
from gfn_discovery_parity_schedule import WARM, exponent_head, plan
from gfn_skip_ten_check import convolution
from structure import progression_primes


def distance(word, radix, halo):
    return max(0, min(word, radix-word)-halo)


def controls():
    counts = [0, 0, 0]
    for radix in (4, 6):
        n = 4
        modulus = radix**n + 1
        for vector in product(range(-radix, radix+1), repeat=n):
            counts[0] += 1
            value = sum(d*radix**i for i, d in enumerate(vector)) % modulus
            counts[1] += value == modulus-1
            value = -1 if value == modulus-1 else value
            original = value
            digits = []
            for _ in range(n):
                value, r = divmod(value, radix)
                digits.append(r)
            if original == -1:
                digits = [-1, 0, 0, 0]
            # d_i = y_i + C h_i - h_{i-1} with the sign reversed at zero.
            carry = (sum(d*radix**i for i, d in enumerate(vector))-original)//modulus
            incoming = -carry
            for d, digit in zip(vector, digits, strict=True):
                incoming, rem = divmod(d-digit+incoming, radix)
                assert not rem and abs(incoming) <= 2
            assert incoming == carry
            lower = sum(distance(y % radix, radix, 2)**2 for y in digits)
            energy = sum(d*d for d in vector)
            guard = max(abs(convolution(vector, i)) for i in range(n))
            assert lower <= energy and energy**2 <= n*guard**2
            counts[2] += sum(distance(y % radix, radix, 0)**2 for y in digits) > energy
    assert all(counts)
    print("Small states, exceptional residues, false bounds without halo", *counts)


def inventory():
    primes = progression_primes(1 << 19, (1 << 32)-1)
    for cap in (1_103_626_241, 1_174_929_409, (1 << 31)-1, (1 << 32)-1):
        fields = [p for p in primes if p <= cap][-10:]
        assert len(fields) == 10
        yield cap, prod(fields)
    yield "ideal", 1 << 320


def initial():
    # Any passing digit is smaller than C/4, and the single-term witness
    # occupies less than C/4 too. They cannot differ by a nonzero carry.
    for cap, q in list(inventory())[:2]:
        assert 256*N*q*q < LOW**4
        assert 638**2*q < 9*LOW**2 and 3*4 < 458
        print("Seed guard fails at field cap", cap)


def digits(value, powers, depth):
    """Stream the radix digits least significant first with balanced divisions."""
    if depth <= 4:
        for _ in range(1 << depth):
            value, word = divmod(value, powers[0])
            yield int(word)
        assert not value
        return
    high, low = divmod(value, powers[depth-1])
    del value
    yield from digits(low, powers, depth-1)
    del low
    yield from digits(high, powers, depth-1)


def warm_state(radix, d, exponent, check):
    modulus = mpz(radix)**N+1
    quotient, residue = divmod(mpz(3)**exponent, modulus)
    lift = int(-residue % d)
    value, rem = divmod(residue+lift*modulus, d)
    assert not rem and 0 <= value < modulus-1
    assert modulus % d == 1
    expected = int(value % check)
    assert (d*expected + int((quotient-lift) % check)*int(modulus % check)) % check == pow(3, exponent, check)
    print("Power quotient bits, lift, check residue", quotient.bit_length(), lift, expected)
    return value, expected


def physical():
    candidate = plan()
    radix = int(candidate.radix)
    exponent = int(exponent_head(candidate)[:1+WARM], 2)
    assert candidate.d == 484 and exponent == 0x15E064A8
    halo = 1 << 20
    assert (halo*(radix-1)-radix)**4 > N*(1 << 340)**2
    check = ((1 << 61)-1)*1_000_000_007
    value, expected = warm_state(radix, candidate.d, exponent, check)
    powers = [mpz(radix)]
    while 2**len(powers) < N:
        powers.append(powers[-1]**2)
    assert 2**len(powers) == N
    stream = digits(value, powers, len(powers))
    del value
    reduced = 0
    factor = 1
    lower = 0
    for half in (0, 1):
        digest = sha256()
        energy = 0
        for _ in range(N//2):
            word = next(stream)
            assert 0 <= word < radix
            reduced = (reduced+factor*word) % check
            factor = factor*radix % check
            digest.update(word.to_bytes(20, "little"))
            energy += distance(word, radix, halo)**2
        lower += energy
        print("Half, lower energy, digit hash", half, energy, digest.hexdigest())
    assert next(stream, None) is None and reduced == expected and factor == pow(radix, N, check)
    minimum = isqrt((lower**2-1)//N)+1
    assert (1 << 320) < minimum <= 1 << 340
    print("Necessary half-width", minimum)
    for cap, q in inventory():
        extra = next(i for i in range(1, 64) if q << i >= minimum)
        assert N*(q << (extra-1))**2 < lower**2
        print("Field cap, extra bits, prior width ratio", cap, extra, round(minimum/(q << (extra-1)), 8))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable arithmetic checks")
    controls()
    initial()
    physical()
