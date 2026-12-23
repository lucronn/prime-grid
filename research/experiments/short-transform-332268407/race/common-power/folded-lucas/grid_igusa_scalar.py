"""Test linear recurrences for isolated probes and exact exponent predictors."""
from math import isqrt, lcm
from time import process_time

from flint import ctx, fmpz
import numpy as np

from grid_sphere_sections import TARGET, residues
from grid_translate_family import R
from grid_run_theta import odd_pairs


def rank(rows):
    basis = {}
    for row in rows:
        while row:
            pivot = row.bit_length()-1
            if pivot not in basis:
                basis[pivot] = row
                break
            row ^= basis[pivot]
    return len(basis)


def hankel(sequence, start, length):
    packed = sum(int(bit) << i for i, bit in enumerate(sequence[start:]))
    mask = (1 << length)-1
    return rank((packed >> j) & mask for j in range(length))


def isolated():
    checks = 0
    for r in range(2, 9):
        length = 1 << r
        histogram = np.array([row for _, row in residues(length, range(2*length))])
        assert not histogram[length:].any()
        assert histogram[length-1].all()
        for shift in (0, 1, length//4):
            a = histogram[:, (shift+length//4) % length]
            b = histogram[:, (shift+3*length//4) % length]
            for seq, order in ((a, length), (b, length), (a ^ b, length//2)):
                for start in (0, length//4):
                    assert hankel(seq, start, length) == order-start
                    checks += 1
        if r == 8:
            print("Precision, last one in each class and in XOR",
                  r, np.flatnonzero(a)[-1], np.flatnonzero(b)[-1], np.flatnonzero(a ^ b)[-1])
    assert checks == 126
    print("Scalar Hankel checks", checks)
    assert TARGET == R+26 and TARGET.bit_length() == 28
    assert R-2 > TARGET.bit_length()
    print("Single-bit and XOR orders from depth zero, as exponents", R, R-1)


def witnesses(r, b):
    """Preserve one odd valuation at a 7 mod 8 prime for every label at r."""
    limit = isqrt(2 << (2*b))
    e = 2*r+2*b+1
    modulus = 1
    entries = []
    parity = [0, 0]
    for j in range(-limit, limit+1):
        z = 1+(j << r)
        if j % 2 == 0 or z % 3 == 0:
            continue
        n = (1 << e)-z*z
        parity[(j % 4)//2] ^= odd_pairs(n)
        p, v = next((int(q), a) for q, a in fmpz(n).factor() if q % 8 == 7 and a % 2)
        step = (p-1)//2*p**v
        assert step % 2 and pow(2, step, p**(v+1)) == 1
        modulus = lcm(modulus, step)
        entries.append((j, p, v))
    assert entries
    return entries, modulus, parity


def verify_zero(r, b, entries):
    d = 2*r+2*b-1
    assert r >= 2*b+2 and d < 3*r
    for j, p, v in entries:
        assert d > p
        modulus = p**(v+1)
        n = (pow(2, d+2, modulus)-(1+j*pow(2, r, modulus))**2) % modulus
        assert n and n % (p**v) == 0


def repeat_binary(r, modulus):
    """Insert many copies of the highest one bit while retaining the suffix."""
    order = 1
    for p, a in fmpz(modulus).factor():
        order = lcm(order, (int(p)-1)*int(p)**(a-1))
    assert pow(2, order, modulus) == 1
    # Use 2*order extra ones. Evaluate the enlarged word only modulo each witness.
    width = r.bit_length()
    extra = 2*order
    remainder = (r+(pow(2, extra, modulus)-1)*(1 << width)) % modulus
    assert remainder == r % modulus
    return extra


def progression():
    count = 0
    for r, b in ((4, 1), (6, 2), (7, 2), (8, 3), (9, 3), (10, 4)):
        entries, modulus, parity = witnesses(r, b)
        assert sum(parity) == 1
        other = r+2*modulus
        verify_zero(other, b, entries)
        count += len(entries)
        print("Base exponent, width, original parities, all-zero exponent bits",
              r, b, parity, other.bit_length())
        if (r, b) == (4, 1):
            extra = repeat_binary(r, modulus)
            print("Pumped leading ones", extra)
            assert extra < 10**7
            enlarged = r+(((1 << extra)-1) << r.bit_length())
            assert enlarged > other and enlarged % 2 == r % 2
            verify_zero(enlarged, b, entries)
    assert count == 40
    print("Preserved prime powers", count)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Use assertions")
    ctx.threads = 1
    start = process_time()
    isolated()
    progression()
    print("CPU seconds", round(process_time()-start, 3))
