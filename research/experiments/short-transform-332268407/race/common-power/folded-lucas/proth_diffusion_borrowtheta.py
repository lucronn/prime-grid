"""Evaluate small borrow sums independently by triangle shifts and divisor counts."""

from collections import Counter
from math import isqrt
from time import process_time

from flint import ctx, fmpz

from proth_diffusion_bridge import L
from proth_diffusion_scalar import check_zero
from proth_diffusion_shiftfree import PRIMES


HEIGHTS = (1, 3, 5, 7)


def raw(degree):
    """Parity of the positive odd/even two-square count at 1+16*degree."""
    n = fmpz(1+16*degree)
    divisors = int(n.divisor_sigma(0))
    if divisors % 2:
        return sum(e//2 for p, e in n.factor() if p % 4 == 1) % 2
    return (divisors//2) % 2


def requests(n_scale, first, stride):
    """Enumerate n in the specified progression and j from each end toward zero."""
    for n in range(first, 28*n_scale+1, stride):
        for sign in (1, -1):
            for j in range(n-int(sign < 0), -int(sign < 0), -1):
                cost = 64*(n*n-j*j)+4*sign*j
                if cost > 112*n_scale:
                    break
                for c in reversed(HEIGHTS):
                    degree = 16*n_scale*c-cost
                    if degree < 0:
                        break
                    yield degree


def upper_labels():
    """Take the n divisible by N/2 correction, N=2^(L-3)."""
    labels = Counter()
    for c in HEIGHTS:
        for h in range(1, 8*c+1):
            labels[1, 8*c-h] ^= 1
        for sign in (1, -1):
            slope = 8*c-32-sign
            if slope > 0:
                labels[32+sign, slope] ^= 1
    odd = {p for p, bit in labels.items() if bit}
    assert len(odd) == 36
    # Independent enumeration of the shifted arguments at three small scales.
    for n_scale in (1024, 4096, 16384):
        direct = Counter(requests(n_scale, n_scale//2, n_scale//2))
        actual = {1+16*r for r, total in direct.items() if total % 2}
        assert actual == {a*a+32*n_scale*b for a, b in odd}
    return odd


def certify(labels):
    count = 0
    assert (1, 16) in labels and (1, 52) in labels
    # 1+2^(L+6) is a sum of cubes with gcd three between the factors.
    q = (L+6)//3
    assert 3*q == L+6 and q % 2 and q > 2
    assert (pow(2, 2*q, 9)-pow(2, q, 9)+1) % 9 == 3
    assert (1+52*pow(2, L+2, 729)) % 729 in (243, 486)
    for a, b in sorted(labels-{(1, 16), (1, 52)}):
        def residue(modulus):
            return (a*a+b*pow(2, L+2, modulus)) % modulus

        for p in (*PRIMES, 227, 51203):
            if not residue(p) and residue(p*p):
                check_zero(residue, p)
                count += 1
                break
        else:
            raise AssertionError((a, b))
    assert count == 34
    print("Upper boundary certificates", count, "valuation five and cube")


def collisions():
    """All shifts matching the endpoint residue class 1 modulo 512T."""
    extra = Counter()
    for c in HEIGHTS:
        for u in range(1, 6):
            for b in range(u, 16):
                for sign in (1, -1):
                    if b == u and sign == -1:
                        continue
                    coefficient = 4*c-2*b*u+u*u
                    constant = -sign*(b-u)
                    if 128*coefficient+constant >= 0:
                        extra[coefficient, constant] ^= 1
    odd = [(a, b) for (a, b), bit in extra.items() if bit]
    overlap = 0
    for a, b in odd:
        j = 128*a+b
        overlap += 512 <= j < 1536 or 2560 <= j < 3584
    assert (len(odd), overlap) == (87, 41)
    for t in (1, 2, 4, 8):
        actual = Counter(r//(32*t) for r in requests(1024*t*t, 8*t, 8*t) if not r % (32*t))
        assert sum(x % 2 for x in actual.values()) == 2048*t+5
    print("Other odd endpoint residues, overlaps", len(odd), overlap)


def controls():
    for degree in range(2048):
        n = 1+16*degree
        positive = 0
        for j in range(4, isqrt(n)+1, 4):
            a = isqrt(n-j*j)
            positive += a*a == n-j*j
        assert positive % 2 == raw(degree)
    count = 0
    for width, expected in ((4, (1, 1, 1, 1)), (8, (0, 1, 0, 1, 0, 0, 1))):
        result = []
        for j in range(len(expected)):
            t = 1 << j
            w = width*t
            total = 0
            for degree in requests(1024*t*t, w, 2*w):
                total ^= raw(degree)
                count += 1
            result.append(total)
        assert tuple(result) == expected
        print("w/T and parities", width, result)
    print("Direct square checks, divisor requests", 2048, count)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    certify(upper_labels())
    collisions()
    controls()
    print("CPU seconds", round(process_time()-start, 4))

