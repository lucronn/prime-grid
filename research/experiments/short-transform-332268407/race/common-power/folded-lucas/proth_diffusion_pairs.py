"""Exact multiplicity-two contribution, retaining the full target degree."""

from time import process_time

from flint import fmpz

from proth_diffusion_digits import enumerate_active
from proth_diffusion_ghost import units
from proth_eta import EXPONENT


def lucas_sum(m, top, bottom, nonnegative, parity):
    """XOR C(Aa+B,Ca+D) over a of fixed parity with Ea+F >= 0."""
    slopes = top[0], bottom[0], nonnegative[0]
    states = {(top[1], bottom[1], nonnegative[1])}
    for i in range(m.bit_length()):
        following = set()
        for bit in ((parity,) if i == 0 else (0, 1)):
            dt, db, dh = (bit*k for k in slopes)
            for t, b, h in states:
                # Lucas requires every set digit of the lower index in the upper.
                if ((b+db) & 1) and not ((t+dt) & 1):
                    continue
                child = ((t+dt)//2, (b+db)//2, (h+dh)//2)
                following.symmetric_difference_update((child,))
        states = following
    return sum(t >= 0 and b >= 0 and h >= 0 and b & t == b
               for t, b, h in states) % 2


def unequal(m, u):
    F = u-1
    answer = 0
    for v in range(u):
        g = v.bit_count() + (F-v).bit_count()
        # Larger weight a+j=m+g-4a, with j>=1. The lower shift s is odd.
        answer ^= lucas_sum(m, (12, -2*m-3*g-1), (-4, m+g-v.bit_count()-1),
                            (-5, m+g-1), 0)
    return answer


def equal(m, u, overflow):
    total = u-1-overflow
    answer = 0
    for v in range(total//2+1):
        other = total-v
        g = v.bit_count() + other.bit_count()
        if overflow:
            # h=5a-m-g-1 continues to the end and must be odd.
            answer ^= lucas_sum(m, (-8, 2*m+g), (-4, m+g-v.bit_count()),
                                (5, -m-g-1), (m+g) % 2)
        else:
            for parity in (0, 1):
                # The number of permitted c is floor((t-h-1+parity)/2).
                if ((2*m+g-1+parity)//2) % 2:
                    answer ^= lucas_sum(m, (-8, 2*m+g-2-int(v == other)),
                                        (-4, m+g-v.bit_count()-1), (5, -m-g), parity)
    return answer


def above(m, u):
    answer = 0
    for i in range(1, u.bit_length(), 2):
        total = u-(1 << i)-1
        for v in range(total//2+1):
            other = total-v
            g = v.bit_count() + other.bit_count()
            a, rem = divmod(m+g+1, 5)
            if rem:
                continue
            width = m-3*a-1-int(v == other)
            needed = a-v.bit_count()-1
            answer ^= int(needed >= 0 and width >= 0 and needed & width == needed)
    return answer


def repeated(m, u):
    F = u-1
    a, rem = divmod(m-1+F.bit_count(), 4)
    if rem or a % 2 == 0:
        return 0
    low = m-3*a-1
    assert low >= 1
    return ((F & (F >> 1)).bit_count() + max(0, low-2)) % 2


def pair_bits(m, u):
    assert m >= 15 and m % 2 and u in (5, 21, 29)
    return (unequal(m, u), equal(m, u, 0), equal(m, u, 1), above(m, u), repeated(m, u))


def direct(m, u, factors, limit):
    """Meet each leading degree with its exact complement using ordinary integers."""
    b = m-3
    target = u << b
    bits = [0]*5
    for s in range(1, target.bit_length(), 2):
        residual = target-(1 << s)
        for e, d in factors.items():
            if e*2 > residual:
                continue
            partner = factors.get(residual-e)
            if partner is None:
                continue
            if partner == d:
                H = limit(d)*pow(d, -1, 4) % 4
                bits[4] ^= H*(H-1)//2 % 2
            elif s > b:
                bits[3] ^= 1
            elif d.bit_count() != partner.bit_count():
                bits[0] ^= 1
            else:
                t = m-3*d.bit_count()
                carry = ((d >> t) + (partner >> t) == u-2)
                bits[1+carry] ^= 1
    return tuple(bits)


def run():
    _, limit = units(2)
    checks = 0
    for m in range(15, 40, 2):
        factors = {d << (3*(d.bit_count()-1)): d for d in enumerate_active(m+1)}
        for u in (5, 21, 29):
            first = direct(m, u, factors, limit)
            second = pair_bits(m, u)
            assert first == second, (m, u, first, second)
            checks += len(first)
    print("Checked components", checks)
    for m in (27, 93, 1175, 1191, EXPONENT):
        start = process_time()
        bits = [pair_bits(m, u) for u in (5, 21, 29)]
        elapsed = process_time()-start
        first = [int((m+(u-1).bit_count()) % 8 == 0) for u in (5, 21, 29)]
        second = [sum(row) % 2 for row in bits]
        print("m, components, T and T^2 bits, T^2 CPU", m, bits, first, second,
              round(elapsed, 6))
        assert (sum(first)+sum(second)) % 2 == 0
        if m in (1175, 1191, EXPONENT):
            assert first == [1, 0, 0]
            assert bits == [(0, 0, 0, 0, 0), (1, 1, 1, 0, 0), (0, 0, 0, 0, 0)]
        if m != EXPONENT:
            n = 1 + (29 << m)
            if m in (1175, 1191):
                assert fmpz(n).gcd(fmpz.primorial_ui(65536)) == 1
            if m == 1191:
                assert n % 82889 == 0 and pow(3, n-1, n) != 1
            else:
                assert pow(3, n >> 1, n) == n-1


if __name__ == "__main__":
    start_time = process_time()
    run()
    print("CPU seconds", round(process_time()-start_time, 5))
