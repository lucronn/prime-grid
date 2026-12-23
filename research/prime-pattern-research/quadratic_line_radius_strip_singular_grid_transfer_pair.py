"""Exact cubic and signed cell transport across two power-of-two heights."""

from fractions import Fraction
from math import isqrt

from quadratic_line_radius_strip_singular_grid_transfer import ordinary_unit, shifts

L = 332_192_807
S = 31
R = 1 << (S-3)
M = R//128


def prime(n):
    return n >= 2 and all(n % i for i in range(2, isqrt(n)+1))


def trace(q, modulus, w=1, height=59):
    # V_q(w,2^height) from powers of the two-term recurrence.
    norm = pow(2, height, modulus)

    def product(left, right):
        a, b, c, d = left
        e, f, g, h = right
        return tuple(x % modulus for x in (a*e+b*g, a*f+b*h, c*e+d*g, c*f+d*h))

    A = (w, -norm, 1, 0)
    result = (1, 0, 0, 1)
    for digit in bin(q)[2:]:
        result = product(result, result)
        if digit == '1':
            result = product(result, A)
    return (result[0]+result[3]) % modulus


def heights():
    answer = []
    start = (2*L+4*M+4096)//59
    for q in range(start+1, start+100_001):
        if q % 24 == 7 or not prime(q):
            continue
        early = 59*q-4*M
        if prime(early):
            answer.append(q)
            if len(answer) >= 3:
                slack = 2*(59*answer[-3]-4*M)-early+2-2*L
                if slack > 0:
                    print('Integers tried, paired prime multipliers', q-start, answer[-3:])
                    return answer[-3:]
                print('Rejected triple and size slack', answer[-3:], slack)
    raise AssertionError('No three eligible height pairs')


def cells(q, offsets):
    early = 59*q-4*M
    late = 59*q
    assert min(early, late) > 2*L
    assert (early-1)//2 >= R+2*S+6
    w = trace(q, 9*(1 << S))
    sign = 1 if w % 12 in (1, 11) else -1
    assert w*w % (1 << S) == 1 and sign == (-1)**(q//4)
    later9 = w*w % 9
    earlier9 = later9*pow(4, M, 9) % 9
    assert later9*pow(4, 1-(late-1)//2, 9) % 9 == earlier9*pow(4, 1-(early-1)//2, 9) % 9
    earlier2 = [pow(9, -offset, 1 << S) for offset in offsets]
    assert all(x % 16 == 1 for x in earlier2)
    assert len(earlier2) == len(set(earlier2)) and 1 in earlier2
    print('q, early, late, sign, actual squares mod nine early and late',
          q, early, late, sign, earlier9, later9)
    return earlier2


def price(low, high, count):
    H = high+2
    a = (H+6)//3
    assert H < 3*a-3 and a > 61
    assert 2*low-high+2 > 2*L
    p, z = H-a-1, a-2
    floor = (low+2)//2-S-4
    proof_floor = (low+2)//2-a-4
    assert proof_floor > 100_000_000 and floor > proof_floor
    print('Cell count, H, a, coarse and proof supply floor, size slack',
          count, H, a, floor, proof_floor, 2*low-high+2-2*L)
    for linear in (0, Fraction(1, 1000)):
        days = (2*(2*p+z)*Fraction('.0066899224')+(8*p+3*z)*linear)/86400
        print('Proof and replay days, residual', float(days), float(290-days))


if __name__ == '__main__':
    unit = ordinary_unit(128)
    offsets = shifts(unit, R, M)
    print('Shift indices', [v//M for v in offsets])
    qs = heights()
    answers = [cells(q, offsets) for q in qs]
    assert answers[0] == answers[1] == answers[2]
    print('Earlier squares mod 2^31', answers[0])
    for delta, count in ((4*M, len(offsets)), (0, 1)):
        price(59*min(qs)-delta, 59*max(qs)-delta, count)
