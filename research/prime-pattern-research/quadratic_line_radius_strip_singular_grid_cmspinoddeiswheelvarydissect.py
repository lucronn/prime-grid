"""Finite dissection, Frobenius rank and square-scaling controls."""

from collections import Counter
from fractions import Fraction
from math import isqrt

from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryrough import ordinary
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarytwist import Z
from theta_decode import Field


def rank(words):
    basis = {}
    for value in words:
        while value:
            pivot = value.bit_length()-1
            if pivot not in basis:
                basis[pivot] = value
                break
            value ^= basis[pivot]
    return len(basis)


def tags(field):
    value = field.power(Z, 51)
    ratio = step = field.power(Z, 408)
    ranks = []
    for start in range(0, 768, 128):
        block = []
        for k in range(start, start+128):
            block.append(value)
            value = field.mul(value, ratio)
            ratio = field.mul(ratio, step)
        for offset in (0, 127):
            assert block[offset] == field.power(Z, 51*(2*(start+offset)+1)**2)
        ranks.append(rank(block))
    assert ranks == [56]*6 and rank([1]*128) == 1
    print("First-row tag ranks", ranks, "constant rank", rank([1]*128))


def triangle(k):
    return k*(k+1)//2


def sections(field):
    beta = field.power(Z, 408)
    assert field.power(beta, 1 << 56) == beta
    limit = 256
    # Consecutive first differences give a reference independent of child powers.
    weights = [1]
    ratio = beta
    for k in range(limit):
        weights.append(field.mul(weights[-1], ratio))
        ratio = field.mul(ratio, beta)
    stats = Counter()
    for depth in range(8):
        size = 1 << depth
        twist = field.power(beta, size)
        for stride in (1, 9, 25):
            direct = [{} for _ in range(size)]
            for k, weight in enumerate(weights):
                index, offset = divmod(stride*triangle(k), size)
                direct[offset][index] = weight
            residues = set()
            for a in range(size):
                lead, offset = divmod(stride*triangle(a), size)
                residues.add(offset)
                child = {}
                for t in range(-limit//(2*size)-1, limit//(2*size)+1):
                    shift = 2*size*t*t+(2*a+1)*t
                    if triangle(a)+size*shift > triangle(limit):
                        continue
                    coefficient = field.mul(weights[a], field.power(twist, shift))
                    index = lead+stride*shift
                    assert index not in child
                    child[index] = coefficient
                    stats["terms"] += 1
                    stats["lost without reflection"] += t < 0
                assert child == direct[offset]
                stats["children"] += 1
            assert len(residues) == size
    assert stats["lost without reflection"]
    print("Jacobi sections", dict(stats))


def square_control():
    # Recompute half-divisor parity independently on each scaled input.
    tested = bad = 0
    for number in range(7, 4096, 24):
        for scale in (5, 11, 25, 55, 7):
            same = ordinary(scale*scale*number) == ordinary(number)
            if scale == 7:
                bad += not same
            else:
                assert same
                tested += 1
    assert bad
    print("Square scaling", tested, "bad prime changes", bad)


def endpoints():
    # Rescale the geometric ratio directly, keeping the old 40-bit envelope.
    n = 1 << 22
    half = n*n//2
    cap = Fraction(1, 1 << 250) / Fraction(3, 1 << 27)
    low = half/(1+cap)**2-Fraction(1, 8)
    high = half*(1+Fraction(6, 1 << 44)/Fraction(27, 128))-Fraction(1, 8)
    assert low//1 == half-1 and high//1 == half+14
    tests = 0
    for n in (2, 4, 8, 16, 32):
        for w in (11, 13, 17):
            step = 96*w*w
            for shift in (-1, 0, 1, 7, 8, 9):
                center = step*(4*n*n+shift)+79
                top = (center-step)//(8*step)
                tape = [center-step*(8*t+1) for t in range(top+1)]
                assert min(tape) > 0 >= tape[-1]-8*step
                roots = range(1, isqrt(center//step)+1, 2)
                assert [tape[triangle(k)] for k in range(len(roots))] == [
                    center-step*r*r for r in roots]
                tests += 1
    print("Tape checks", tests, "production lengths", half, half+15)


if __name__ == "__main__":
    field = Field(56)
    tags(field)
    sections(field)
    square_control()
    endpoints()
