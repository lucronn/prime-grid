"""Untwisted cyclic masks, including zero strides and signed tape controls."""

from collections import Counter
from fractions import Fraction as F
from functools import reduce
from itertools import accumulate, product
from math import gcd
from operator import xor
from random import Random

from flint import ctx, nmod_poly

from quadratic_line_radius_bilateral import positive_parity


LENGTHS = (170, 84, 42, 20, 10, 4)
EDGES = tuple(accumulate(LENGTHS, initial=0))
HIGH = (tuple(range(1, 330, 2))+tuple(range(330, 453)),
        *(tuple(range(i, j)) for i, j in zip(EDGES, EDGES[1:])))
HALF = tuple(i//2 for i in EDGES)
WINDOWS = tuple(tuple(range(i, i+288)) for i in HALF)
MOVING = (WINDOWS[0], *(tuple(range(i, j))+tuple(range(i+288, j+288))
                        for i, j in zip(HALF, HALF[1:])))
Z = nmod_poly([0, 1], 2)


def polynomial(row):
    return sum((Z**i for i in row), nmod_poly([], 2))


def binary_power(exponent, modulus):
    value = nmod_poly([1], 2)
    for bit in bin(exponent)[2:]:
        value = value**2 % modulus
        if bit == "1":
            value = value*Z % modulus
    return value


def first_row():
    row = polynomial(HIGH[0])
    assert row*(1+Z)**2 == Z+Z**330+Z**453+Z**454
    for left, right, run in zip(EDGES, EDGES[1:], HIGH[1:]):
        assert polynomial(run)*(1+Z) == Z**left+Z**right
    # A nontrivial power after removing a small prime proves that
    # every root of this irreducible factor has a forbidden order.
    constant, factors = row.factor()
    rebuilt = nmod_poly([int(constant)], 2)
    report = []
    for factor, multiplicity in factors:
        rebuilt *= factor**multiplicity
        if factor.degree() == 1:
            report.append((str(factor), multiplicity))
            continue
        d = factor.degree()
        order = 2**d-1
        assert binary_power(order, factor) == 1
        witness = None
        for p in range(3, 2**20, 2):
            if order % p:
                continue
            while order % p == 0:
                order //= p
            if binary_power(order, factor) != 1:
                witness = p
                break
        report.append((d, multiplicity, witness))
    assert rebuilt == row
    print("First-row factors (degree, multiplicity, excluded prime)", report)


def windows():
    source = polynomial(WINDOWS[0])
    assert source == (Z+1)**31*(Z**2+Z+1)**32*(Z**6+Z**3+1)**32
    for i, row in enumerate(MOVING[1:]):
        assert polynomial(row) == (Z**HALF[i]+Z**HALF[i+1])*source
    old = [sum(1 << j for j in row) for row in HIGH]
    new = [sum(1 << j for j in row) for row in MOVING]
    for mask in range(128):
        chosen = [i for i in range(7) if mask >> i & 1]
        assert reduce(xor, (old[i] for i in chosen), 0).bit_count() == (
            reduce(xor, (new[i] for i in chosen), 0).bit_count())
        # All possible window replies, including searches that stop early.
        diff = mask ^ ((mask << 1) & 127)
        assert (mask & -mask) == (diff & -diff)
    slots = [len(row)*6*2048 for row in MOVING]
    assert max(i+(s-1).bit_length() for i, s in enumerate(slots, 1)) == 23
    edge_cost = max(part+s-1 for part, s in zip(accumulate(slots), slots))
    independent = max(i*slots[0]+s-1 for i, s in enumerate(slots, 1))
    cached = max((edge+288)*6*2048+s-1 for edge, s in zip(HALF, slots))
    assert edge_cost == 7_716_863
    print("Window masks, sizes, visits (updated, independent, cached)",
          128, slots, edge_cost, independent, cached)


def bounds():
    m = 1_190_000
    theta = (2**28-2**26)//4-F("2.072")*(2**14+2**13)
    count = theta/(28*F(".693148"))-F(".00003714")*2**28
    assert count > m
    assert 47_641_987+29*m+1 < 82_292_758-27
    assert m+1 < 2**21 and F(m, 8192) < 210*F(".693147")
    assert 2*(2**210+1)+1 < 2**212
    assert m-21-212 > 1_189_000
    assert 2*396000-1_189_000 <= -396000
    assert 6*127 < 2**10 and 453*2048 < 2**20
    assert 82_292_758-47_641_987-2*17_325_280 == 211
    assert 8*320*10**9*365*86400 < 2**67
    cap, mean, defect = F("2.75e-6"), F(".141285")/2**20, F(".0000077")
    relative = (cap/mean-1)*(1+2047*defect)/2048
    empty = relative/(1+relative)
    print("Usable primes lower, empty bound per group and all six",
          int(count), float(empty), float(empty**6))


def rotate(bits, width, step):
    step %= width
    return (bits >> step) | ((bits & ((1 << step)-1)) << (width-step))


def shifted_sum(bits, width, step, indices):
    return reduce(xor, (rotate(bits, width, i*step) for i in indices), 0)


def binary_rank(rows):
    basis = {}
    for row in rows:
        while row:
            top = row.bit_length()-1
            if top not in basis:
                basis[top] = row
                break
            row ^= basis[top]
    return len(basis)


def cyclic_rank(bits, width):
    return binary_rank(rotate(bits, width, i) for i in range(width))


def crt(r, t, h):
    return r+7*((t-r)*pow(7, -1, h) % h)


def residue_tape(bits, r, h):
    return sum(((bits >> crt(r, t, h)) & 1) << t for t in range(h))


def packed_polynomial(mask, width):
    return nmod_poly([(mask >> j) & 1 for j in range(width)], 2)


def miniature(exponent, h, stats):
    q = 7*h
    x = 2**exponent
    labels = [(x-1)**2-x*((1+2*j+q) % (2*q)-q)**2 for j in range(q)]
    tape = sum(positive_parity(value) << j for j, value in enumerate(labels) if value > 0)
    assert all((tape >> j & 1) == (tape >> (q-1-j) & 1) for j in range(q))
    clean = [(a, u, v) for a, u, v in product(range(7), repeat=3)
             if all(labels[(a+i*u+j*v) % 7] % 7 for i, j in product(range(2), repeat=2))]
    selected = Random(230453+exponent).sample(clean, 4)
    for a, u, v in selected:
        residues = [a, (a+u) % 7, (a+v) % 7, (a+u+v) % 7]
        slices = [residue_tape(tape, r, h) for r in residues]
        union_rank = binary_rank(rotate(s, h, t) for s in slices for t in range(h))
        polys = [packed_polynomial(s, h) for s in slices]
        modulus = Z**h+1
        assert union_rank == h-reduce(lambda f, g: f.gcd(g), polys, modulus).degree()
        stats["cubes"] += 1
        stats["nonempty"] += bool(union_rank)
        for b in range(h):
            order = h//gcd(h, b)
            high = crt(0, 4*b, h)
            low = (crt(u, b, h), crt(v, 2*b, h))
            # Mask on a delta input and on the actual tape.
            impulse, word = 1, tape
            for direction in low:
                impulse ^= rotate(impulse, q, direction)
                word ^= rotate(word, q, direction)
            low_poly = sum(p*Z**((-i*b) % h) for i, p in enumerate(polys))
            assert low_poly % modulus == packed_polynomial(residue_tape(word, a, h), h)
            prefix = shifted_sum(word, q, high, range(1, order, 2))
            double = shifted_sum(word, q, 2*high, range(1, order, 2))
            endpoints = [shifted_sum(double, q, high, (1, 330, 453, 454))]
            endpoints += [shifted_sum(prefix, q, high, (i, j))
                          for i, j in zip(EDGES, EDGES[1:])]
            base = shifted_sum(word, q, high, WINDOWS[0])
            translated = [rotate(base, q, high*i) for i in HALF]
            endpoints += [base, *(left ^ right for left, right in zip(translated, translated[1:]))]
            for number, (row, boundary) in enumerate(zip(HIGH+MOVING, endpoints)):
                folded = [i % order for i in row]
                response = shifted_sum(word, q, high, folded)
                assert response == boundary
                stats["prefix full shifts"] += q
                actual = residue_tape(response, a, h)
                direct = reduce(xor, (rotate(slices[i], h, (4*j+i)*b)
                                      for j in row for i in range(4)), 0)
                assert actual == direct
                stats["permitted starts"] += h
                rank = cyclic_rank(actual, h)
                high_poly = nmod_poly([], 2)
                for j in set(folded):
                    if folded.count(j) % 2:
                        high_poly += Z**((-4*b*j) % h)
                assert rank == h-(low_poly*high_poly).gcd(modulus).degree()
                assert rank <= union_rank
                stats["lost beyond constant"] += rank+1 < union_rank
                masked = shifted_sum(impulse, q, high, folded)
                degree = polynomial(row).gcd(Z**order+1).degree()
                assert cyclic_rank(masked, q) == q-(q//order)*degree
                stats["operators"] += 1
                stats["extra high roots"] += degree > 1
                if number in (0, 7):
                    stats["extra first row roots", number] += degree > 1
                if b and rank and rank+1 < union_rank:
                    stats["partial loss"] += 1


if __name__ == "__main__":
    ctx.threads = 1
    first_row()
    windows()
    bounds()
    totals = Counter()
    for a, period in ((9, 11), (11, 13), (13, 15)):
        miniature(a, period, totals)
    print("Signed controls", dict(totals))
