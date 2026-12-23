"""An oriented dyadic conic lift and a disk-line test for spin joins."""
from collections import Counter
from functools import cache
from math import gcd, isqrt
from random import Random

from quadratic_line_radius_strip_annulus import (
    advance, ceil_div, determinant, dot, reduce_plane,
)
from quadratic_line_radius_strip_singular_grid_cmcycle import closed_walks, graph
from quadratic_line_radius_strip_singular_grid_cmspinjoin import (
    ideal_count, raw_labels, spin,
)


@cache
def fifths(residue, start, step):
    return tuple(i for i in range(5) if (start+step*i)**2 % 5 == residue)


def scan(norm, m0, bits):
    """Exact progression without any dyadic lifting of the cross coordinate."""
    bound = isqrt(norm)
    base_step = 1 << bits
    stride = 5*base_step
    answers = set()
    for residue in fifths(norm % 5, m0 % 5, base_step % 5):
        start = m0+base_step*residue
        start += stride*ceil_div(-bound-start, stride)
        for m in range(start, bound+1, stride):
            square = (norm-m*m)//5
            if square % 16 == 0:
                u = isqrt(square)
                if u*u == square:
                    answers.add((m, u))
    return answers


def lifted_root(square, bits):
    """Odd square with at least three known bits, oriented to one mod four."""
    g = 1
    for j in range(3, bits):
        if (g*g ^ square) >> j & 1:
            g += 1 << (j-1)
    assert (g*g-square) % (1 << bits) == 0
    return g


def ellipse(base, first, second, norm, counts):
    short, other = reduce_plane(first, second, 1, 0, 1, 1, counts)
    spacing = determinant(short, other)
    bound = isqrt(dot(short, short)*norm)
    assert 2*bound < spacing
    initial = determinant(short, base)
    offset = ceil_div(-bound-initial, spacing)
    if initial+offset*spacing > bound:
        return set()
    counts["lines"] += 1
    m, u = advance(base, other, offset)
    a, b = short
    leading = a*a+5*b*b
    linear = m*a+5*u*b
    discriminant = leading*norm-5*(a*u-b*m)**2
    if discriminant < 0:
        return set()
    root = isqrt(discriminant)
    if root*root != discriminant:
        return set()
    result = set()
    for r in {root, -root}:
        i, rem = divmod(r-linear, leading)
        if not rem:
            x, y = m+a*i, u+b*i
            assert x*x+5*y*y == norm
            counts["negative cross"] += y < 0
            result.add((x, abs(y)))
    return result


def solve(norm, m0, bits, counts):
    """Return all absolute-cross solutions with 4|u, m in the addressed class."""
    step = 1 << bits
    residue = (norm-m0*m0)*pow(5, -1, 2*step) % (2*step)
    if residue:
        order = (residue & -residue).bit_length()-1
        if order < 4 or order % 2:
            counts["local reject"] += 1
            return set()
        s = order//2
        remaining = bits-2*s
        square = residue >> order
        if square % (1 << min(3, remaining+1)) != 1:
            counts["local reject"] += 1
            return set()
        if remaining >= 2 and 1 << (3*(bits-s)) >= 5*norm:
            counts["lattices"] += 1
            g = lifted_root(square, remaining+1)
            u0 = g << s
            carry, rem = divmod(norm-m0*m0-5*u0*u0, 2*step)
            assert rem == 0
            modulus = 1 << remaining
            inverse = pow(m0, -1, modulus)
            x0 = carry*inverse % modulus
            slope = -5*(g+modulus//2)*inverse % modulus
            base = m0+step*x0, u0
            first = step*modulus, 0
            second = step*slope, step >> s
            assert determinant(first, second) == 1 << (3*(bits-s))
            answers = ellipse(base, first, second, norm, counts)
            assert len(answers) <= 2
            for m, u in answers:
                signed_u = u if (u >> s) % 4 == 1 else -u
                x, y = (m-m0)//step, (signed_u-u0)//(step >> s)
                assert (m0*x+5*(g+modulus//2)*y-carry) % modulus == 0
                counts["lost square digit"] += (m0*x+5*g*y-carry) % modulus != 0
            counts["recovered"] += len(answers)
            counts["double"] += len(answers) == 2
            return answers
    counts["fallback"] += 1
    answers = scan(norm, m0, bits)
    counts["fallback solutions"] += len(answers)
    return answers


def direct(norm):
    """Enumerate absolute crosses independently, grouped later by m residue."""
    answers = set()
    for c in range(isqrt(norm//80)+1):
        square = norm-80*c*c
        m = isqrt(square)
        if m*m == square:
            answers.add((m if m % 4 == 3 else -m, 4*c))
    return answers


def exhaustive(k, counts):
    depths = (5, 6, 8) if k <= 8 else (5, 6)
    parities = Counter()
    for t, left in raw_labels(k):
        for v, right in raw_labels(k+1):
            norm = left*right
            expected = direct(norm)
            counts["raw pairs"] += 1
            for bits in depths:
                step = 1 << bits
                observed = set()
                for address in range(1, step//2, 4):
                    m0 = (t*v-2*address) % step
                    answers = solve(norm, m0, bits, counts)
                    assert all(m % step == m0 for m, _ in answers)
                    for m, u in answers:
                        g = gcd(left, right, m, u)
                        if u:
                            bit = int(isqrt(g)**2 == g)
                        else:
                            bit = ideal_count(g)//2 % 2
                        parities[bits, address] ^= bit
                    observed.update(answers)
                    counts["addresses"] += 1
                assert observed == expected
                counts["norm solutions"] += len(observed)

    for bits in depths:
        h = bits-3
        width = 1 << (bits-2)
        walk = closed_walks(graph(h), 2*k+1)[-1]
        logs = {pow(5, i, 1 << bits): i for i in range(width)}
        for w in range(1, 1 << (bits-1), 4):
            slot = logs[w*w % (1 << bits)]
            assert parities[bits, w] == (walk >> slot & 1)
            counts["cone slots"] += 1
            counts["ones"] += parities[bits, w]


def samples(k, rng, counts):
    for _ in range(64):
        first = [rng.choice((-1, 1)) for _ in range(k//2)]
        second = [rng.choice((-1, 1)) for _ in range(k//2)]
        t, a, b = spin(first, False)
        v, c, d = spin(second, True)
        norm = ((4 << k)-t*t)*((8 << k)-v*v)
        m, u = (a*c+5*b*d)//2, abs(a*d-b*c)//2
        assert m*m+5*u*u == norm and m % 4 == 3 and not u % 4
        if u:
            overlap = 0
            for x, y in zip(first, second):
                if x != y:
                    break
                overlap += 1
            if overlap < k//2:
                assert (u & -u) == 1 << (overlap+2)
                counts["cross valuations"] += 1
        for bits in (k-3, k, k+1):
            m0 = m % (1 << bits)
            actual = solve(norm, m0, bits, counts)
            assert actual == scan(norm, m0, bits)
            assert (m, u) in actual
            counts["sampled addresses"] += 1


def double_check():
    counts = Counter()
    for bits in (16, 24):
        step = 1 << bits
        m = -5-step//2-5*step//32
        norm = m*m+80
        first = m, 4
        second = m+step, 4+step//4
        actual = solve(norm, m % step, bits, counts)
        assert actual == {first, second} == scan(norm, m % step, bits)
    print("Synthetic double intersections", dict(counts))


def boundaries():
    from quadratic_line_radius_strip_singular_grid_cmcycle import mobius
    from quadratic_line_radius_strip_singular_grid_cmgram import constants, ord2
    from quadratic_line_radius_strip_singular_grid_cmspinjoin import palindromes

    counts = Counter()
    for k in (2, 4, 6, 8, 10, 12):
        bits = k+2
        size = 1 << bits
        rows = mobius(bits)
        linear, _, scale = constants(size)

        def position(word):
            x = 0
            for _ in range(1+bits//len(word)):
                for e in word:
                    x = rows[x][e == 1][0]
            return scale*x*pow(1+linear*x, -1, size) % size

        left = [(t, w, position(w)) for t, (w, _) in palindromes(k).items()]
        right = [(t, w, position(w)) for t, (w, _) in palindromes(k+1).items()]
        for (t, a, b), w, x in left:
            for (v, c, d), other, y in right:
                m, u = (a*c+5*b*d)//2, (a*d-b*c)//2
                z = (t*v-m)//2
                norm = ((4 << k)-t*t)*((8 << k)-v*v)
                angle = (x-y)*pow(1+20*x*y, -1, size) % size
                assert (u*u*(1+20*angle**2)**2-16*norm*angle**2) % size == 0
                counts["projectors"] += 1
                if u:
                    j = 0
                    while w[j % k] == other[j % (k+1)]:
                        j += 1
                        assert j < 2*k
                    assert ord2(u) == j+2
                    counts["prefix"] += 1
                else:
                    assert set(w+other) == {-1}
                    counts["constant"] += 1
                order = 2*ord2(u)-2
                actual = ord2(t*v-z)
                if order == k:
                    assert t*v == z
                    counts["ties"] += 1
                else:
                    assert actual == min(k, order)
                    counts["extra bit fails"] += order > k
                    if order > k:
                        assert t*v-z == -(1 << k)
                assert (t*v == z) == (w[:k//2-1] == other[:k//2-1] and w[k//2-1] != other[k//2-1])
                assert (t*v-z == -(1 << k)) == (w[:k//2] == other[:k//2])
    print("Product congruence", dict(counts))
    assert counts["extra bit fails"] and counts["ties"]

    rng = Random(122019)
    for k in (16, 24, 32, 48, 96, 192):
        for _ in range(8):
            half = [rng.choice((-1, 1)) for _ in range(k//2)]
            t, a, b = spin(half, False)
            for change in (False, True):
                neighbor = half.copy()
                if change:
                    neighbor[-1] *= -1
                v, c, d = spin(neighbor, True)
                z = (2*t*v-a*c-5*b*d)//4
                assert t*v-z == (0 if change else -(1 << k))
    print("Constructed central checks", 96)

    for k in (4, 6, 8):
        for t, a in raw_labels(k):
            for v, b in raw_labels(k+1):
                for bits in (5, 6, 8):
                    for w in range(1, 1 << (bits-1), 4):
                        costs = Counter()
                        solutions = solve(a*b, (t*v-2*w) % (1 << bits), bits, costs)
                        if costs["double"]:
                            result = []
                            for m, u in sorted(solutions):
                                g = gcd(a, b, m, u)
                                result.append((m, u, (t*v-m)//2, ideal_count(g)))
                            print("Double K, traces, bits, address, solutions", k, t, v, bits, w, result)
                            assert solutions <= direct(a*b)
                            return
    raise AssertionError("No double intersection")


def price():
    k = 166490646
    bits = k-22
    maximum = (3*bits-2*k-8)//3
    first_exception = maximum+1
    known = min(bits-1, 2*first_exception-2)
    assert known > k//2+3
    print("Maximum generic valuation, fallback product bits, raw exponent, first side log",
          maximum, known, k, k//2)


if __name__ == "__main__":
    small = Counter()
    for k in (4, 6, 8, 10, 12):
        exhaustive(k, small)
    print("Complete small populations", dict(small))
    rng = Random(20261219)
    total = Counter()
    for k in (16, 24, 32, 48):
        group = Counter()
        samples(k, rng, group)
        total.update(group)
        print("Sampled K", k, dict(group))
    assert all(total[key] for key in ("lost square digit", "negative cross", "lattices"))
    double_check()
    price()
    boundaries()
