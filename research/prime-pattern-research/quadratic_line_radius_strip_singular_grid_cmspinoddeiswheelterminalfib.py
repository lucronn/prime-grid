"""Two fixed-slope recurrences, exact seed recovery and terminal contraction."""

from collections import Counter
from itertools import permutations
from math import gcd, isqrt

from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelterminalpull import (
    dilate, grid, indices, multiply, norms, positive_pairs, unary,
)
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelterminalslope import canonical, solve


LAST = 5631
LIMIT = 7+24*LAST


def direct(p, a):
    out = 0
    for z in range(1, isqrt(LIMIT//6)+1, 2):
        m = isqrt(LIMIT-6*z*z)
        for sign in (-1, 1):
            for r in range(sign*a*z % p, m+1, p):
                if r % 3:
                    out ^= 1 << ((r*r+6*z*z-7)//24)
    return out


def oriented(p, a):
    # Signed r,z with r-a*z >= 0, taking positive z on the zero line.
    out = 0
    radius = isqrt(LIMIT//6)
    for z in range(-radius, radius+1):
        if z % 2 == 0:
            continue
        for k in range(int(z < 0), (isqrt(LIMIT)-a*z)//p+1):
            r = a*z+p*k
            n = r*r+6*z*z
            if r % 3 and n <= LIMIT:
                out ^= 1 << ((n-7)//24)
    return out


def basis_rows():
    # Direct expansion of X and X^3, using odd squares and the 3-selector.
    euler = sum(1 << ((s*s-1)//24) for s in range(1, isqrt(24*LAST+1)+1, 2) if s % 3)
    phi = unary(4, 1, LAST)
    rows = [multiply(euler, dilate(phi, 2, LAST), LAST)]
    step = dilate(phi, 8, LAST)
    for _ in range((512**2-16)//48):
        rows.append(multiply(rows[-1] << 1, step, LAST))
    return rows


def product(left, right):
    return multiply(left, right, left.bit_length()+right.bit_length())


def frobenius(poly, power):
    return dilate(poly, power, poly.bit_length()*power)


def determinant(rows):
    out = 0
    for columns in permutations(range(len(rows))):
        term = 1
        for row, j in zip(rows, columns):
            term = product(term, row[j])
        out ^= term
    return out


def divide(top, bottom):
    result = 0
    while top and top.bit_length() >= bottom.bit_length():
        i = top.bit_length()-bottom.bit_length()
        result |= 1 << i
        top ^= bottom << i
    return result, top


def recover(seq, size):
    data = [[frobenius(seq[i+j], 4**(size-1-i)) for j in range(size+1)]
            for i in range(size)]
    denominator = determinant(data)
    assert denominator
    result = []
    for j in range(size):
        replacement = [row[:j]+[row[-1]]+row[j+1:] for row in data]
        result.append(determinant(replacement))
    print("Order", size, "denominator", list(indices(denominator)),
          "coefficient quotients and remainders",
          [(list(indices(q)), list(indices(r))) for q, r in (divide(t, denominator) for t in result)])
    return denominator, result


def confirm(seq, solution, start):
    denominator, numerators = solution
    lhs = 0
    scale = 4**(len(numerators)-1)
    for j, v in enumerate(numerators):
        lhs ^= product(frobenius(v, 4**start), frobenius(seq[start+j], scale))
    rhs = product(frobenius(denominator, 4**start), frobenius(seq[start+len(numerators)], scale))
    assert lhs == rhs


def seed(p, a, basis):
    series = direct(p, a)
    assert series == oriented(p, a)
    return solve(series, (p*p-16)//48, basis)


def check_recurrences():
    basis = basis_rows()
    periods = (4, 8, 16, 32, 64, 128, 256)
    three = [seed(p, 3, basis) for p in periods[:-1]]
    solution = recover(three, 2)
    three.append(seed(256, 3, basis))
    for j, p in enumerate(periods[:-2]):
        assert three[j+2] == (three[j] ^ three[j+1]) << (p*p//4)
        assert three[j] & three[j+1] == 0
        confirm(three, solution, j)
    print("Three", [v.bit_count() for v in three])

    one = [seed(p, 1, basis) for p in periods]
    seq = [a ^ b for a, b in zip(one, one[1:])]
    solution = recover(seq, 3)
    one.append(seed(512, 1, basis))
    seq.append(one[-2] ^ one[-1])
    for j in range(4):
        confirm(seq, solution, j)
        p = periods[j]
        u, v, w, target = seq[j:j+4]
        small = w ^ (v << (p*p))
        assert not small & (v << (p*p))
        branches = (u << (9*p*p//4), small << (2*p*p), w << (4*p*p))
        assert target == branches[0] ^ branches[1] ^ branches[2]
        assert target.bit_count() == sum(poly.bit_count() for poly in branches)
        assert target.bit_count() == 2*w.bit_count()-v.bit_count()+u.bit_count()
    for poly, delta in zip(one, seq):
        assert not poly & delta
    print("One", [v.bit_count() for v in one], "differences", [v.bit_count() for v in seq])


def squares(scale, avoid, odd, limit):
    return sum(1 << (scale*i*i) for i in range(1, isqrt(limit//scale)+1, 2 if odd else 1)
               if gcd(i, avoid) == 1)


def check_contraction():
    # The auxiliary identity at -15 counts all exponents, without a slope selector.
    aux = multiply(squares(1, 15, True, LIMIT), squares(15, 1, True, LIMIT), LIMIT)
    assert aux == squares(16, 15, False, LIMIT)
    bad = multiply(squares(1, 1, True, LIMIT), squares(15, 1, True, LIMIT), LIMIT)
    print("Auxiliary bits", LIMIT+1, "unfiltered errors", (bad ^ aux).bit_count())
    stats = Counter()
    for d in (16, 32, 64):
        _, rows = grid(d)
        targets = norms(rows)
        for p in (4, 8, 16, 32, 64):
            bound = 5*max(targets)
            y = squares(3, 1, True, bound)
            j = squares(2*p*p, 15, False, bound)
            odd = squares(2*p*p, 15, True, bound)
            absent = squares(2*p*p, 3, False, bound)
            source, other, wrong = [multiply(y, factor, bound) for factor in (j, odd, absent)]
            # Shift all targets before multiplication and read one common degree.
            shifted = 0
            for n in targets:
                shifted ^= y << (bound-5*n)
            combined = multiply(odd, squares(30*p*p, 1, True, bound), bound)
            assert combined == squares(32*p*p, 15, False, bound)
            pooled = multiply(shifted, combined, bound) >> bound
            parity = 0
            addresses = Counter()
            for n in targets:
                pairs = positive_pairs(n, 1, 6)
                def bit(slope, period):
                    return sum(canonical(r*pow(z, -1, period), period) == canonical(slope, period)
                               for r, z in pairs) % 2
                assert bit(3, p) == (source >> (5*n)) & 1
                assert bit(p-3, 2*p) == (other >> (5*n)) & 1
                stats["omit five"] += bit(3, p) != (wrong >> (5*n)) & 1
                total = 0
                for s in range(1, isqrt(n//(6*p*p))+1, 2):
                    remaining = n-6*p*p*s*s
                    total ^= (other >> (5*remaining)) & 1
                    addresses[remaining] += 1
                assert total == bit(3, 4*p)
                stats["slots"] += 1
                stats["ones"] += total
                parity ^= total
            assert pooled == parity
            stats["pools"] += 1
            stats["odd pools"] += pooled
            stats["all requests"] += sum(addresses.values())
            active = [n for n, count in addresses.items() if count % 2]
            stats["odd requests"] += len(active)
            stats["positive requests"] += sum((other >> (5*n)) & 1 for n in active)
    print("Slope contraction", dict(stats))


def check_general():
    stats = Counter()
    limit = 4087
    for s, t in ((1, 1), (3, 1), (7, 1), (1, 3), (9, 1), (3, 5)):
        g = gcd(s, 3)
        u = s//g
        length = g*u*u+(6//g)*t*t
        slope = u*pow(t, -1, length) % length
        line = squares(g*length, 3, True, limit) if g == 1 else 0
        for p in (4, 8, 16, 32, 64):
            word = odd = 0
            radius = isqrt(limit*length//g)
            last = isqrt(limit*length//(6//g))//p
            for k in range(1, last+1):
                if k % length == 0 or (g == 3 and k % 3 == 0):
                    continue
                residue = slope*p*k % length
                for w in range((residue+radius) % length-radius, radius+1, length):
                    if w % 2 == 0 or (g == 1 and w % 3 == 0):
                        continue
                    n, rem = divmod(g*w*w+(6//g)*p*p*k*k, length)
                    assert not rem and n % 24 == 7
                    if n <= limit:
                        word ^= 1 << n
                        if k % 2:
                            odd ^= 1 << n
            for offset, target in ((0, word ^ line), (p, odd)):
                period = 2*p if offset else p
                a = (s*pow(t, -1, period)+offset) % period
                expected = dilate(direct(period, a), 24, limit-7) << 7
                assert expected == target
                stats["rotated bits"] += (limit-7)//24+1
            stats["line removed"] += line.bit_count()
    print("General", dict(stats))


def signed_root(n, q):
    # One y=1 mod 4 mod q^2 with 3y^2=5n mod 2q^2.
    y, step = 1, 4
    while step < q*q:
        if (3*y*y-5*n) % (4*step):
            y += step
        step *= 2
    assert (3*y*y-5*n) % (2*q*q) == 0
    return y


def check_roots():
    stats = Counter()
    for d in (16, 32, 64):
        _, rows = grid(d)
        for h, block, keep in rows:
            t0, t1 = block
            stride = t1-t0
            for q in (4, 8, 16, 32, 64, 128):
                y0 = signed_root(h*h-2*t0*t0, q)
                slope = -10*t0*stride*pow(3*y0, -1, q*q)
                for i, t in enumerate(block):
                    n = h*h-2*t*t
                    y = signed_root(n, q)
                    if stride % q == 0:
                        assert y == (y0+i*slope) % (q*q)
                        stats["affine"] += 1
                    else:
                        stats["beyond stride errors"] += y != (y0+i*slope) % (q*q)
                    if t not in keep:
                        continue
                    expected = [(r, z) for r, z in positive_pairs(n, 1, 6)
                                if (r-3*z) % q == 0 or (r+3*z) % q == 0]
                    total = 0
                    radius = isqrt(5*n//3)
                    for w in range((y+radius) % (q*q)-radius, radius+1, q*q):
                        term = (5*n-3*w*w)//(2*q*q)
                        j = isqrt(term)
                        stats["square checks"] += 1
                        if j*j == term and gcd(j, 15) == 1:
                            assert (w*w-q*q*j*j) % 5 == 0
                            stats["wrong sign at five"] += (w-q*j) % 5 != 0
                            total += 1
                    assert total % 2 == len(expected) % 2
                    if n % 5:
                        assert total == len(expected)
                    stats["clipped roots"] += 1
                    stats["hits"] += total
    print("Signed", dict(stats))


if __name__ == "__main__":
    check_recurrences()
    check_contraction()
    check_general()
    check_roots()
