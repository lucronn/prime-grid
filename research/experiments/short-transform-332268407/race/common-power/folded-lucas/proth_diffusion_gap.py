"""Uniform Artin-Hasse factors across long binary gaps, with exact checks."""

from itertools import product
from math import comb
from time import process_time

from flint import ctx

from proth_diffusion_cartier import monomials, multiply
from proth_diffusion_ghost import binary_ah, factor, units, valuation
from proth_eta import EXPONENT


def gap(i):
    return 4 if i == 1 else i+4


def arithmetic_checks():
    # Independent exact inverse using the squared central-binomial series.
    length = 521
    values = [comb(2*i, i)**2 for i in range(length)]
    square = [sum(values[j] * values[i-j] for j in range(i+1)) for i in range(length)]
    denom = [1] + [square[i]-16*square[i-1] for i in range(1, length)]
    b = [1]
    for i in range(1, length):
        b.append(-sum(denom[j]*b[i-j] for j in range(1, i+1)))
    a = [v >> (3*n.bit_count()) for n, v in enumerate(b)]
    check, _ = units(16)
    assert all(v % 65536 == check(i) for i, v in enumerate(a))
    odd = limit = 0
    for d in range(3, 260, 2):
        i = valuation(d-1)
        y = (d-1) >> i
        # At 2*(d-1) the error relative to the limit is above 4i.
        assert valuation(a[d] - d*a[2*(d-1)]) == 4*i
        odd += 1
        if 4*d < length:
            assert gap(i) < 12
            assert valuation(a[4*d] - d*a[4]*a[4*y]) == gap(i)
            limit += 1
    print("Independent coefficients, exact odd and limit differences", length, odd, limit)

    compute, lifted = units(40)
    checks = 0
    for y in range(1, 16, 2):
        for i in range(1, 33):
            d = 1+(y << i)
            assert valuation(lifted(d)-d*lifted(1)*lifted(y)) == gap(i)
            if 4*i < 40:
                assert valuation(compute(d)-d*lifted(y)) == 4*i
            checks += 1
    print("40-bit lift cases", checks)


def examples(m):
    """Restore the whole series independently in each binary weight class."""
    size = (29 << (m-3))+1
    _, limit = units(size.bit_length())
    ah = list(monomials(binary_ah(size)))
    leading = {1: 1 << 24}
    exact = {}
    count = 0
    for d in range(1, size, 2):
        w = d.bit_count()
        scale = 8**(w-1)
        if d*scale >= size:
            continue
        count += 1
        data = factor(d, (size+scale-1)//scale, limit, ah)
        if d == 1:
            from proth_diffusion_ghost import weighted
            exact[1] = weighted(data, size)
            continue
        full = sum(1 << (scale*j) for j in monomials(data))
        exact[w] = multiply(exact.get(w, 1), full, size)
        atom = (1 | (1 << (d*scale))) if w < 4 else 1
        leading[w] = multiply(leading.get(w, 1), atom, size)
    answers = {}
    for choice in product((0, 1), repeat=len(exact)):
        series = 1
        for w, all_terms in enumerate(choice, 1):
            series = multiply(series, exact[w] if all_terms else leading[w], size)
        bits = tuple((series >> (u << (m-3))) & 1 for u in (5, 21, 29))
        answers["".join(map(str, choice))] = sum(bits) % 2
    print("Exponent, factors, votes by restored weight", m, count, answers)
    return answers


def weight_three_count(m):
    """Count a sufficient region with H(d) congruent to L(1)^3."""
    start = (2*m+8)//3
    stop = m-1
    middle = (stop-start+1)*(3*(start+stop)-2*(2*m+5))//2
    # For j=m through m+4 use i>=2, then add i=1 for j>=m+1.
    end = sum(2*j-m-6 for j in range(m, m+5)) + 4
    return start, middle + end


def templates():
    bits = 40
    modulus = 1 << bits
    _, limit = units(bits)
    length = 256
    ah = list(monomials(binary_ah(length)))
    checked = 0
    for m in range(12, 27):
        count = 0
        for j in range(2, m+5):
            for i in range(1, j):
                if j + min(gap(i), j-i) < m+5:
                    continue
                count += 1
                d = 1+(1 << i)+(1 << j)
                unit = limit(d)*pow(d, -1, modulus) % modulus
                assert (unit-limit(1)**3) % (1 << (m+5-j)) == 0
                # Compare every required coefficient when the scaled precision fits.
                precision = (29 << m)//d + 1
                if precision <= length:
                    actual = factor(1, precision, lambda _: unit, ah)
                    common = factor(1, precision, lambda _: limit(1)**3, ah)
                    assert actual == common
                    checked += 1
        assert count == weight_three_count(m)[1]
    print("Full template matches and count checks", checked, 15)
    p = EXPONENT-6
    start = (p+2)//2
    assert 2*start+4 >= p+5
    assert 2*(start-1)+4 == p+3
    print("Weight two, first and last index, count", start, p+4, p+5-start)
    m = EXPONENT-9
    first, count = weight_three_count(m)
    print("Weight three, first upper index, guaranteed count, active",
          first, count, comb(m+4, 2))


def common_sections(packed, stride):
    """Check all four parity sections over F2[z,Y] with degree < 32 in each."""
    size = min(stride, 32)
    width = 2*size
    precision = size*width
    cropped = 0
    sections = [0]*4
    for s in range(size):
        for r in range(size):
            if (packed >> (stride*s+r)) & 1:
                power = 1 << (width*s+r)
                cropped |= power
                sections[2*(r % 2)+s % 2] |= power
    mask = sum(((1 << size)-1) << (width*s) for s in range(size))

    def mul(a, b):
        return multiply(a, b, precision) & mask

    diagonal = remainder = 0
    degree = 1
    while degree < size:
        diagonal |= 1 << ((width+1)*degree)
        y = 2*degree
        while y < size:
            remainder |= 1 << (width*y+degree)
            y *= 2
        degree *= 2
    # C=diagonal, H=remainder. Keep original exponents inside each part.
    numerators = (mul(1 ^ remainder, 1 ^ diagonal), mul(diagonal, remainder),
                  mul(remainder, 1 ^ diagonal), mul(diagonal, 1 ^ remainder))
    assert [mul(cropped, part) for part in numerators] == sections
    assert mul(sections[1], sections[0]) == mul(sections[2], sections[3])


def deeper_sections():
    """Check the lowest nonzero ray after dividing out the diagonal factor."""
    length = 1024
    _, limit = units(24)
    ah = list(monomials(binary_ah(length)))
    psi = factor(1, length//2, lambda _: limit(1)**2, ah)
    # Width 2*length prevents carries when multiplying bivariate series.
    width = 2*length
    polynomial = 1
    precision = width*length
    for v in range(2, length):
        scale = 8**(v.bit_count()-1)
        if v*scale >= length:
            continue
        size = (length-1)//(v*scale)+1
        atom = factor(1, size, lambda _: limit(1)*limit(v), ah)
        value = sum(1 << ((v*width+1)*scale*i) for i in monomials(atom))
        polynomial = multiply(polynomial, value, precision)
    ray = 0
    # Read one row at a time to avoid scanning a dense list of huge integers.
    rows = polynomial.to_bytes(precision//8, "little")
    for s in range(length):
        pos = s*width//8
        row = int.from_bytes(rows[pos:pos+width//8], "little")
        assert not (s % 2 and row)
        assert row.bit_length() <= s//2+1
        if s % 2 == 0:
            ray |= (row >> (s//2)) << (s//2)
    assert ray == psi
    for q in (2, 4, 8, 16, 32, 64):
        assert {j % q for j in monomials(ray)} == set(range(q))
        print("Section modulus and rank from the lowest ray", q, q//2)


def block_checks():
    """Keep all weights at d=1+Qv. Compare the bivariate grouping to the full factors."""
    _, limit = units(24)
    for i in range(3, 7):
        q = 1 << i
        p = 2*i-1
        size = (29 << p)+1
        stride = size//q + 1
        ah = list(monomials(binary_ah(stride+1)))
        direct = packed = 1
        active = 0
        largest_weight = 0
        for v in range(1, stride):
            d = 1+q*v
            scale = 8**(v.bit_count()-1)
            if d*scale >= size:
                continue
            active += 1
            largest_weight = max(largest_weight, d.bit_count())
            exact = factor(d, (size+scale-1)//scale, limit, ah)
            actual = sum(1 << (scale*j) for j in monomials(exact))
            direct = multiply(direct, actual, size)

            # Every retained bivariate term has z-degree <= its Y-degree < stride.
            precision = (stride-1)//(v*scale)+1
            alpha = limit(1)*limit(v)
            uniform = factor(1, precision, lambda _: alpha, ah)
            atom = sum(1 << ((stride*v+1)*scale*j) for j in monomials(uniform))
            # A carry out of the low digit would already be beyond the Y cutoff.
            packed = multiply(packed, atom, stride**2)

        common_sections(packed, stride)
        votes = []
        for u in range(1, 30, 2):
            requested = (u << p)-3
            grouped = 0
            for l in range(1, u//2+1):
                r, s = l*q-3, u*q//2-l
                grouped ^= (packed >> (s*stride+r)) & 1
            assert grouped == (direct >> requested) & 1
            if u in (5, 21, 29):
                votes.append(grouped)
        print("Gap, active, max weight, three grouped votes", i, active, largest_weight, votes)
    k = 166_096_403
    assert 13802**4 < 13802**3*10000 + 10000**4
    assert 13802**1000 > 10000**1000 << 464
    print("Block log2 count lower bound", (k-3)*464//1000)
    print("Required bivariate coefficients", sum(u//2 for u in (5, 21, 29)))


if __name__ == "__main__":
    ctx.threads = 1
    begin = process_time()
    arithmetic_checks()
    first = examples(11)
    second = examples(13)
    assert first["000"] == 0 and first["111"] == first["010"] == 1
    assert second["0000"] == 1 and second["1111"] == second["0100"] == 0
    templates()
    block_checks()
    deeper_sections()
    print("CPU seconds", round(process_time()-begin, 4))
