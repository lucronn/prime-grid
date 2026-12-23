"""Two signed responses of the same upper paths, at shifts one and nine."""

from collections import Counter
from math import isqrt
from time import process_time

from flint import ctx

from proth_diffusion_bands import blocks, radix_rows
from proth_diffusion_cartier import monomials, multiply
from proth_diffusion_slope import direct
from proth_eta import EXPONENT
from proth_eta_paths import substitute


def response(d, e, height, signed):
    """Negative first operands use the infinite two's complement convention."""
    start = e if signed else d
    return sum(1 << u for u in range(start, height+1) if not (u-d) & (u-e))


def check_theta(size):
    """Check the two specializations by expanding the powers of L and 1+L."""
    row = radix_rows(size)
    ell_squared = sum(1 << (2 << j) for j in range(size.bit_length()))
    for shift, root in ((1, ell_squared), (3, 1 ^ ell_squared)):
        result = 1
        power = 1
        for x in range(1, size):
            power = multiply(power, root, size)
            for a in monomials(row(x)):
                if 4*a-3*x < size:
                    result ^= power << (4*a-3*x)
        radius = isqrt(size)+1
        theta = sum(1 << (4*i*i+shift*i) for i in range(-radius, radius+1)
                    if 4*i*i+shift*i < size)
        assert substitute(result % (1 << size), size) == theta
        print("Theta shift, coefficients checked", shift, size)


def check_rows(m, height):
    base = 1 << (m-4)
    assert height < base
    limit = height*base
    row = radix_rows(limit)
    counts = Counter()
    boundary = []
    for x in range(1, limit+1):
        for a in monomials(row(x)):
            if 4*a-3*x >= limit:
                break
            pair = blocks(x, a, base)
            if pair:
                counts[pair] += 1
                if pair == (3, 1):
                    boundary.append((x, a))
    assert boundary == [(base-1, base-1)]

    empty = sum(1 << (sigma//base) for i in range(0, limit.bit_length(), 2)
                if (sigma := 1 << i) >= base)
    rows = []
    for signed in (False, True):
        packed = empty
        for (d, e), count in counts.items():
            if count % 2:
                packed ^= response(d, e, height, signed)
        output = substitute(packed, height+1)
        shift = 9 if signed else 1
        expected = sum((len(direct(shift+(h << m))) % 2) << h
                       for h in range(1, height+1))
        assert output == expected
        rows.append(output)
    for h in range(3, height+1, 3):
        assert (rows[1] >> h & 1) == (0 if h % 9 else rows[0] >> (h//9) & 1)
    bit = counts[2, 1] % 2
    assert bit == 1 ^ ((rows[0] ^ rows[1]) >> 1 & 1)
    print("Exponent, heights, surviving upper pairs, B[2,1]", m, height,
          sum(counts.values()), bit)


def target():
    # If n=p*c with v_p(n)=1 and c a nonsquare modulo q, tau(n)/2 is even.
    for shift, p, q in ((1, 3, 5), (9, 19, 3)):
        residue = (pow(2, EXPONENT, p*p)+shift) % (p*p)
        assert residue and residue % p == 0
        cofactor = (pow(2, EXPONENT, q)+shift)*pow(p, -1, q) % q
        assert pow(cofactor, (q-1)//2, q) == q-1
        print("Target shift, p, n mod p², q, cofactor mod q", shift, p, residue,
              q, cofactor)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    check_theta(512)
    for sample in ((9, 29), (10, 29), (11, 13), (12, 9), (13, 5), (15, 1)):
        check_rows(*sample)
    target()
    print("CPU seconds", round(process_time()-start, 4))
