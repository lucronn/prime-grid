"""Conjugate poles of the dyadic theta-normalized progression section."""

from math import gcd, isqrt, prod
from time import process_time

from flint import arb, ctx, fmpz

from proth_diffusion_walk import EXPONENT


def section_bits(limit):
    """The binary product U(q) W(q)^4, packed in increasing degree."""
    even = 0
    odd = []
    for a in range(1, isqrt(limit)+1):
        if a % 3 == 0:
            continue
        if a % 2:
            odd.append(a*a)
        else:
            even |= 1 << (a*a)
    product = 0
    for square in odd:
        product ^= even << square
    return product.to_bytes((product.bit_length()+7)//8, "little")


def conjugate(bits, m, a, depth):
    """Return Q^(m/8) H_(a^2)/Theta_a for Q=q^(2m), through Q^depth after division."""
    shift = m//8
    first = -(a*a//(2*m))
    terms = 0
    for k in range(first, depth+1):
        n = a*a+2*m*k
        if (bits[n//8] >> (n % 8)) & 1:
            terms |= 1 << (shift+k)
    # Theta_a/q^(a^2) has nonconstant exponents m*t^2/2 +/- a*t.
    bound = shift+depth
    divisor = 1
    t = 1
    while m*t*t//2-a*t <= bound:
        for index in (m*t*t//2-a*t, m*t*t//2+a*t):
            if index <= bound:
                divisor |= 1 << index
        t += 1
    result = 0
    while terms:
        low = terms & -terms
        index = low.bit_length()-1
        if index > bound:
            break
        terms ^= divisor << index
        result |= low
    return result


def conjugate_checks():
    depth = 64
    for j in (4, 6, 8, 10, 12):
        m = 1 << j
        bits = section_bits((m//2)**2+2*m*depth)
        shift = m//8
        trace = 0
        entries = {}
        unit = 1
        for _ in range(m//4):
            a = min(unit, m-unit)
            row = conjugate(bits, m, a, depth)
            entries[a] = row
            trace ^= row
            unit = 5*unit % m
        assert len(entries) == m//4 and unit == 1
        assert any(entries[a] != entries[m//2-a] for a in entries)
        assert trace
        for h in range(min(depth+1, m//2-1)):
            n = 1+2*m*h
            target = n % 24 == 17 and prod(e+1 for _, e in fmpz(n).factor()) % 4 == 2
            assert (entries[1] >> (h+shift)) & 1 == target
        print("Level, conjugates, first nonzero trace power of Q",
              j, len(entries), (trace & -trace).bit_length()-1-shift)


def mul(left, right, modulus=None):
    x, y = left
    u, v = right
    a, b = x*u+17*y*v, x*v+y*u
    if modulus:
        return a % modulus, b % modulus
    return a, b


def power(base, exponent, modulus=None):
    result = (1, 0)
    while exponent:
        if exponent % 2:
            result = mul(result, base, modulus)
        base = mul(base, base, modulus)
        exponent //= 2
    return result


def reduction_index(j):
    root = arb(17).sqrt()
    unit = 33+8*root
    log_z = (2*(4+root)).log()+(j-2)*((3+root)/2).log()
    position = (log_z-arb(2).log()*j/2)/unit.log()
    k = int(position.floor().unique_fmpz())
    assert k <= position < k+1
    return k


def exponent_choice(j):
    k = reduction_index(j)
    # 1/2 is represented by 9 modulo 17.
    pair = mul((8, 2), power((3*9, 9), j-2, 17), 17)
    pair = mul(pair, power((33, -8), k, 17), 17)
    if pair[1] == 0:
        k += 1
        pair = mul(pair, (33, -8), 17)
    assert pair[1]
    return k, pair[1]


def spaced_valuations():
    """Force different root valuations of one common polynomial."""
    total = 0
    for j in range(18, 37, 2):
        m = 1 << j
        root = 1
        for power in range(3, j+1):
            if (root*root-17) % (1 << (power+1)):
                root += 1 << (power-1)
        assert (root*root-17) % (2*m) == 0
        rows = []
        for u in range(1, isqrt(m)//16+1, 2):
            if gcd(u, 51) != 1:
                continue
            n = 17*u*u
            b = min(root*u % m, -root*u % m)
            assert n < m and n % 24 == 17 and (n-b*b) % (2*m) == 0
            assert prod(e+1 for _, e in fmpz(n).factor()) % 4 == 2
            rows.append((b, (n-b*b)//(2*m)))
        rows.sort()
        assert len(rows) > isqrt(m)//64
        for (a, first), (b, second) in zip(rows, rows[1:]):
            assert b-a >= isqrt(m) and first > second
        total += len(rows)
    print("Distinct valuation witnesses across ten levels", total)


def prime_valuations():
    """Check distinct leading exponents from primes modulo 24."""
    for j in (8, 10, 12, 14, 16):
        m = 1 << j
        roots = {b*b % (2*m): b for b in range(1, m//2, 2)}
        assert len(roots) == m//4
        by_order = {}
        count = 0
        for n in range(17, 2*m, 24):
            if fmpz(n).is_prime():
                b = roots[n]
                by_order.setdefault((n-b*b)//(2*m), []).append(b)
                count += 1
        for group in by_order.values():
            assert max(group)**2-min(group)**2 < 2*m
        print("Level, prime witnesses and distinct valuations", j, count, len(by_order))

    # Theorem 1.2 of Bennett et al., modulus 24, at x=2m.
    j = EXPONENT-1
    log_x = (j+1)*arb(2).log()
    assert j+1 >= 33 and 2**33 > 8*10**9
    assert 1/arb(8)-1/(160*log_x) > 1/arb(9)
    assert 9*log_x < 2**31
    print("Target prime-witness term count exceeds two to", j-60)


def pole_checks():
    small = [(4, 1, 17), (6, 5, 89), (8, 1, 257), (10, 5, 1049),
             (12, 11, 4217), (14, 3, 81929), (16, 1, 65537)]
    for j, a, n in small:
        m = 1 << j
        b = m//2-a
        assert fmpz(n).is_prime() and n % 24 == 17
        assert (n-b*b) % (2*m) == 0 and b*b-n > a*a
    checks = 0
    for j in range(18, 1025, 2):
        m = 1 << j
        k, residue = exponent_choice(j)
        x, y = mul((8, 2), power((3, 1), j-2))
        x, y = mul((x, y), power((33, -8), k))
        x, rx = divmod(x, 1 << (j-2))
        y, ry = divmod(y, 1 << (j-2))
        assert not rx and not ry and y % 17 == residue
        a = abs(x)
        b = m//2-a
        n = 17*y*y
        assert n == m+a*a and n % 24 == 17 and 0 < a < m//9
        assert 0 < b < m//2 and (b*b-n) % (2*m) == 0 and b*b-n > a*a
        subgroup_modulus = 1 << (j//2+8)
        assert 4*a <= subgroup_modulus <= m//2
        assert b*b-n > (m//2-3*a)**2
        checks += 1
    print("Direct prime witnesses, exact Pell witnesses", len(small), checks)
    j = EXPONENT-1
    k, residue = exponent_choice(j)
    assert j % 2 == 0 and j >= 18
    assert 3*(1 << 26) < 1 << 28 and j-1 > 28
    print("Target j, inverse-unit power, y mod 17, degree exponent, affine deficit exponent",
          j, k, residue, j-2, j//2+6)
    print("Elementary term count exceeds two to", j//2-6)


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 128
    started = process_time()
    conjugate_checks()
    spaced_valuations()
    prime_valuations()
    pole_checks()
    print("CPU seconds", round(process_time()-started, 4))
