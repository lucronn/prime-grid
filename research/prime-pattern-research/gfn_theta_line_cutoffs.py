"""Primitive character support on every small two-slot radical filter."""

from itertools import product
from math import isqrt

from gfn_theta_interval_sum import rank
from gfn_theta_line_shared import hankel
from prime_norm_window_wheel_section import poly_gcd


def primitive(r):
    # Only primes and products of two distinct primes occur on the test boards.
    p = next((a for a in range(2, isqrt(r)+1) if r % a == 0), r)
    if p == r:
        return r, (1 << r)-1
    q = r//p
    assert p < q and all(q % i for i in range(2, isqrt(q)+1))
    # Phi_pq(z) Phi_p(z) = Phi_p(z^q).
    dividend = sum(1 << (q*i) for i in range(p))
    divisor = (1 << p)-1
    result = 0
    while dividend:
        s = dividend.bit_length()-divisor.bit_length()
        assert s >= 0
        result ^= 1 << s
        dividend ^= divisor << s
    assert result.bit_length() == 1+(p-1)*(q-1)
    return q, result


def compare(moduli, slots):
    columns = []
    size = sum(moduli)
    for r, j in product(moduli, range(slots)):
        k = 1+3*j
        a = (-pow(k << 20, -1, r)-1)*pow(6, -1, r) % r
        tape = sum(1 << i for i in range(a, 2*size, r))
        columns.append((r, a, tape))
    panel = [(1 << size)-1] + [tape & ((1 << size)-1) for r, a, tape in columns]
    assert rank(panel) == len(panel)
    orders = {r: primitive(r) for r in moduli}
    spectra = {r: [1 << (a % r) if d % r == 0 else 0 for d, a, tape in columns]
               for r in moduli}
    compared = tied = vanished = 0
    for mask in range(1 << len(columns)):
        active = [j for j in range(len(columns)) if mask >> j & 1]
        counts = {r: 0 for r in moduli}
        tape = 0
        for j in active:
            r, _, word = columns[j]
            counts[r] += 1
            tape ^= word
        lower = 0
        for r, h in counts.items():
            if not h:
                continue
            top = all(other == r or other % r or not n for other, n in counts.items())
            p, cyclo = orders[r]
            poly = 0
            for j in active:
                poly ^= spectra[r][j]
            support = cyclo.bit_length()-poly_gcd(cyclo, poly).bit_length()
            bound = (cyclo.bit_length()-1)//(p-1)*((p+h-1)//h-1)
            if top:
                assert support >= bound > 0
                lower += bound
                tied += support == bound
            else:
                vanished += support == 0
        assert bool(lower) == bool(active)
        if mask < 3 or mask % 61 == 0 or mask == (1 << len(columns))-1:
            assert hankel(tape, size) >= lower
            compared += 1
    print("Panel, masks, rank, Hankel controls, tight terms, vanished",
          moduli, 1 << len(columns), len(panel), compared, tied, vanished)
    return vanished


def compare_lists():
    for s in (16, 18, 20):
        prime = composite = None
        for k in range(1, 256, 3):
            n = 1+(k << s)
            if any(n % i == 0 for i in range(2, 56)):
                continue
            a = next((i for i in range(57, isqrt(n)+1, 2) if n % i == 0), None)
            if a is None:
                prime = n
            elif all((n//a) % i for i in range(2, isqrt(n//a)+1)):
                composite = (n, a, n//a)
            if prime and composite:
                print("Equal low lists at 55, shift, prime, composite", s, prime, composite)
                return
    raise AssertionError("Need an equal-list control")


if __name__ == "__main__":
    lost = compare((5, 7, 11, 35, 55), 2)
    separate = compare((143, 187, 221), 3)
    assert lost > 0 and separate == 0
    compare_lists()
    assert 222212//26 == 8546
    assert (2**26-8546)*2 > 2**26
