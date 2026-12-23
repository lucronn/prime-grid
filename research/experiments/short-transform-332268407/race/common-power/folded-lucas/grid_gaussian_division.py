"""Division-polynomial projections of the Gaussian bitmap sequence."""
from math import gcd, lcm, prod
from time import process_time

from flint import ctx, fmpz

from grid_gaussian_bitmap import NORMS, orientation, rotation_norm, weighted_sum
from grid_gaussian_shared import recurrence, start


def ward_pair(index, modulus=None):
    """Compute psi_index(P), psi_(2*index)(P) directly or modulo an odd batch."""
    if modulus is not None and modulus.gcd(900) != 1:
        raise ValueError("Ward modulus must be coprime to 900")
    a, x, y = -225, 60, 450
    given = [0, 1, 2*y, 3*x**4+6*a*x*x-a*a,
             4*y*(x**6+5*a*x**4-5*a*a*x*x-a**3)]
    initial = {k: fmpz(given[abs(k)] * (-1 if k < 0 else 1)) for k in range(-4, 5)}
    inverse = pow(fmpz(900), -1, modulus) if modulus else None

    def entry(k, row):
        if k in initial:
            return initial[k]
        h = k//2
        if k % 2:
            result = row[h+2]*row[h]**3-row[h-1]*row[h+1]**3
        else:
            result = row[h]*(row[h+2]*row[h-1]**2-row[h-2]*row[h+1]**2)
            if modulus:
                result *= inverse
            else:
                assert result % 900 == 0
                result //= 900
        return result % modulus if modulus else result

    center = 0
    row = initial
    for bit in bin(index)[2:]:
        center = 2*center+int(bit)
        row = {k: entry(k, row) for k in range(center-4, center+5)}
    return row[center], entry(2*center, row)


def primitive(s, e):
    """Unreduced elliptic sequence with just the projective powers of two removed."""
    p, q = (fmpz(1), fmpz(0)), (fmpz(4), fmpz(1))
    for bit in bin(e)[2:]:
        x, z = p
        y, w = q
        mid = ((x*y+z*w)**2//4, (x*w-y*z)**2)
        if bit == "1":
            x, z = q
        twice = ((x*x+z*z)**2, 4*x*z*(x*x-z*z))
        p, q = (twice, mid) if bit == "0" else (mid, twice)
    x, z = p
    for _ in range(s-2):
        x, z = (x*x+z*z)**2, 4*x*z*(x*x-z*z)
    assert x.gcd(z) == 1
    return x*x+z*z


def exact_checks():
    s, d = 4, 15
    f = 1 << s
    values = {e: primitive(s, e) for e in (1, 3, 5, 15)}
    sections = {}
    for e, terminal in values.items():
        lower = prod(y for j, y in sections.items() if e % j == 0)
        assert terminal % lower == 0
        sections[e] = terminal//lower
        assert sections[e].gcd(lower) == 1
        assert sections[e] % (1 << (2*s-1)) == 1
        assert sections[e].bit_length()-1 > (1 << (2*s-4))*e*e
    probes = [1, 2, 3, 5, 8, 16, 24, 32, 40, 48, 56, 80, 104, 120]
    for index in probes:
        exact = ward_pair(index)
        reduced = ward_pair(index, values[d])
        for j, raw, residue in zip((index, 2*index), exact, reduced):
            assert (raw-residue) % values[d] == 0
            expected = values[gcd(d, j//f)] if j % f == 0 else 1
            assert raw.gcd(values[d]) == expected
    # Strip factors at bad primes, which are units modulo every terminal.
    base = abs(ward_pair(f)[0])
    for bad in (2, 3, 5):
        while base % bad == 0:
            base //= bad
    for multiplier in (1, 2, 3, 257, 257**2, int(values[1])):
        modulus = abs(base)*values[1]
        multiple = ward_pair(f*multiplier, modulus)[0]
        assert multiple % base == 0
        assert (multiple//base).gcd(values[1]) == values[1].gcd(multiplier)
    print("Exact sections in bits", [(e, v.bit_length()) for e, v in sections.items()])
    print("Unreduced Ward projections checked", 2*len(probes))


def reduced_checks():
    w = 323323
    total = 0
    original_time = ward_time = 0
    for r, shifts in ((1, (71, 73, 79)), (2, (141, 143, 149))):
        d = w*rotation_norm(r)*lcm(*NORMS)
        for s in shifts:
            scale = w << s
            labels = []
            expected_weight = 0
            for h in range(8):
                for t in range(1 << r):
                    a, b = orientation(r, h, t)
                    p = fmpz((1+scale*a)**2+(scale*b)**2)
                    labels.append(p)
                    if p.is_prime():
                        expected_weight += 1 << h
                        total += 1
            m = prod(labels)
            begin = process_time()
            original = recurrence(*start(d, m), s, m).gcd(m)
            original_time += process_time()-begin
            begin = process_time()
            half, full = ward_pair(d << (s-1), m)
            first, second = half.gcd(m), full.gcd(m)
            assert second % first == 0
            quotient = second//first
            ward_time += process_time()-begin
            assert quotient == original
            weight = weighted_sum(quotient >> (s+1), w)
            assert weight == expected_weight
            print("r, s, earlier gcd bits, projected bits, weighted sum",
                  r, s, first.bit_length(), quotient.bit_length(), weight)
    assert total == 7
    print("CPU seconds original and Ward", round(original_time, 4), round(ward_time, 4))


def target():
    s = 83_090_433
    # Scalar and maximum label widths from grid_gaussian_bitmap.target().
    d_bits = 117_609_164
    assert 2*(s-2) > d_bits and 2*s-1 >= s+30
    product_bits = 332_192_827 << 23
    assert product_bits < 1 << 52
    assert 2*s-4 > 52
    print("Primitive section lower exponent, product bit upper bound", 2*s-4, product_bits)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    exact_checks()
    reduced_checks()
    target()
