"""Small exact tests of simultaneous prime-power cancellation on the linear panel."""

from collections import Counter
from math import gcd, isqrt

from gfn_theta_line_shared import hankel
from prime_norm_window_wheel_section import poly_gcd


def radicals(stop):
    table = [1]*stop
    for p in range(2, stop):
        if table[p] == 1:
            for i in range(p, stop, p):
                table[i] *= p
    return table


def labels(rad, begin, end):
    stats = Counter()
    for n in range(begin, end, 2):
        if isqrt(n)**2 == n:
            continue
        pairs = [(a, n//a) for a in range(1, isqrt(n)+1) if n % a == 0]
        units = [(a, b) for a, b in pairs if gcd(a, b) == 1]
        short = sorted(min(rad[a], rad[b]) for a, b in units)
        R = rad[n]
        oriented = [r for r in range(1, isqrt(R)+1) if R % r == 0]
        assert oriented == short and len(units) % 2 == (rad[R] == R and rad_prime(R))
        stats["labels"] += 1
        stats["reversed"] += sum(rad[a] > rad[b] for a, b in units)
        stats["powers"] += len(units) == 1 and R != n
        naive = sum(n % r == 0 and rad[r] == r for r in range(1, isqrt(n)+1))
        stats["naive errors"] += naive % 2 != len(units) % 2
        for cut in (5, 11, 23):
            low = sum(n % r == 0 and rad[r] == r for r in range(1, cut+1))
            both_small = sum(max(rad[a], rad[b]) <= cut for a, b in units)
            both_large = sum(r > cut for r in short)
            assert len(units) == low+both_large-both_small
            stats["both small"] += bool(both_small)
            if R > cut*cut:
                assert low == sum(r <= cut for r in short) and not both_small
                stats["missing tail"] += low % 2 != len(units) % 2
    assert min(stats.values()) > 0
    print("Start", begin, stats)


def rad_prime(value):
    return all(value % i for i in range(2, isqrt(value)+1))


def low_model(rad, cut, count):
    # Wheel 2,3. The only slots are k=1,4, both units at every included r.
    moduli = [r for r in range(1, cut+1) if r == rad[r] and gcd(r, 6) == 1]
    assert 35 in moduli
    size = sum(moduli)
    F = 2**20
    times = range(2*size)
    prefix = 0
    for j in range(count):
        k = 1+3*j
        for r in moduli:
            residue = 0 if r == 1 else (-pow(F*k, -1, r)-1)*pow(6, -1, r) % r
            prefix ^= sum(1 << i for i in range(residue, 2*size, r))
    for i in times:
        expected = sum((1+F*(1+6*i)*(1+3*j)) % r == 0 for r in moduli for j in range(count))
        assert expected % 2 == (prefix >> i) & 1
    order = hankel(prefix, size)
    # Distinct frequencies in a product of odd-period annihilators.
    poly = 1
    for r in moduli:
        poly = (poly << r) ^ poly
    annihilator = 0
    for j in range(size+1):
        if (poly >> j) & 1:
            annihilator ^= prefix >> j
    assert not annihilator % (1 << size)
    lower = 0
    for p in moduli:
        if 2*p <= cut or not rad_prime(p):
            continue
        pattern = sum(1 << ((-pow(F*(1+3*j), -1, p)-1)*pow(6, -1, p) % p)
                      for j in range(count))
        primitive = (1 << p)-1
        degree = p-1-(poly_gcd(primitive, pattern).bit_length()-1)
        assert degree >= (p+count-1)//count-1
        lower += degree
    assert lower <= order <= size <= cut**2
    print("Cut, slots, moduli, upper-half rank, full rank, ceiling", cut, count, len(moduli),
          lower, order, size)


def bounds():
    assert 332192835 < 20276*16384
    assert 444424//26 == 17093 and 26*693*1024 > 16384*1000
    assert 20276+10*17093+444424 == 635630 < 666639-30000
    assert 222193+222211-23-1 == 444380
    # At p=5, all powers through the full valuation restore a plain hit.
    for n in (5*7, 25*7, 125*7, 625*7):
        assert sum(n % d == 0 and gcd(d, n//d) == 1 for d in (5, 25, 125, 625)) == 1


if __name__ == "__main__":
    bounds()
    rad = radicals(10000)
    labels(rad, 3, 5000)
    labels(rad, 5001, 10000)
    for x in (35, 43, 55):
        for h in (1, 2):
            low_model(rad, x, h)
