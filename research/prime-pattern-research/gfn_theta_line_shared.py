"""Exact binary column and shift ranks of the small-prime part over starts."""

from math import prod

from gfn_theta_interval_sum import rank as binary_rank
from prime_norm_window_wheel_section import poly_gcd


def hankel(word, size):
    return binary_rank((word >> j) & ((1 << size)-1) for j in range(size))


def probe(n, primes, wheel, shift):
    J = (1 << shift)*prod(wheel)
    F = J**2
    size = sum(p*p for p in primes)
    columns = []
    supports = []
    aggregate = ordinary = 0
    for k in range(1, 3*n, 3):
        for p in primes:
            assert k < p and p*p*(3*n+1)+3*n < J
            residue = (-pow(F*k, -1, p*p)-1)*pow(6, -1, p*p) % (p*p)
            bits = raw = 0
            for i in range(2*size):
                number = 1+F*(1+6*i)*k
                hit = number % p == 0
                unit = hit and (number//p) % p != 0
                assert hit == (i % p == residue % p)
                assert unit == (hit and i % (p*p) != residue)
                bits |= int(unit) << i
                raw |= int(hit) << i
            columns.append(bits)
            aggregate ^= bits
            ordinary ^= raw
        order = 0
        h = (k+2)//3
        for index, p in enumerate(primes):
            pattern = 0
            for word in columns[index::len(primes)]:
                pattern ^= word & ((1 << (p*p))-1)
            full = (1 << (p*p))+1
            degree = p*p-(poly_gcd(full, pattern).bit_length()-1)
            assert degree >= (p-1)*((p+h-1)//h)
            assert pow(2, p-1, p*p) != 1 and degree == p*p-p
            order += degree
        assert hankel(aggregate, size) == order
        assert hankel(ordinary, size) <= sum(primes) < order
        supports.append(order)
    assert binary_rank(word & ((1 << size)-1) for word in columns) == len(columns)
    tiny = binary_rank(word & ((1 << (len(columns)-1))-1) for word in columns)
    assert tiny < len(columns)
    print("Slots, primes, S, rank, short rank, orders", n, primes, size, len(columns), tiny, supports)


def exponents():
    b = 222212
    assert 3*b+1 <= 666639
    assert (1/b-1.25506/(2*(b-1)))/.694 > 2**-19
    assert b-19+2*(b-1)-23 == 666592
    assert 166096404-165402916+24 <= 693513
    assert 2*693513+28 < 117000000


if __name__ == "__main__":
    exponents()
    probe(1, (5, 7), (), 16)
    probe(2, (5, 7, 11), (), 18)
    probe(3, (11, 13, 17), (5, 7), 20)
