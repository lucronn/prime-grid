"""Recover full divisor-sum differences on a small part of the 30-bit survivor list."""

from collections import Counter
from hashlib import sha256
from math import isqrt
from struct import pack
from time import process_time

from flint import fmpz, fmpz_poly, nmod_poly

from proth_eta import EXPONENT
from proth_eta_band import UPPER, refined_mask, selected


P = 257
DIGEST = "cd5025a6e8f91b4f1aaa87ac04903fe85252c0d336468576495e8da6265e1dae"


def coefficient_records():
    """Return (t, prime q, (sigma(n_t)-n_t-1) mod 257) in ascending q order."""
    mask = refined_mask()
    step = 2*P
    first = UPPER//step+1
    last = (2*UPPER)//step
    live = bytearray([1])*(last-first+1)
    limit = isqrt(2*UPPER-1)
    primes = bytearray([1])*(limit+1)
    for p in range(2, limit+1):
        if not primes[p]:
            continue
        primes[p*p::p] = bytes(len(primes[p*p::p]))
        if step % p:
            i = (pow(step, -1, p)-first) % p
            live[i::p] = bytes(len(live[i::p]))
    assert (len(live), sum(live)) == (2_088_992, 198_531)

    base = pow(2, EXPONENT, P)
    rows = []
    i = live.find(1)
    while i >= 0:
        q = step*(first+i)-1
        h = q-pow(2, q-1-EXPONENT, q)
        t, rem = divmod(h, 3)
        if rem == 2 and selected(mask, t):
            assert fmpz(q).is_prime() and (q+1) % P == 0
            lift = (1+h*pow(2, EXPONENT, q*q)) % (q*q)
            assert lift and lift % q == 0
            rows.append((t, q, (-2-h*base) % P))
        i = live.find(1, i+1)

    assert len(rows) == len({t for t, q, value in rows}) == 700
    assert sha256(b"".join(pack("<IIH", *row) for row in rows)).hexdigest() == DIGEST
    return rows


def check_poles(p, size):
    """Compare a product including p-power indices against its predicted reduced poles."""
    product = nmod_poly([1], p)
    weights = Counter()
    predicted = [0]*size
    indices = list(range(1, 51))
    if p == P:
        indices.extend((P, 2*P))
    for j in indices:
        product *= nmod_poly([int(c) for c in fmpz_poly.cyclotomic(j)], p)
        u = j
        while u % p == 0:
            u //= p
        weights[u] += int(fmpz(j//u).euler_phi())
        for d in range(1, j+1):
            if j % d == 0:
                term = d*int(fmpz(j//d).moebius_mu())
                for n in range(d, size, d):
                    predicted[n] += term
    derivative = product.derivative()
    reduced_degree = product.degree()-product.gcd(derivative).degree()
    assert reduced_degree == sum(int(fmpz(u).euler_phi())
                                 for u, weight in weights.items() if weight % p)
    coeffs = (-derivative.left_shift(1)).mul_low(product.inverse_series_trunc(size), size)
    assert all(coeffs[n] == predicted[n] % p for n in range(size))
    print("Characteristic", p, "indices checked through", size-1, "reduced degree", reduced_degree)


if __name__ == "__main__":
    start = process_time()
    records = coefficient_records()
    histogram = Counter(value for t, q, value in records)
    aliases = [row for row in records if row[2] == 0]
    assert aliases == [(15_604_441, 1_166_251_607, 0)]
    assert (len(histogram), max(histogram.values())) == (243, 7)
    print("Records", len(records), "residues", len(histogram), "aliases", aliases)
    print("Most frequent", histogram.most_common(3))
    print("Minimum degree", UPPER*(len(records)-max(histogram.values())))
    for p in (2, 3, 5, P):
        check_poles(p, 2*P+1)
    print("CPU seconds", round(process_time()-start, 3))
