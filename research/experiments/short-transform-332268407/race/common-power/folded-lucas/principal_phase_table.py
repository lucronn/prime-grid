"""Compute and independently check all shifted power phases of one Mersenne input."""

from collections import Counter
from math import comb, prod
from pathlib import Path
from statistics import median
import sys
from time import process_time

from flint import fmpz, fmpz_mod_poly_ctx, nmod_poly

sys.path.insert(0, str(Path(__file__).resolve().parents[2]/"cofactor"/"reuse"/"transfer"))
import cyclophase


def generator(p):
    factors = [int(q) for q, _ in fmpz(p-1).factor()]
    return next(g for g in range(2, p) if all(pow(g, (p-1)//q, p) != 1 for q in factors))


def quotient(x, p):
    return (pow(x, p-1, p*p)-1)//p


def phase_table(p):
    """Entry d is E(2^d-1) in [0,p). Zero is a dummy entry."""
    assert p >= 5 and fmpz(p).is_prime()
    size = (p-1)//2
    g = generator(p)
    inverse_two = (p+1)//2
    weights = [0]*(size+1)
    quotients = [0]*(size+1)
    left, right = 1, 2
    for i in range(1, size+1):
        weights[i] = (left+right) % p
        quotients[i] = (quotient(i, p)+pow(2*i, -1, p)) % p
        left, right = left*inverse_two % p, 2*right % p

    # F_p^*/{1,-1} is cyclic. Convert on this group, reversing the second input.
    labels = []
    a = []
    b = [0]*size
    d = 1
    for j in range(size):
        labels.append(d)
        i = min(d, p-d)
        a.append(weights[i])
        b[-j] = quotients[i]
        d = d*g % p
    assert d == p-1
    product = nmod_poly(a, p) * nmod_poly(b, p)
    offset = int(product[0])+int(product[size])
    slope = quotient(2, p)
    result = [0]*p
    for k, d in enumerate(labels):
        shift = offset-int(product[k])-int(product[k+size])
        result[d] = (shift+(d-1)*slope) % p
        result[p-d] = (shift-(d+1)*slope) % p
    return result


def old_table(p):
    values = [0, 0] + [cyclophase.phase(p, i) for i in range(2, p)]
    return [0]+[sum(values[i] for i in cyclophase.divisors(d)) % p for d in range(1, p)]


def local_checks(p, phases, counts):
    """Reconstruct the global character from small prime fields, without reciprocity."""
    m = 2**p-1
    factors = [(int(q), v) for q, v in fmpz(m).factor()]
    assert prod(q**v for q, v in factors) == m
    assert all(fmpz(q).is_prime() for q, _ in factors)
    logs = {q: {pow(2, j, q): j for j in range(p)} for q, _ in factors}
    for d in range(1, p):
        for sign in [-1, 1]:
            base = 2**d+sign
            symbol = sum(v*logs[q][pow(base, (q-1)//p, q)] for q, v in factors) % p
            expected = phases[d] if sign == -1 else (phases[2*d % p]-phases[d]) % p
            assert symbol == expected
            counts["prime local" if factors == [(m, 1)] else "composite local"] += 1
            counts["local with p dividing base"] += base % p == 0


def predicted_bin(phases, ell):
    """Sum powers of two with a carry pass. Return p times the coefficient modulo M."""
    p = len(phases)
    histogram = [0]*p
    for d in range(1, p):
        histogram[(phases[d]-ell*d) % p] += 1
    packed = bytearray((p+7)//8)
    carry = 0
    for j, count in enumerate(histogram):
        carry, bit = divmod(count+carry, 2)
        packed[j//8] |= bit << (j % 8)
    return (int.from_bytes(packed, "little")+carry) % (2**p-1)


def actual_polynomial(p):
    m = 2**p-1
    x = fmpz_mod_poly_ctx(m).gen()
    return (1-x).pow_mod((m-1)//p, x**p-1)


def scalar_bin(p):
    """Bostan–Mori on (1-z)^(p-1)/((1-z)^p+z^p) over Z/M."""
    m = 2**p-1
    r = (m-1)//p
    ring = fmpz_mod_poly_ctx(m)
    z = ring.gen()
    num = (1-z)**(p-1)
    den = (1-z)**p+z**p
    while r:
        reverse = ring([(-c if j % 2 else c) for j, c in enumerate(den.coeffs())])
        num = ring((num*reverse).coeffs()[r % 2::2])
        den = ring((den*reverse).coeffs()[::2])
        r //= 2
    assert den[0] == 1
    return int(num[0])


def lucas_lehmer(p):
    m = 2**p-1
    s = 4
    for _ in range(p-2):
        s = (s*s-2) % m
    return s == 0


def check(p, counts):
    prime = lucas_lehmer(p)
    m = 2**p-1
    r = (m-1)//p
    phases = phase_table(p)
    slope = quotient(2, p)
    assert phases[1] == 0 and phases[2] == 3*quotient(3, p)*pow(2, -1, p) % p
    assert all((phases[p-d]-phases[d]+2*d*slope) % p == 0 for d in range(1, p))
    if p <= 43:
        assert phases == old_table(p)
        counts["old matches"] += p-1
    if p <= 89 or prime:
        local_checks(p, phases, counts)
    actual = [pow(1-2**d, r, m) for d in range(p)]
    matches = [d for d in range(1, p) if actual[d] == 2**phases[d]]
    assert 1 in matches and p-1 in matches
    if prime:
        assert len(matches) == p-1
    counts["prime" if prime else "composite"] += 1
    counts["prime shift" if prime else "composite shift"] += p-1
    if not prime:
        counts["composite shift matches beyond trivial"] += len(matches)-2
    power = actual_polynomial(p)
    if p <= 13:
        for ell in range(p):
            exact = sum((-1)**j*comb(r, j) for j in range(ell, r+1, p))
            assert exact % m == int(power[ell])
            counts["exact integer bins"] += 1
    if p <= 127:
        assert int(power[0]) == scalar_bin(p)
        counts["scalar matched"] += 1
    hits = []
    for ell in range(p):
        bin_value = sum(actual[d]*pow(2, (-d*ell) % p, m) for d in range(1, p)) % m
        assert p*int(power[ell]) % m == bin_value
        if predicted_bin(phases, ell) == bin_value:
            hits.append(ell)
    assert (len(hits) == p) == (len(matches) == p-1)
    counts["prime bins" if prime else "composite bins"] += p
    if not prime:
        counts["composite matching bins"] += len(hits)
        counts["composite zero-bin passes"] += 0 in hits
        if hits:
            print("composite passing bins", p, hits)
    if p == 11:
        print("p=11", phases[1:], matches, predicted_bin(phases, 0), p*int(power[0]) % m)


def timed(function, n=3):
    times = []
    for _ in range(n):
        start = process_time()
        function()
        times.append((process_time()-start)*1000)
    return round(median(times), 5)


def timing(p):
    m = 2**p-1
    r = (m-1)//p
    phases = phase_table(p)
    values = {"phases": timed(lambda: phase_table(p)), "predicted sum": timed(lambda: predicted_bin(phases, 0))}
    if p <= 61:
        values["old table"] = timed(lambda: old_table(p))
    if p <= 521:
        values["one power"] = timed(lambda: pow(3, r, m))
        values["all powers"] = timed(lambda: [pow(1-2**d, r, m) for d in range(1, p)])
        values["LL"] = timed(lambda: lucas_lehmer(p))
    if p <= 127:
        values["polynomial"] = timed(lambda: actual_polynomial(p))
        values["scalar"] = timed(lambda: scalar_bin(p))
    print("cpu ms", p, values, flush=True)


if __name__ == "__main__":
    counts = Counter()
    for p in range(5, 258):
        if cyclophase.prime(p):
            check(p, counts)
    print(counts, flush=True)
    for p in [31, 61, 127, 257, 521, 8191, 65537]:
        timing(p)
