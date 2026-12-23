"""Extract the gate's weighted prime count from one modular power on a product."""

from math import prod
from statistics import median
from time import process_time

from flint import ctx, fmpz

from proth_cm58wrapgate import COUNT, FIRST, MOMENTS, SIZE, WIDTH, decode, weight


def labels(m, indices):
    indices = sorted(indices)
    assert 0 <= indices[0] <= indices[-1] < SIZE and len(indices) == len(set(indices))
    assert len(indices) < 1 << COUNT
    assert COUNT+MOMENTS*WIDTH+(len(indices)-1).bit_length() <= m
    rows = []
    for i in indices:
        k = 29*(FIRST+6*i)**2
        assert k < 1 << m
        rows.append((i, 1+(fmpz(k) << m)))
    return rows


def sums(rows, remaining):
    """Accumulate the product and the three numerators with that common denominator."""
    h = fmpz(1)
    d = u = v = fmpz(0)
    for i, n in rows:
        seed = pow(fmpz(3), (n-1) >> (remaining+1), n)
        d = d*n+h
        u = u*n+h*seed
        v = v*n+h*weight(i)
        h *= n
    return h, d, u, v


def quotient(rows, remaining):
    """Check the homogeneous formula, including the corrected linear case."""
    h, d, u, _ = sums(rows, remaining)
    if remaining == 0:
        numerator = h.gcd(d*(u+d))
        denominator = h.gcd(d*d)
    else:
        exponent = 1 << remaining
        scale = pow(d, exponent, h)
        numerator = h.gcd(pow(u, exponent, h)+scale)
        denominator = h.gcd(scale)
    assert numerator % denominator == 0
    return numerator//denominator


def pooled(rows, m):
    """Use short seeds, strip shared factors, then square one residue m-1 times."""
    h, d, u, v = sums(rows, m-1)
    bound = 1+max(n.bit_length() for _, n in rows)
    shared = h.gcd(pow(d, bound, h))
    modulus = h//shared
    g = fmpz(1)
    if modulus > 1:
        seed = u*pow(d, -1, modulus) % modulus
        g = modulus.gcd(1+pow(seed, 1 << (m-1), modulus))
    total = 0
    if g > 1:
        z = v*pow(h//g, -1, g) % g
        total = int(z % (1 << m))
    return g, total, decode(total), modulus.bit_length()


def counterexample():
    rows = labels(395, [46, 194])
    h, d, u, _ = sums(rows, 0)
    residues = [int(n//37 % 37) for _, n in rows]
    powers = [int(pow(fmpz(3), (n-1)//2, 37)) for _, n in rows]
    assert residues == [11, 26] and powers == [16, 9]
    assert h % 37**2 == d % 37**2 == 0
    assert (u+d) % 37 == 0 and (u+d) % 37**2 != 0
    assert h.gcd(u+d) % h.gcd(d) != 0
    assert quotient(rows, 0) == quotient(rows, 1) == pooled(rows, 395)[0] == 1
    print("Linear counterexample, n/37 and Euler powers mod 37", residues, powers)


def check(m, indices):
    rows = labels(m, indices)
    reference = [i for i, n in rows if n.is_prime()]
    expected = prod(n for i, n in rows if i in reference)
    expected_total = sum(map(weight, reference))
    expected_ids = reference if len(reference) <= MOMENTS else None
    for remaining in (0, 1, m-1):
        assert quotient(rows, remaining) == expected

    joint, separate = [], []
    for _ in range(5):
        begin = process_time()
        product, total, decoded, bits = pooled(rows, m)
        split = process_time()
        direct = [i for i, n in rows if pow(fmpz(3), (n-1)//2, n) == n-1]
        end = process_time()
        joint.append(split-begin)
        separate.append(end-split)
        assert product == expected and total == expected_total
        assert decoded == (len(reference), expected_ids)
        assert direct == reference
    print("M, labels, pooled modulus bits, prime count, indices",
          m, len(rows), bits, len(reference), decoded[1])
    print("Median CPU ms, pooled and direct",
          round(1000*median(joint), 4), round(1000*median(separate), 4))


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    counterexample()
    gate = [54, 69, 353, 483, 770, 851, 910, 1120, 1164, 1253, 1844, 1971,
            41165473, 10036025, 35589779, 61720044, 29319318, 25196236, 64135965, 62672692]
    overlap = [9, 46, 83, 34345]
    check(395, [9, 46, 34345])
    check(395, overlap)
    check(395, gate)
    check(395, gate+overlap)
    check(395, gate+overlap+[2027])
    check(431, range(32))
    check(511, range(64))
    print("CPU", process_time()-start)
