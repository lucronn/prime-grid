"""Resultant bounds for polynomial families in the fixed Proth interval."""

from collections import Counter
from math import gcd, isqrt, lcm, prod

from flint import fmpz_poly

from proth_binary_interval import COUNT, LIMIT, POWER
from proth_interval_archive import survivors
from proth_interval_nodes import interval


LOW, U = 332_192_815, 332_192_842


def bounds(live):
    h, y = interval()
    assert y + LIMIT < 2**U and 1 + y // LIMIT > 2**LOW
    assert h % 4 == 1 and POWER - 1 >= 31
    assert 2**1584 < 3**1000 < 2**1585
    cases = [(30, 731529395, U, 9), (29, 365764697, U, 6), (6, 43, 64, 1)]
    for bits, k, width, limit in cases:
        assert h >> (h.bit_length() - bits) == k
        lower, upper = (1584*k)//1000, (1585*k + 999)//1000
        if bits == 30:
            assert lower > U + 2*(width + 2)
        elif bits == 29:
            assert lower > U + U//2 + 28
        else:
            assert lower > width and width + upper + 1 <= 134
            assert 26 + 2*134 < LOW
        charge = U + 2*(width + 2 + upper)
        assert charge // LOW == limit
        print("Prefix, width, bit bound, labels per group, groups needed",
              k, width, charge, limit, (live + limit - 1)//limit)
    assert (2**33 * 1584) // 8000 > U + 2*(U + 2)
    charge = 3*U + 2*(3*U + 5)
    assert charge // LOW == 9
    print("33 updates, transition bit bound", charge)


def square_classes(mask):
    # A second member requires z >= 5. Larger squarefree kernels give singletons.
    limit = LIMIT // 25
    squarefree = bytearray([1]) * (limit + 1)
    for p in range(5, isqrt(limit) + 1, 2):
        if p % 3 and squarefree[p]:
            squarefree[p*p::p*p] = bytes(limit // (p*p))
    hist = Counter()
    largest = []
    for a in range(5, limit + 1, 6):
        if not squarefree[a]:
            continue
        live = total = 0
        for z in range(1, isqrt(LIMIT // a) + 1, 2):
            if z % 3:
                live += int(mask[(a*z*z - 5)//6])
                total += 1
        if live:
            hist[live] += 1
        if live > 400:
            largest.append((a, live, total))
    hist[1] += int(mask.sum()) - sum(n*m for n, m in hist.items())
    groups = sum(((n + 5)//6)*m for n, m in hist.items())
    over = [(n, m) for n, m in hist.items() if n > 6]
    assert (sum(hist.values()), hist[1], groups) == (6781027, 6511995, 6808841)
    assert (sum(m for n, m in over), sum(n*m for n, m in over)) == (16428, 210304)
    assert largest == [(5, 941, 1057), (11, 626, 713), (17, 500, 573), (23, 444, 493)]
    print("Nonempty square classes, singles, groups needed", sum(hist.values()), hist[1], groups)
    print("Largest classes (kernel, live, total)", largest)


def scaled(tags, moduli, relation, h):
    """Construct changing affine ratios by CRT and check the divisibility argument."""
    modulus = prod(moduli)
    assert modulus == lcm(*moduli) and gcd(modulus, 3) == 1
    assert all(int(relation(z)) % n == 0 for z, n in zip(tags, moduli))
    x = fmpz_poly([0, 1])
    k = h >> 2
    transitions = []
    for step in range(34):
        target = pow(3, k, modulus)
        if step < 2:
            p, q = fmpz_poly([target]), fmpz_poly([1])
        elif step == 2:
            # A transition exact on only the x+10 branch of the second example.
            q = fmpz_poly([1])
            p = 3**(k % 2)*old_p**2 + modulus*(x + 10)
        else:
            q = x + step
            while any(gcd(int(q(z)), n) != 1 for z, n in zip(tags, moduli)):
                q += 1
            constant = 0
            for z, n in zip(tags, moduli):
                shift = modulus // n
                constant += (target*int(q(z)) - step*z)*shift*pow(shift, -1, n)
            p = step*x + constant % modulus
        assert all((int(p(z)) - target*int(q(z))) % n == 0 for z, n in zip(tags, moduli))
        if step:
            transitions.append(p*old_q**2 - 3**(k % 2)*old_p**2*q)
        old_p, old_q = p, q
        k = 2*k + ((h >> (1-step)) % 2 if step < 2 else 0)
    content, factors = relation.factor()
    divisor = int(content)
    chosen = []
    for factor, multiplicity in factors:
        results = [int(factor.resultant(w)) for w in transitions]
        nonzero = next(i for i, value in enumerate(results) if value)
        chosen.append(nonzero)
        divisor *= results[nonzero]**multiplicity
    assert divisor % modulus == 0 and divisor
    assert len(set(chosen)) == len(factors)
    print("Scaled labels, updates, selected transitions", len(tags), len(transitions), chosen)


def checks():
    x = fmpz_poly([0, 1])
    tags = (1, 5, 7)
    h = lcm(*(5*z*z for z in tags))**2
    y = h << 35
    scaled(tags, tuple(1 + y//(5*z*z) for z in tags), 5*x*x + y, h)
    # Repeated and distinct factors, content, and a label using two factors.
    scaled((2, 3, 7), (847, 325, 17), 7*(x-13)**2*(x+10), 25)


if __name__ == "__main__":
    mask = survivors()
    assert mask.size == COUNT and mask.sum() == 7_398_429
    bounds(int(mask.sum()))
    square_classes(mask)
    checks()
