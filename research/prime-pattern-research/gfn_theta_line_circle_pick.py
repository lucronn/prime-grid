"""Scaled label, covering, first-occupied and single-reply controls."""

from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from itertools import combinations, product
from math import gcd, isqrt, prod

from gfn_theta_line_circle_cofactor import (
    N, SINGLE, SMALL, estimate, net, rate, FLOOR,
)
from gfn_theta_line_circle_sketch import plan
from gfn_theta_line_linear import cert
from structure import primes_through


def reduced(disc):
    """Proper classes of primitive, positive forms at negative discriminant."""
    forms = []
    for a in range(1, isqrt(disc//3)+1):
        for b in range(-a, a+1):
            c, rem = divmod(b*b+disc, 4*a)
            if rem or c < a or gcd(a, b, c) != 1:
                continue
            if b < 0 and (abs(b) == a or a == c):
                continue
            forms.append((a, b, c))
    return forms


def representations(n, form):
    a, b, c = form
    disc = 4*a*c-b*b
    limit = isqrt(4*a*n//disc)
    count = 0
    for y in range(-limit, limit+1):
        square = 4*a*n-disc*y*y
        root = isqrt(square)
        if root*root == square:
            count += sum((z-b*y) % (2*a) == 0 for z in {root, -root})
    return count


def classes():
    primes = primes_through(3000)
    checked = omitted = 0
    for disc in (20, 52, 148, 232, 7, 11, 19, 43, 67, 163, 23, 31, 116, 164, 68):
        forms = reduced(disc)
        assert forms[0][0] == 1
        if disc in (20, 52, 148, 232):
            assert len(forms) == 2
            assert all((2*x*x+forms[1][1]*x*y+forms[1][2]*y*y) % 8 != 1
                       for x, y in product(range(8), repeat=2))
        if disc == 68:
            assert len(forms) == 4
            assert all((a*x*x+b*x*y+c*y*y) % 4 != 1
                       for a, b, c in forms[2:] for x, y in product(range(4), repeat=2))
        for prime in primes:
            if prime % 8 != 1 or disc % prime == 0:
                continue
            values = [representations(prime, form) for form in forms]
            assert sum(values) == 4*int(pow(-disc, (prime-1)//2, prime) == 1)
            if disc in (20, 52, 148, 232):
                assert sum(values[1:]) == 0
            if disc == 68 and sum(values) and not values[0]:
                omitted += 1
            checked += 1
    assert omitted and representations(89, (1, 0, 17)) == 0
    assert representations(89, (2, 2, 9)) == 4
    print("Prime/class checks, primes missed by one class at -68", checked, omitted)


def factors(n, primes):
    out = []
    for p in primes:
        if p*p > n:
            break
        while n % p == 0:
            out.append(p)
            n //= p
    if n > 1:
        out.append(n)
    return out


def cover():
    primes = primes_through(15_000)
    total = composite = squares = conditions = 0
    for wheel, size in ((5, 397), (7, 419), (11, 431)):
        factor = 8*prod(p for p in primes if 5 <= p <= wheel)
        base = 1 if factor % 3 == 1 else 5
        for k in range(1, wheel+1, 3):
            values = [1+factor*(base+6*i)*k for i in range(size)]
            assert max(values) < primes[-1]**2
            hits = {}
            for i, n in enumerate(values):
                ps = factors(n, primes)
                assert prod(ps) == n and min(ps) > wheel
                total += 1
                # At both -4 and -8 a primitive hit requires all primes 1 mod 8.
                if len(ps) == 1 or any(p % 8 != 1 for p in ps):
                    continue
                p = ps[0]
                assert p*p <= n and (n//p) % 8 == 1
                hits.setdefault(p, set()).add(i)
                composite += 1
                squares += any(n % (q*q) == 0 for q in ps)
            for p, expected in hits.items():
                root = -(1+factor*base*k)*pow(6*factor*k, -1, p) % p
                indices = list(range(root, size, p))
                assert indices == [i for i, n in enumerate(values) if n % p == 0]
                assert len(indices)-1 < F(size, p)
                for limit in (13, 23, 67):
                    bad = [q for q in primes if wheel < q <= limit and (q < p or q % 8 != 1)]
                    surviving = {i for i in indices if all(values[i] % q for q in bad)}
                    assert expected <= surviving
                    density = F(1)
                    for q in bad:
                        density += F(1, q-1)
                    # Here the first product of distinct bad primes exceeds 67.
                    assert len(bad) < 2 or bad[0]*bad[1] > limit
                    assert len(surviving)*density <= F(size, p)+limit**2
                    conditions += 1
    assert composite and squares
    print("Panel inputs, covered composites, with repeats, conditional sieves",
          total, composite, squares, conditions)
    # Keep the conditional interval long enough for a nontrivial sieve.
    size, p, factor, limit = 200_003, 17, 40, 13
    root = -(1+factor)*pow(6*factor, -1, p) % p
    values = [1+factor*(1+6*i) for i in range(root, size, p)]
    bad = (7, 11, 13)
    survivors = sum(all(n % q for q in bad) for n in values)
    denominator = 1+sum(F(1, q-1) for q in bad)
    upper = (F(size, p)+limit**2)/denominator
    assert survivors <= upper < len(values)
    assert any(n % p**2 == 0 for n in values)
    print("Long progression, survivors and sieve upper", len(values), survivors, float(upper))


def encode(indices, radix, prime):
    return sum(i+radix*(i*i % prime) for i in indices) % (radix*prime)


def decode(word, size, radix, prime):
    squares, total = divmod(word, radix)
    root = pow((2*squares-total*total) % prime, (prime+1)//4, prime)
    values = sorted((total+sign*root)*pow(2, -1, prime) % prime for sign in (-1, 1))
    pair = tuple(i for i in values if i)
    if len(set(pair)) != len(pair) or any(i > size for i in pair):
        return None
    return pair if encode(pair, radix, prime) == word else None


def codes():
    checked = aliases = geometric = 0
    for size, q in ((8, 11), (13, 19), (22, 23)):
        radix = 2*size
        for length in range(4):
            for indices in combinations(range(1, size+1), length):
                word = encode(indices, radix, q)
                result = decode(word, size, radix, q)
                if length < 3:
                    assert result == indices
                    checked += 1
                elif result and set(indices).isdisjoint(result):
                    aliases += 1
                weighted = sum(4**(size-i) for i in indices)
                for scale in (F(3, 4), F(5, 4)):
                    if weighted:
                        rounded = int(F(4, 3)*weighted*scale)
                        first = size-(rounded.bit_length()-1)//2
                        assert first == min(indices)
                    else:
                        assert not indices
                    geometric += 1
    assert aliases
    assert 4*4**5 == 4**6
    print("Exact small codes, disjoint triple aliases, relative endpoints",
          checked, aliases, geometric)
    for size, q in ((N, 8_388_619), (8_388_586, 8_388_587)):
        assert q % 4 == 3 and all(q % d for d in range(2, isqrt(q)+1))
        assert N-size in (0, 22)
        addresses = (1, 2, size//2, size//2+1, size-1, size)
        for length in range(3):
            for indices in combinations(addresses, length):
                assert decode(encode(indices, 2*N, q), size, 2*N, q) == indices
        print("Ranks, modulus, bits", size, 2*N*q, (2*N*q-1).bit_length())


def quadratic_read(counts, radix, prime):
    """One weighted coefficient via the third difference of reversed tags."""
    size = len(counts)
    modulus = radix*prime
    # Prefix sums apply (1-z)^(-3) to the coefficient stream.
    partial = list(counts)
    for _ in range(3):
        for i in range(1, size):
            partial[i] = (partial[i]+partial[i-1]) % modulus
    numerator = {}
    for offset, sign in ((0, 1), (size, -1)):
        a, b, c = (i+radix*i*i for i in (size-offset-j for j in range(3)))
        for j, value in enumerate((a, b-3*a, c-3*b+3*a)):
            position = offset+j
            numerator[position] = numerator.get(position, 0)+sign*value
    word = sum(x*partial[size-1-j] for j, x in numerator.items() if j < size)
    return word % modulus


def affine_read(counts):
    size = len(counts)
    modulus = 1 << (3*size-1).bit_length()
    first = sum((size+i)*count for i, count in enumerate(counts)) % modulus
    flip, left, right, shift = plan(size, modulus, first)
    oriented = counts[::-1] if flip else counts
    second = sum((i+shift)*oriented[i] for i in range(left, right+1))
    code = (second-shift) % (1 << (size-1).bit_length())
    rank = code if code <= right else size+right-code
    return size-rank if flip else rank+1


def coupled():
    primes = primes_through(16_000)
    seen = set()
    for wheel, shift in ((5, 7), (7, 8), (11, 10)):
        base = 2**shift*prod(p for p in primes if 5 <= p <= wheel)
        forms = {d: reduced(d) for d in (4, 8, 20, 7, 11) if d in (4, 8, 20) or d <= wheel}
        size = (wheel+2)//3
        radix, q = 2*size, 7
        start = 1 if base % 3 == 1 else 5
        cardinalities = [0]*(size+1)
        overlap = dirty = positives = 0
        for w in range(start, start+60, 6):
            labels, counts = [], []
            for i in range(1, size+1):
                n = 1+base*w*(3*i-2)
                overlap += n in seen
                seen.add(n)
                assert n % 12 == 5 and 2*n < 2**(3*shift) and n < primes[-1]**2
                prime = len(factors(n, primes)) == 1
                assert cert(n, shift) == prime
                if prime:
                    labels.append(i)
                    positives += 1
                count = 1
                for d, classes_at_d in forms.items():
                    literal = sum(representations(n, form) for form in classes_at_d)
                    value, rem = divmod(literal, 8 if d == 4 else 4)
                    assert rem == 0 and (not prime or value == 1)
                    count *= value
                counts.append(count)
            word = quadratic_read(counts, radix, q)
            direct = sum(count*(i+radix*(i*i % q)) for i, count in enumerate(counts, 1))
            assert word == direct % (radix*q)
            if sum(counts) != len(labels):
                dirty += 1
                continue
            cardinalities[len(labels)] += 1
            weighted = sum(x*4**(size-i) for i, x in enumerate(counts, 1))
            assert bool(weighted) == bool(labels)
            if weighted:
                assert size-(weighted.bit_length()-1)//2 == labels[0]
            if len(labels) <= 2:
                assert decode(word, size, radix, q) == tuple(labels)
            if 1 <= len(labels) <= 3:
                assert affine_read(counts) in labels
        print("Wheel, prime occurrences, overlaps, dirty panels, clean histogram",
              wheel, positives, overlap, dirty, cardinalities)


def probability():
    for fields in (SINGLE, tuple(sorted((*SINGLE, 17))), SMALL[:-1], SMALL):
        _, _, _, composites, square = estimate(fields, True)
        for size in (N, N-22):
            for rho in (D(1), D(".99")):
                mass = size*rate(25, rho)
                independent = (-mass).exp()*(mass+mass**2/2)
                baseline = 1-(-N*rate(25, rho)).exp()
                result = net(rho, composites+square) + independent-baseline
                print("Conductors end, fields, ranks, density, guarantee",
                      fields[-1], len(fields)+2, size, rho, round(result, 12))
                assert (result >= FLOOR) == (fields != SINGLE)


if __name__ == "__main__":
    classes()
    cover()
    codes()
    coupled()
    with localcontext() as ctx:
        ctx.prec = 45
        probability()
