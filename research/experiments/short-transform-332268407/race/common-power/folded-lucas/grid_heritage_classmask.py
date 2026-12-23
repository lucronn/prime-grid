"""Verify the fixed 256-choice grid of ideals at discriminant -76831."""

from math import log2, prod

from flint import fmpz
from grid_heritage_classmass import reduce_form
from grid_strip_holdout import small_primes
from principal_ideal import reduced_forms

D = 76_831
H = 257
A = 12_923_632_698_648_127_961
WIDTH = 8
WITNESSES = (
    (-10479, 95), (-10694, 4), (-4842, 20), (-16718, 48), (1576, 46),
    (-4506, 4), (-29530, 268), (-58, 8), (-368, 2),
)


def form(a, b):
    """Canonical proper class of (a, (-b + sqrt(-D))/2)."""
    c, remainder = divmod(b*b + D, 4*a)
    assert remainder == 0
    a, b, c = reduce_form(a, b, c)
    return a, abs(b) if a == c else b, c


def powers_of_two():
    assert D % 24 == 7 and fmpz(D).is_prime() and fmpz(H).is_prime()
    half = D // 2
    low = sum(x*x % D <= half for x in range(1, half + 1))
    assert reduced_forms(D) == 2*low - half == H
    principal = form(1, 1)
    powers = {principal: 0}
    b = 1
    for i in range(1, H+1):
        a = 1 << i
        if (b*b + D) % (4*a):
            b += a
        assert b % 4 == 1
        reduced = form(a, b)
        if i == H:
            assert reduced == principal
        else:
            assert reduced not in powers
            powers[reduced] = i
    return powers


def minimum_product(powers):
    """Take the first split prime in every inverse pair of nonzero classes."""
    primes = {}
    for p in small_primes((1 << 20) - 1):
        if p == 2:
            b = 1
        else:
            if pow(-D, (p-1)//2, p) != 1:
                continue
            b = int(fmpz(-D).sqrtmod(p))
            if b % 2 == 0:
                b += p
        k = powers[form(p, b)]
        if k and k not in primes:
            primes[k] = p, b
            primes[H-k] = p, -b
        if len(primes) == H-1:
            break
    assert len(primes) == H-1
    assert max(p for p, b in primes.values()) == 6343
    products = {}
    for u in range(1, H):
        classes = [(u << i) % H for i in range(WIDTH)]
        if min(min(k, H-k) for k in classes) == u:
            entries = [(k, *primes[k]) for k in classes]
            products[u] = prod(p for k, p, b in entries), entries
    assert len(products) == 16
    u = min(products, key=products.get)
    value, entries = products[u]
    assert value == A and u == 19
    return entries


def verify_relations(entries):
    """Integer certificates for the first power, seven doublings and wrap."""
    first, p0, b0 = entries[0]
    previous = (1, 2, 1)
    for i, (k, q, c) in enumerate(entries + [(-first, p0, -b0)]):
        last, p, b = previous
        power = first if i == 0 else 2
        x, y = WITNESSES[i]
        assert p != q and fmpz(p).is_prime() and fmpz(q).is_prime()
        assert (b*b + D) % (4*p) == (c*c + D) % (4*q) == 0
        assert x*x + D*y*y == 4*p**power*q
        assert (x + b*y) % (2*p) == 0 and (x - b*y) % (2*p) != 0
        assert (x - c*y) % (2*q) == 0 and (x + c*y) % (2*q) != 0
        assert (last*power - k) % H == 0
        previous = k, q, c


def verify_choices(entries, powers):
    """Combine each signed choice by CRT and reduce the resulting ideal."""
    assert len({p for k, p, b in entries}) == WIDTH
    terms = [b*(A//p)*pow(A//p, -1, p) for k, p, b in entries]
    seen = set()
    for mask in range(1 << WIDTH):
        b = sum(term if mask & (1 << i) else -term for i, term in enumerate(terms)) % A
        if b % 2 == 0:
            b += A
        k = powers[form(A, b)]
        assert k == entries[0][0]*(2*mask - 255) % H
        seen.add(k)
    assert seen == set(range(1, H))


if __name__ == "__main__":
    powers = powers_of_two()
    entries = minimum_product(powers)
    verify_relations(entries)
    verify_choices(entries, powers)
    print("Class number", len(powers))
    print("Class, prime, middle coefficient", entries)
    print("Product", A, "bits", log2(A))
    print("Verified", len(WITNESSES), "relations and", 1 << WIDTH, "nonprincipal classes")
