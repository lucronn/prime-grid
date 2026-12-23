"""Check nonbinary subsequences of the Mersenne binomial sum."""

from collections import Counter
from math import gcd, isqrt

from flint import fmpz, nmod_mat, nmod_poly

from principal_phase_moments import local_table


def difference_bound(p):
    # Smallest m with m(m-1) >= p-1.
    m = (3+isqrt(4*p-4))//2
    assert (m-1)*(m-2) < p-1 <= m*(m-1)
    return m


def min_collisions(n, classes):
    """Fewest ordered distinct-index pairs in common classes."""
    size, extra = divmod(n, classes)
    return classes*size*(size-1)+2*extra*size


def target(p):
    assert fmpz(p).is_prime()
    residue = (pow(2, p, p*p)-2)//p
    assert residue
    floor = difference_bound(p)
    print(p, "r mod p", residue, "order >=", floor, "order ratio <=", (p-1)/floor)
    for multiplicity in (1, 2):
        # Even and odd multiples of p respectively.
        classes = (p-1)//(110000*multiplicity)
        kernel = 1+min_collisions((p-1)//2, classes)
        print("multiplicity", multiplicity, "t >=", kernel,
              "S >=", kernel*(2*p//multiplicity))


def check_ratios(p, modulus):
    """Use powers as quotient maps, independently of the binary-run proof."""
    for size, exponent in (((p-1)//2, 2*p), (p-1, 2)):
        group = [pow((1 << i)-1, exponent, modulus) for i in range(1, size+1)]
        assert len(set(group)) == size
        inverses = [pow(x, -1, modulus) for x in group]
        ratios = {x*y % modulus for x in group for y in inverses}
        assert len(ratios) == 1+size*(size-1)


def check_hankel(p, modulus, stride, offset, order):
    """Generate the bins by polynomial powering independently of the roots."""
    x = nmod_poly([0, 1], modulus)
    cyclic = x**p-1
    step = (1-x).pow_mod(stride, cyclic)
    poly = (1-x).pow_mod(offset, cyclic)
    history = []
    for _ in range(2*p-1):
        poly = poly*step % cyclic
        history.append(poly)
    for ell in (0, 1, p//2):
        terms = [int(value[ell]) for value in history]
        hankel = nmod_mat([terms[j:j+p] for j in range(p)], modulus)
        assert hankel.rank() == order, (p, stride, ell, order)


def check(p):
    modulus = (1 << p)-1
    r = (modulus-1)//p
    phase = local_table(p)  # Also runs Lucas-Lehmer for these prime parents.
    support = len(set(phase[1:]))
    assert r % p and support >= difference_bound(p)
    assert {(phase[d]-phase[p-d]) % p for d in range(1, p)} == set(range(1, p))
    check_ratios(p, modulus)
    strides = {1, 2, p, 2*p, r//2, r, modulus-1, 3*p+1, 5*p}
    if p <= 31:
        for d in range(1, isqrt(modulus-1)+1):
            if (modulus-1) % d == 0:
                strides.update((d, (modulus-1)//d))
    for stride in strides:
        t = gcd(stride, modulus-1)//gcd(stride, 2*p)
        bases = [pow(1-(1 << d), stride, modulus) for d in range(1, p)]
        order = len(set(bases))
        if stride % p:
            counts = Counter(bases)
            assert order >= support
        else:
            counts = Counter(min(x, modulus-x) for x in bases[:(p-1)//2])
            assert order == len(counts)*(1+stride % 2)
        collisions = sum(size*(size-1) for size in counts.values())
        assert min_collisions(sum(counts.values()), len(counts)) <= collisions <= t-1
        if p <= 31:
            check_hankel(p, modulus, stride, r % stride, order)
    print(p, "phase support", support, "strides", len(strides))
    return len(strides)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    small = sum(check(p) for p in (5, 7, 13, 17, 19, 31))
    large = sum(check(p) for p in (61, 89, 107, 127))
    print(small+large, "stride checks,", 3*small, "Hankel ranks")
    target(332268407)
    target(337223773)
