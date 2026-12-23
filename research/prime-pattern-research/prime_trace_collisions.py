"""Exact finite controls for the early-collision screen on trace-four ladders."""

from collections import Counter
from fractions import Fraction as F
from math import factorial, prod

from probe import LO, HI
from structure import primes_through


def trace_control():
    primes = set(primes_through(4095))
    counts = Counter()
    for label in range(31, 4096, 96):
        order_part = (label+1) & -(label+1)
        x, y = 1, 2
        signed = set()
        first = None
        for index in range((label+1)//4+1):
            if not x or x in signed or -x % label in signed:
                if first is None:
                    first = index
            if index < order_part//4:
                counts["terms"] += 1
                signed.add(x)
                assert x in signed  # Permitting a same-index equality always triggers.
            if index == order_part//4 and label in primes and not x:
                counts["prime_endpoint"] += 1
            if index == (label+1)//4 and label in primes:
                assert x == 0
            x, y = y, (4*y-x) % label
        early = first is not None and first < order_part//4
        counts["labels"] += 1
        counts["early"] += early
        if label in primes:
            assert not early
            counts["primes"] += 1
    assert counts["early"] and counts["prime_endpoint"]
    print("trace control", dict(counts))


def toy_occurrences(value, primes):
    """Trial division only on the preregistered small panel."""
    assert value < 2**17
    terms = []
    for p in primes:
        if p*p > value:
            break
        while value % p == 0:
            terms.append(p)
            value //= p
    if value > 1:
        terms.append(value)
    return terms


def divisor_terms(occurrences):
    # A rational replay of the identity at delta = 2.
    terms = {1: 1}
    for p, power in Counter(occurrences).items():
        weights = {1: 1}
        for j in range(1, power+1):
            weights[p**j] = p**(2*j)-p**(2*j-2)
        terms = {v*w: a*b for v, a in terms.items() for w, b in weights.items()}
    return terms


def branch_control():
    primes = primes_through(363)
    counts = Counter()
    for depth in range(5, 11):
        modulus = 1 << depth
        labels = [modulus*c-1 for c in range(3, 128, 2)]
        for v in range(1, modulus, 2):
            hits = sum(label % v == 0 for label in labels)
            assert hits*v <= len(labels)+v
            counts["progressions"] += 1
        for label in labels:
            factors = toy_occurrences(label, primes)
            assert prod(factors) == label
            for bound in (4, 8, 16):
                small = [p for p in factors if p <= bound]
                large = [p for p in factors if p > bound]
                if prod(small) < modulus:
                    known = 1
                    for p in large:
                        known *= p
                        if known >= 128:
                            break
                    residue = -pow(known, -1, modulus) % modulus
                    assert 0 < label//known < modulus
                    assert residue*known == label
                    counts["truncated"] += known < prod(large)
                    counts["large"] += 1
                    continue
                # Delete occurrences until no single one can be removed.
                while True:
                    removable = next((p for p in small if prod(small)//p >= modulus), None)
                    if removable is None:
                        break
                    small.remove(removable)
                minimal = prod(small)
                terms = divisor_terms(small)
                assert modulus <= minimal < modulus*bound
                assert max(v for v in terms if v != minimal) < modulus
                assert sum(terms.values()) == minimal**2
                assert terms[minimal] == minimal**2*prod(1-F(1, p*p) for p in set(small))
                assert sum(w for v, w in terms.items() if v < modulus) == minimal**2-terms[minimal]
                counts["smooth"] += 1
                counts["repeated"] += len(set(small)) < len(small)
    assert counts["large"]+counts["smooth"] == 6*63*3
    assert counts["truncated"] and counts["repeated"]
    print("branch control", dict(counts))


def physical():
    n, height, d = 166_096_853, 332_192_808, 166_094_357
    bits, cutoff, cap = 11_060_000, 12_800_000, 13
    assert bits+2 <= d and cutoff+64 < n
    assert cap*cutoff >= height-d and (cap-1)*cutoff < d
    assert 4*2**2 <= cutoff  # 1+2^(bits+2)/cutoff < 2^bits.
    remaining = n-(cap+2)*bits-28
    assert remaining > 196_000
    delta = F(5, cutoff)
    assert delta*d > F("64.8")
    assert 64*delta < 1 and F(31, 32)**13 < F(3, 4)
    # 1130^(delta-1) <= 2^(11 delta)/1130 < 1/1001.
    assert 1/(1130*(1-11*delta*HI)) < F(1, 1001)
    # Bound the integral by the first ten terms and a geometric tail.
    x = 5*HI
    integral = sum(x**j/(j*factorial(j)) for j in range(1, 11))
    integral += x**11/(11*factorial(11))/(1-x/11)
    euler = F("1.001")*(integral+F("5.4")*31/(cutoff*LO))/LO
    assert integral < F("11.78530") and euler < F("17.020")
    # The smooth probability is below 2^-20 * (1+D/K)*2^(-.8).
    assert 2**4 > F(3, 2)**5
    assert F(2, 3)*(1+F(1, 2**64))+F(1, 2**19)+F(1, 2**100) < 1
    print("caps: large-product saving, integral upper, Euler log2 upper, delta*d",
          remaining, float(integral), float(euler), float(delta*d))
    # Also check a weaker bound using only a chord and a single smooth subproduct.
    first, size = 1_000_000, 3_000_000
    assert 56*size >= height-d and 58*first+28 < n-100
    assert F("1.001")*31*(1+F(".4")/(size*LO)) < 45*LO
    assert F(5, size)*(d-size) > 24+45+101
    base = (bits-1)*2*F(".0066899224")
    upper = base+(bits-1)*4*F(".001")
    print("single-label sequential prefix hours", float(base/3600), float(upper/3600))


if __name__ == "__main__":
    trace_control()
    branch_control()
    physical()
