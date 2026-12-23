"""One-call weights, direct positive pairs and coprimality controls."""

from collections import Counter
from functools import cache
from math import gcd, isqrt, prod

from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelterminalpull import indices, positive_pairs
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelterminalslope import prime
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarymoment import clips, label, transform


def wheel_primes():
    choices = []
    for b in range(10):
        z = 2 << b
        for r in range(1, isqrt((1 << 23)-6*z*z)+1, 2):
            p = r*r+6*z*z
            if r % 3 and prime(p):
                assert p % 24 == 1 and p not in [a for a, _, _ in choices]
                choices.append((p, r, z))
                break
        else:
            raise AssertionError(b)
    print("Wheel p,r,z", choices)
    return choices


@cache
def pairs(n):
    return tuple(positive_pairs(n, 1, 6))


def bit(r, z, p, j):
    return (label(r, z, p) & j) == j


def moment(n, p, j):
    return sum(bit(r, z, p, j) for r, z in pairs(n)) % 2


def branch(n, j):
    return sum(len(pairs(n-24*j*j*w*w))
               for w in range(1, isqrt(n//(24*j*j))+1, 2)) % 2


def images(pair, factors):
    values = [pair]
    for _, a, b in factors:
        values = [(abs(a*r-sign*6*b*z), abs(a*z+sign*b*r))
                  for r, z in values for sign in (-1, 1)]
    return values


def singles(choices):
    stats = Counter()
    for b in range(4):
        j = 1 << b
        p, a, z = choices[b]
        period = 8*j
        kept = omitted = 0
        first = None
        for u in range(64):
            n = 7+24*u
            plain = len(pairs(n)) % 2
            value = moment(p*n, period, j)
            if n % p == 0:
                stats["overlap"] += 1
                value ^= moment(n//p, period, j)
            assert value == plain
            stats["checks"] += 1
            if n % p:
                high = branch(p*n, j)
                if high != plain:
                    omitted += 1
                    if first is None:
                        first = n
                else:
                    kept += 1
                for pair in pairs(n):
                    children = images(pair, [(p, a, z)])
                    labels = [label(r, s, period) for r, s in children]
                    assert labels[0] ^ labels[1] == j
                    stats["sibling pairs"] += 1
        print("J", j, "leading only hits/errors", kept, omitted, "first error", first)
    for b, n in ((0, 7*73), (0, 7*73*73), (1, 7*97)):
        p = choices[b][0]
        j = 1 << b
        raw = moment(n*p, 8*j, j)
        assert raw ^ moment(n//p, 8*j, j) == len(pairs(n)) % 2
        stats["repaired"] += 1
        stats["ignored shared prime"] += raw != len(pairs(n)) % 2
    print("Singles", dict(stats))


def arbitrary(choices):
    stats = Counter()
    masks = [[] for _ in range(8)]
    for value in range(1, 256):
        table = [(value >> i) & 1 for i in range(8)]
        coefficients = transform(table[::-1])[::-1]
        masks[max(i for i, v in enumerate(coefficients) if v)].append(value)
    for j, group in enumerate(masks):
        factors = [choices[b] for b in indices(j)]
        multiplier = prod(p for p, _, _ in factors)
        assert len(group) == 1 << j
        for n in range(7, 7+24*8, 24):
            assert gcd(n, multiplier) == 1
            seen = []
            for pair in pairs(n):
                children = images(pair, factors)
                seen.extend(children)
                for f in group:
                    weight = sum((f >> label(r, z, 32)) & 1 for r, z in children)
                    assert weight % 2 == 1
                    stats["pulled pairs"] += 1
                    stats["kept before parity"] += weight
            actual = pairs(multiplier*n)
            assert len(set(seen)) == len(seen) and sorted(seen) == sorted(actual)
            for f in group:
                parity = sum((f >> label(r, z, 32)) & 1 for r, z in actual) % 2
                assert parity == len(pairs(n)) % 2
                stats["bits"] += 1
            stats["scaled conics"] += 1
            stats["input pairs"] += len(pairs(n))
            stats["output pairs"] += len(actual)
    print("Masks", dict(stats))


def gate(j):
    bits = list(indices(j))
    gaps = {a-b for a in bits for b in bits if a > b}
    c = prod(4**k-1 for k in gaps)
    factors = []
    for i in bits:
        z = c*(2 << i)
        m = 1+6*z*z
        assert all(gcd(m, other) == 1 for other, _, _ in factors)
        factors.append((m, 1, z))
    return factors


def gated():
    stats = Counter()
    first = None
    for j in (1, 2, 3, 4):
        factors = gate(j)
        multiplier = prod(m for m, _, _ in factors)
        for n in range(7, 7+24*12, 24):
            selected = Counter()
            for r, z in pairs(multiplier*n):
                if all(((z-b*r) % m == 0) != ((z+b*r) % m == 0) for m, _, b in factors):
                    selected[r, z] = 1
            generated = Counter(v for pair in pairs(n) for v in images(pair, factors))
            assert selected == Counter({v: 1 for v, count in generated.items() if count % 2})
            result = sum(bit(r, z, 32, j) for r, z in selected) % 2
            assert result == len(pairs(n)) % 2
            stats["gates"] += 1
            stats["shared"] += gcd(n, multiplier) > 1
            stats["before"] += len(pairs(multiplier*n))
            stats["after"] += len(selected)
            if moment(multiplier*n, 32, j) != result:
                stats["ignored gate"] += 1
                if first is None:
                    first = (j, n, multiplier)
    print("Congruences", dict(stats), "first ungated error", first)


def powers():
    stats = Counter()
    for j in (1, 2):
        for n in range(7, 7+24*8, 24):
            if n % 7 == 0:
                continue
            upper = moment(7**(2*j)*n, 8*j, j)
            lower = moment(7**(2*j-2)*n, 8*j, j)
            assert upper ^ lower == len(pairs(n)) % 2
            if n % 31:
                assert moment(31*7**(2*j-1)*n, 8*j, j) == len(pairs(n)) % 2
            stats["both powers"] += 1
            stats["missed lower"] += lower
            stats["one composite"] += n % 31 != 0
    print("Powers", dict(stats))


def signed(choices):
    for b in (0, 1):
        j = 1 << b
        p, a, v = choices[b]
        stats = Counter()
        for d in (16, 32, 64):
            for h, block, kept in clips(d):
                for t in kept:
                    n = h*h-2*t*t
                    if n % p == 0:
                        stats["outside clean case"] += 1
                        continue
                    shift = (t-1)//4 % (2*j)
                    def selected(r, z):
                        return bool(((z*z-1)//8+shift) & j)
                    before = pairs(n)
                    after = pairs(p*n)
                    assert len(after) == 2*len(before)
                    assert sum(selected(*pair) for pair in after) == len(before)
                    for pair in before:
                        assert sum(selected(*child) for child in images(pair, [(p, a, v)])) == 1
                    stats["slots"] += 1
                    stats["input pairs"] += len(before)
                    stats["output pairs"] += len(after)
                    stats["zeros"] += not before
                    stats["odd"] += len(before) % 2
        print("Signed", j, dict(stats))


if __name__ == "__main__":
    choices = wheel_primes()
    singles(choices)
    arbitrary(choices)
    gated()
    powers()
    signed(choices)
