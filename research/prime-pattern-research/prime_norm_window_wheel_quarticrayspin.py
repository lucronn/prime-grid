"""Dyadic Gaussian rays and a restricted parity check for signed quartics."""

from collections import Counter, defaultdict
from fractions import Fraction
from math import gcd, isqrt
from random import Random
import sys
from time import process_time

from flint import fmpz, nmod_poly

from prime_norm_window_wheel_quarticray import discriminant, orbit_index

from prime_norm_window_wheel_quarticgaussian import rows, value
from prime_norm_window_wheel_quarticprogression import EXAMPLES
from prime_norm_window_wheel_quarticthreeforms import prime_list


def v2(x):
    assert x
    return (x & -x).bit_length()-1


def mul(z, w, modulus):
    x, y = z
    a, b = w
    return (x*a-y*b) % modulus, (x*b+y*a) % modulus


def powers(z, modulus):
    out = [(1, 0)]
    while True:
        nxt = mul(out[-1], z, modulus)
        if nxt == (1, 0):
            return out
        out.append(nxt)


def ray_checks():
    size = fibers = 0
    for h in range(4, 10):
        modulus = 1 << h
        z = (-1, -2)  # primary associate of 1+2i
        delta = (-3*pow(5, -1, modulus), -4*pow(5, -1, modulus))
        generators = powers(z, modulus)
        kernel = powers(delta, modulus)
        assert len(generators) == modulus//2 and len(kernel) == modulus//4
        seen = set()
        groups = defaultdict(set)
        for u, one in enumerate(generators):
            for v, two in enumerate(kernel):
                x, y = mul(one, two, modulus)
                assert (x+y) % 4 == 1 and y % 2 == 0
                norm = (x*x+y*y) % (2*modulus)
                assert norm == pow(5, u, 2*modulus)
                seen.add((x, y))
                if u % 2 == 0:
                    assert y % 16 == (2*u-4*v) % 16
                    groups[norm, y % 16].add(y)
        assert len(seen) == modulus*modulus//8
        assert all(ys == set(range(r, modulus, 16)) for (_, r), ys in groups.items())
        assert len(groups) == modulus
        size += len(seen)
        fibers += len(groups)
    print("Primary units and norm/low-digit fibers", size, fibers)


def commutators():
    checks = 0
    for n in range(8, 193, 8):
        part = 1 << v2(n)
        odd = n//part
        u = next(a for a in range(5, n+1, part) if (a-2) % odd == 0)
        assert gcd(n, u) == 1 and gcd(2*(u-1), n) == 8
        for m in range(1, n, 2):
            # Compare the translations of kappa*sigma and sigma*kappa.
            comm = (-1-m)-(m-u)
            assert gcd(comm*odd, n) == 2*odd
            assert (4*comm) % gcd(n, 2*(u-1)) == 0
            checks += 1
    print("Even translation and fourth-power cancellation checks", checks)


def octic_class(p):
    if pow(-2, (p-1)//4, p) != 1:
        return 2
    return 4 if pow(-2, (p-1)//8, p) == 1 else 3


def gauss(p):
    # Cornacchia with the first small nonresidue as a source of sqrt(-1).
    witness = 2
    while pow(witness, (p-1)//2, p) != p-1:
        witness += 1
    x = pow(witness, (p-1)//4, p)
    a, b = p, min(x, p-x)
    while b*b > p:
        a, b = b, a % b
    c = isqrt(p-b*b)
    assert b*b+c*c == p
    return (b, c) if b % 2 else (c, b)


def octic_checks():
    by_square = {x*x+y*y: y for x in range(1, 256, 2) for y in range(4, 256, 4)}
    histogram = Counter()
    changed = 0
    next_bit = defaultdict(dict)
    for p in prime_list(65536):
        if p % 8 != 1:
            continue
        y = by_square[p]
        assert gauss(p)[1] == y
        r = min(v2(y), 4)
        assert r == octic_class(p)
        histogram[r] += 1
        if p % 16 == 9 and r >= 3:
            assert (pow(2, (p-1)//8, p) == 1) != (r == 4)
            changed += 1
        if p % 16 == 1 and r == 4:
            key = (p % 32, y % 16)
            bit = pow(-2, (p-1)//16, p) == 1
            next_bit[key].setdefault(bit, p)
    assert changed and any(len(vals) == 2 for vals in next_bit.values())
    print("Prime classes, wrong sign mismatches, next bit", dict(histogram), changed, dict(next_bit))
    total = 0
    for _, _, _, _, _, items in EXAMPLES:
        for p, _, _, _, _, d in items:
            x, y = gauss(p)
            assert min(v2(y), 4) == octic_class(p)
            k = v2(p-1)
            i = max(j for j in range(1, k+1) if pow(-2, (p-1) >> j, p) == 1)
            assert v2(d) == min(k, v2(12)+i)
            total += 1
    print("Prior matching examples", total)


def model(k, w):
    remaining = k-w
    if remaining <= 1:
        return Fraction(1, 2), Fraction(1, 4), Fraction(1, 4)
    z = 1+Fraction(2, 4**remaining)
    first = Fraction(3, 4)/z
    second = Fraction(3, 16)/z
    return first, second, 1-first-second


def cyclic():
    tests = 0
    for k in range(3, 12):
        size = 1 << k
        for w in range(k+3):
            masses = Counter()
            restored = Counter()
            for rotation in range(0, size, 2):
                order = gcd(rotation, size)
                index = gcd(rotation << w, size)
                masses[min(4, v2(order)+1)] += Fraction(2, index)
                restored[min(4, v2(order)+1)] += Fraction(2, index)*(index//2)
                tests += 1
            assert tuple(masses[r]/sum(masses.values()) for r in (2, 3, 4)) == model(k, w)
            assert [restored[r] for r in (2, 3, 4)] == [size//4, size//8, size//8]
    print("Cyclic index weights", tests)


def incidence():
    panel = [(v, s) for v, s in rows() if abs(v) <= 9]
    before = Counter()
    matching = Counter()
    weighted = Counter()
    checked = maximum = 0
    for p in prime_list(262144):
        if p % 32 != 1:
            continue
        r = octic_class(p)
        i = orbit_index(p)
        d = i*gcd(2, (p-1)//i)
        weight = 1 << (v2(d)-1)
        if p < 4096:
            direct = Counter()
            residue = pow(-2, 6, p)
            for _ in range(p-1):
                residue = (4*residue) % p
                direct[residue] += 1
            assert set(direct.values()) == {d}
        for v, s in panel:
            if discriminant(v) % p == 0:
                continue
            f = nmod_poly([1, 0, v % p, s % p, 1], p)
            for root, multiplicity in f.roots():
                assert multiplicity == 1
                root = int(root)
                success = pow(root, (p-1)//d, p) == 1
                if p < 4096:
                    assert success == (root in direct)
                    checked += 1
                if pow(root, (p-1)//2, p) != 1:
                    assert not success
                    continue
                before[r] += 1
                if success:
                    matching[r] += 1
                    weighted[r] += weight
                    maximum = max(maximum, weight)
    for name, data in (("admitted", before), ("matching", matching), ("weighted", weighted)):
        print(name, [data[j] for j in (2, 3, 4)], data[2]/sum(data.values()))
    print("Panel, independent comparisons, maximum weight", len(panel), checked, maximum)


def restricted(a, coefficient):
    scale = 1 << a
    step = scale*scale
    bound = step+scale
    shift = 4 if coefficient == 1 else 2
    by_residue = defaultdict(list)
    for x in range(1, bound, 2):
        by_residue[x*x % step].append(x)
    hits = Counter()
    for y in range(shift, bound, 2*shift):
        second = coefficient*y*y
        for x in by_residue.get((1-second) % step, ()):
            if gcd(x, y) == 1:
                hits[x*x+second] += 1
    return hits


def leaks():
    for a in (8, 9):
        gaussian, other = (restricted(a, c) for c in (1, 2))
        stats = Counter()
        examples = {}
        for v, s in rows():
            n = value(a, v, s*(-1)**a)
            factors = [(int(p), e) for p, e in fmpz(n).factor()]
            prime = factors == [(n, 1)]
            target = prime and octic_class(n) == 2
            got = [bool(table[n] % 2) for table in (gaussian, other)]
            assert all(got) == target
            stats["target"] += target
            for result, residue in zip(got, (5, 3), strict=True):
                leak = len(factors) == 2 and all(p % 8 == residue and e % 2 for p, e in factors)
                assert result == (target or leak)
                if leak:
                    stats[residue] += 1
                    examples.setdefault(residue, (n, factors))
        assert len(examples) == 2
        print("Restricted parities a, target and leaks, examples", a, dict(stats), examples)
    assert 41 == 5**2+4**2 == 3**2+2*4**2 and octic_class(41) == 2


def band(first, last, check):
    blocks = []
    primes = set()
    counts = Counter()
    expected = 0.0
    for a in range(first, last+1):
        if (a-first) % 2 == 0:
            blocks.append([0, 0])
        for v, s in rows():
            n = value(a, v, s*(-1)**a)
            if not fmpz(n).is_prime():
                continue
            assert n not in primes
            primes.add(n)
            r = octic_class(n)
            if check:
                assert min(4, v2(gauss(n)[1])) == r
            counts[r] += 1
            blocks[-1][int(r != 2)] += 1
            k = 2*a+v2(v)
            assert k == v2(n-1)
            expected += float(model(k, 1)[0])
    assert len(primes) == sum(counts.values())
    print("Band, labels, primes, distribution, blocks", (first, last),
          (last-first+1)*len(rows()), len(primes), dict(counts), blocks)
    return blocks, expected


def summarize(blocks, expected):
    rng = Random(423)
    total = sum(p+q for p, q in blocks)
    hits = sum(p for p, q in blocks)
    draws = []
    four = [(a+c, b+d) for (a, b), (c, d) in zip(blocks[::2], blocks[1::2], strict=True)]
    exchanges = 1 << len(blocks)
    beats = sum(sum(block[(mask >> i) & 1] for i, block in enumerate(blocks)) >= hits
                for mask in range(exchanges))
    for _ in range(4095):
        sample = rng.choices(four, k=len(four))
        draws.append(sum(p for p, q in sample)/sum(p+q for p, q in sample))
    draws.sort()
    print("Recall, interval, randomization, model, residual", hits/total,
          (draws[102], draws[-103]), beats/exchanges, expected/total, (hits-expected)/total)


if __name__ == "__main__":
    started = process_time()
    if sys.argv[1:] == ["incidence"]:
        cyclic()
        incidence()
    elif sys.argv[1:] == ["second"]:
        summarize(*band(28, 51, False))
    else:
        assert len(sys.argv) == 1
        ray_checks()
        commutators()
        octic_checks()
        cyclic()
        leaks()
        print("Controls CPU", process_time()-started)
        started = process_time()
        summarize(*band(16, 27, True))
    print("Band CPU", process_time()-started)
