"""Ordinary pair tags, coefficient ranks and finite determinant-fiber controls."""

from collections import Counter, defaultdict
from math import gcd, isqrt

import numpy as np
from flint import fmpz

from prime_norm_window_wheel_quarticgaussian import rows, value
from prime_norm_window_wheel_quarticrayspin import octic_class


LIMIT = 1 << 18


def tags(bits, bound):
    radius = isqrt(bound)
    output = []
    for coefficient, gap in ((1, 4), (2, 2)):
        ordinary = Counter()
        primitive = Counter()
        residues = defaultdict(list)
        modulus = 1 << bits
        for x in range(1, radius+1, 2):
            residues[x*x % modulus].append(x)
        for y in range(gap, radius+1, 2*gap):
            other = coefficient*y*y
            for x in residues.get((1-other) % modulus, ()):
                n = x*x+other
                if n <= bound:
                    ordinary[n] += 1
                    if gcd(x, y) == 1:
                        primitive[n] += 1
        output.append((ordinary, primitive))
    return output


def classify(n, tables, stats):
    factors = [(int(p), e) for p, e in fmpz(n).factor()]
    odd = [(p, e) for p, e in factors if e % 2]
    assert odd and n % 16 == 1
    actual = [table[n] % 2 for table, _ in tables]
    primitive = [table[n] % 2 for _, table in tables]
    joint = False
    for i, residue in enumerate((5, 3)):
        expected = False
        primitive_tag = False
        if len(odd) == 1:
            p, e = odd[0]
            tag = octic_class(p) == 2
            if i == 1 and p % 16 == 9:
                tag = not tag
            expected = e % 4 == 1 and tag
            primitive_tag = len(factors) == 1 and tag
            if tag and e % 4 == 3:
                stats["lost", i] += 1
        elif len(odd) == 2:
            expected = all(p % 8 == residue and e % 4 == 1 for p, e in odd)
            primitive_tag = len(factors) == 2 and all(p % 8 == residue for p, e in odd)
        assert actual[i] == expected, (n, i, factors, actual, expected)
        assert primitive[i] == primitive_tag
    if len(odd) == 1:
        p, e = odd[0]
        joint = e % 4 == 1 and p % 16 == 1 and octic_class(p) == 2
    assert bool(all(actual)) == joint
    if joint:
        stats["joint"] += 1
        if len(factors) != 1 or factors[0][1] != 1:
            stats["joint composites"] += 1
            stats.setdefault("example", (n, factors))
    stats["nonsquares"] += 1
    return factors, actual


def series():
    lower = sum(1 << (i*i) for i in range(1, isqrt(LIMIT)+1, 2))
    truncation = (1 << (LIMIT+1))-1
    columns = []
    for degree in range(9, 130, 8):
        upper = 0
        for i in range(1, isqrt(LIMIT//8)+1, 2):
            upper ^= lower << (8*i*i)
        lower = upper & truncation
        assert (lower & -lower).bit_length()-1 == degree
        columns.append(lower.to_bytes(LIMIT//8+1, "little"))
    return columns


def admit(basis, word):
    while word:
        bit = word.bit_length()-1
        if bit not in basis:
            basis[bit] = word
            break
        word ^= basis[bit]


def finite():
    columns = series()
    bases = {k: {} for k in range(1, 64, 8)}
    values = defaultdict(Counter)
    stats = Counter()
    tables = tags(3, LIMIT)
    for n in range(9, LIMIT+1, 8):
        if isqrt(n)**2 == n:
            continue
        word = sum(((column[n//8] >> (n % 8)) & 1) << j for j, column in enumerate(columns))
        bits = [(word >> j) & 1 for j in (1, 0)]
        assert bits == [table[n] % 2 for table, _ in tables]
        if n % 16 == 1:
            factors, actual = classify(n, tables, stats)
            assert actual == bits
        else:
            factors = [(int(p), e) for p, e in fmpz(n).factor()]
        if min(p for p, _ in factors) <= 32 or any(e != 1 for p, e in factors):
            continue
        if len(factors) not in (1, 2):
            continue
        name = "prime" if len(factors) == 1 else "product"
        values[n % 16, name].update((label for label, hit in
            zip(("all", "A", "B", "sum", "both"), (1, *bits, bits[0]^bits[1], all(bits))) if hit))
        if name == "product":
            admit(bases[n % 64], word)
    print("Ordinary tags dense", dict(stats))
    print("Binary product ranks", {k: len(v) for k, v in bases.items()})
    print("By class and input", {k: dict(v) for k, v in values.items()})
    for a in (8, 9):
        stats = Counter()
        bound = (1 << (2*a))+(1 << a)
        tables = tags(2*a, bound**2)
        for v, s in rows():
            classify(value(a, v, s*(-1)**a), tables, stats)
        print("Panel", a, dict(stats))


def character(odd):
    return int(odd % 8 in (5, 7))


def walks():
    peaks = {}
    checks = 0
    for k in range(4, 8):
        q = 1 << k
        for s in range(2, k+1):
            n = 1 << s
            # (d,j) acts on the n-th root by rotation j and on roots of unity by d.
            classes = defaultdict(list)
            for d in range(1, q, 2):
                for j in range(character(d), n, 2):
                    square = d*d % q
                    shift = (d+1)*j % n
                    classes[square].append(shift)
                    conjugate_square = (1-d)*(-1-j) % n
                    assert ((conjugate_square-shift) % 4 == 2) == (d % 8 in (3, 5))
                    checks += 1
            steps = np.zeros(n//2, dtype=np.int64)
            for shifts in classes.values():
                assert len(shifts) == 2*n
                multiplicities = Counter(shifts)
                for left, count in multiplicities.items():
                    for right, hits in multiplicities.items():
                        assert (left-right) % 2 == 0
                        steps[((right-left) % n)//2] += count*hits
            modes = np.fft.fft(steps/steps.sum())
            assert max(abs(modes.imag)) < 1e-12
            peak = max(abs(modes[1:]))
            assert peak <= .5+1e-12
            peaks[k, s] = round(float(peak), 8)
            # Appending an invisible quadratic coordinate leaves all steps even.
            bad_steps = np.column_stack((steps, np.zeros_like(steps)))
            assert np.fft.fftn(bad_steps/bad_steps.sum())[0, 1].real > .9999999
    print("Dihedral sign exchanges and largest nontrivial eigenvalues", checks, peaks)


if __name__ == "__main__":
    finite()
    walks()
