"""Exhaustive small controls for shortened challenge arguments and cost envelopes."""

from collections import Counter
from itertools import combinations, product
from math import log, sqrt

from structure import primes_through


OMEGA = complex(-0.5, sqrt(3)/2)
ROOTS = (1, OMEGA, OMEGA.conjugate())
SPLIT = [p for p in primes_through(127) if p % 3 == 1]


def labels(p):
    """Local cubic character labels, with -1 reserved for a zero base."""
    residues = sorted({pow(x, (p-1)//3, p) for x in range(1, p)})
    assert len(residues) == 3 and residues[0] == 1
    return [-1]+[residues.index(pow(x, (p-1)//3, p)) for x in range(1, p)]


def envelope():
    counts = Counter()
    for size in range(2, 7):
        for zeros in product(range(3), repeat=size):
            bits = [i not in zeros for i in range(3)]
            calls = 2+int(bits[0] != bits[1])
            forced = set(zeros[:2]) == {0, 1}
            assert calls <= 3-int(forced)
            assert sum(bits) != 2 or zeros[0] == zeros[1]
            counts["cases"] += 1
            counts["forced saving"] += forced
    print("ternary envelope", dict(counts))


def weighted(table):
    for x in (256, 4096):
        weights = [(ell, log(ell)*(ell/x)*(1-(ell/x)**2)) for ell in primes_through(x)]
        total = sum(w for _, w in weights)
        worst = 0
        for p in SPLIT:
            v = table[p]
            bias = sum(w*ROOTS[v[ell % p]] for ell, w in weights if ell % p)/total
            worst = max(worst, abs(bias))
            mass = [sum(w for ell, w in weights if v[ell % p] == i)/total for i in range(3)]
            assert abs(sum(mass[i]*ROOTS[i] for i in range(3))-bias) < 1e-12
        maximum_pass = 0
        for p, q in combinations(SPLIT, 2):
            a, b = table[p], table[q]
            for sign in (1, -1):
                direct = symbol = unit = 0
                for ell, w in weights:
                    i, j = a[ell % p], b[ell % q]
                    if i < 0 or j < 0:
                        continue
                    unit += w
                    if i == sign*j % 3:
                        direct += w
                    symbol += w*ROOTS[i]*ROOTS[-sign*j % 3]
                assert abs(direct-(unit+2*symbol.real)/3) < 1e-11*total
                maximum_pass = max(maximum_pass, direct/total)
        print("weighted X, primes, largest single bias, largest pair pass",
              x, len(weights), worst, maximum_pass)


def complete_sums(p, v):
    """Evaluate simultaneous complete sums by a ternary Fourier transform.

    On a zero site, averaging the three labels implements the zero value of
    either nontrivial character and one for the constant character.
    """
    length = 3**7
    values = [0]*length
    for r in range(p):
        word = [v[(r+j) % p] for j in range(7)]
        options = [range(3) if i < 0 else (i,) for i in word]
        for filled in product(*options):
            index = sum(i*3**j for j, i in enumerate(filled))
            values[index] += 3**(-word.count(-1))
    for j in range(7):
        stride = 3**j
        for start in range(0, length, 3*stride):
            for i in range(start, start+stride):
                a, b, c = values[i], values[i+stride], values[i+2*stride]
                values[i] = a+b+c
                values[i+stride] = a+ROOTS[1]*b+ROOTS[2]*c
                values[i+2*stride] = a+ROOTS[2]*b+ROOTS[1]*c
    assert abs(values[0]-p) < 1e-9
    for i in range(1, length):
        sites = sum(i//3**j % 3 != 0 for j in range(7))
        assert abs(values[i]) <= (sites-1)*sqrt(p)+1e-9
    return length-1


def local(r, p, v):
    anchor = v[r]
    if anchor <= 0:
        return None
    return [anchor*x % 3 if x >= 0 else -1 for x in (v[(r+j) % p] for j in range(1, 7))]


def translated(table):
    counts = Counter()
    words = {}
    for p in SPLIT:
        counts["Fourier words"] += complete_sums(p, table[p])
        words[p] = [local(r, p, table[p]) for r in range(p)]
    for p, q in combinations(SPLIT, 2):
        prefix = [0]*7
        saving = 0
        for a, b in product(words[p], words[q]):
            if a is None or b is None:
                continue
            prefix[0] += 1
            saving += (a[0], b[0]) in ((0, 2), (2, 0))
            for j, (u, v) in enumerate(zip(a, b), 1):
                if u != v or u < 0:
                    break
                prefix[j] += 1
        for j, hits in enumerate(prefix):
            assert hits/(p*q) <= 4/(9*3**j)+4*j*j/sqrt(p*q)+1e-12
            counts["prefixes"] += 1
        lower = 8
        for r in (p, q):
            lower *= max(0, 1/9-1/sqrt(r)-2/r)
        assert saving/(p*q) >= lower
        counts["saving checks"] += 1
        counts["origins"] += p*q
        counts["six passes"] += prefix[-1]
    print("translated controls", dict(counts))


def exceptional(table):
    # Deliberately collide at 7 and 13. Repeated integer offsets abort the bank.
    shifts = (0, 1, 7, 14)
    differences = [b-a for a, b in combinations(shifts, 2)]
    assert all(differences)
    bad = {p for p in table if len({x % p for x in shifts}) < len(shifts)}
    assert bad == {p for p in table if any(d % p == 0 for d in differences)} == {7, 13}
    assert 0 in [b-a for a, b in combinations((0, 1, 1), 2)]
    for p, v in table.items():
        for r in range(p):
            assert (v[(r+1) % p] == -1) == (r == p-1)


if __name__ == "__main__":
    table = {p: labels(p) for p in SPLIT}
    envelope()
    weighted(table)
    translated(table)
    exceptional(table)
