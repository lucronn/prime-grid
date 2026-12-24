"""Choose a cyclic four-mark formula by pair balance, then price insertion."""

from collections import Counter
from fractions import Fraction
from itertools import combinations

import gfn_family_four_mask_bound as bounds


def progressions():
    forms = {}
    for step in range(1, 16):
        for start in range(1, 32):
            bits = {(start+step*i) % 32 for i in range(8)}
            if len(bits) == 8 and 0 not in bits:
                forms.setdefault(sum(1 << b for b in bits), (step, start))
    return forms


def formula(triple, c):
    x, y = c % 8, c // 8
    mask = 1
    for (step, start), index in zip(triple, (x, y, x ^ y), strict=True):
        mask |= 1 << ((start+step*index) % 32)
    return mask


def choose():
    forms = progressions()
    sets = list(forms)
    later = {a: {b for b in sets[i+1:] if not a & b} for i, a in enumerate(sets)}
    # Contributions within each progression are impossible. Each pair with
    # position zero appears eight times in the 64 unrotated blocks.
    adjust = {}
    for a in sets:
        adjust[a] = [8*((a >> j & 1)+(a >> (32-j) & 1)) -
                     (bounds.rotate(a, j) & a).bit_count() for j in range(1, 17)]

    scores = []
    for a in sets:
        for b in later[a]:
            for c in later[a] & later[b]:
                union = a | b | c
                score = 0
                for j in range(1, 17):
                    count = (bounds.rotate(union, j) & union).bit_count()
                    count += adjust[a][j-1]+adjust[b][j-1]+adjust[c][j-1]
                    score += (1 if j == 16 else 2)*count**2
                scores.append((score, (forms[a], forms[b], forms[c])))

    for rank, (score, triple) in enumerate(sorted(scores), 1):
        seeds = [formula(triple, c) for c in range(64)]
        rotated = {bounds.rotate(v, r) for v in seeds for r in range(32)}
        if len(rotated) == 2048:
            print("Progressions, disjoint triples and first legal rank", len(forms), len(scores), rank)
            print("Steps and starts", triple)
            counts = Counter()
            for mask in rotated:
                bits = [b for b in range(32) if mask & (1 << b)]
                assert len(bits) == 4
                counts.update(combinations(bits, 2))
            assert sum(counts.values()) == 2048*6
            assert sum(n*n for n in counts.values()) == 16*score
            print("Multiplicity by distance", [counts[0, j] for j in range(1, 17)])
            return seeds
    raise AssertionError("No disjoint triple produced distinct masks")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Coverage checks require assertions")
    seeds = choose()
    bounds.boundary_checks(seeds)
    model = bounds.orbit_models(seeds)

    def rates(d):
        return {"three": bounds.split_rules(d)["three"], "formula": model(d)["insert64"]}

    result = bounds.summarize(rates)
    reads, control = result["three"]
    peak = result["formula"][1]
    margin = Fraction(1, 10**17)
    bank = Fraction("2.020694")
    print("Independent reduction, shared lower bound and excess relative to bank",
          float(1-peak/control), float(1-(peak+margin)/(control-Fraction(496, 1024)*(reads+margin))),
          float(peak/bank-1))
    assert 5*(peak+margin) < 4*control
    assert 100*(peak+margin) < 104*(bank-Fraction("0.0000005"))
