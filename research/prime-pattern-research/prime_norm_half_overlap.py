"""Check the overlapping parity root on the same eight-row costs as balanced XOR."""

from collections import Counter
from fractions import Fraction as F
from itertools import product

from prime_norm_half_rounds import CUTS, L, PAIR, U, V, certify, cost, search, success


def scores(q):
    z = 1-2*q
    miss = (1-q)**2*(1+z**2)/2
    first_miss = (1+2*z**3+z**2)/4
    return {
        "split": 1-(1+z**4)*miss/2,
        "disjoint": 1-(1+z**2)**2*miss/4,
        "overlap": 1-first_miss*miss,
        "three": 1-miss**2,
        "any": 1-(1-q)**8,
    }


def choose(mask, rule):
    if rule == "any":
        return next((i for i in range(8) if mask >> i & 1), 7)
    a = (mask & 3).bit_count() % 2
    b, c = (mask >> 2) & 1, (mask >> 3) & 1
    yes = {
        "split": a ^ b ^ c,
        "disjoint": a | (b ^ c),
        "overlap": (a ^ b) | (a ^ c),
        "three": a | b | c,
    }[rule]
    start = 0 if yes else 4
    if not (mask >> start & 3).bit_count() % 2:
        start += 2
    chosen = start if mask >> start & 1 else start+1
    assert not yes or mask >> chosen & 1
    return chosen


def trees():
    for rule in scores(F(1, 10)):
        wins = Counter()
        for mask in range(256):
            if mask >> choose(mask, rule) & 1:
                wins[mask.bit_count()] += 1
        for q in (F(1, 20), F(1, 10), F(1, 5), F(1, 2)):
            exact = sum(count*q**k*(1-q)**(8-k) for k, count in wins.items())
            assert exact == scores(q)[rule]
            assert (scores(q)["overlap"] > scores(q)["disjoint"]) == (q < F(1, 2))
        print(rule, "counts by odd weight", [wins[k] for k in range(9)])
    # A three-prime row can have the same rank XOR and parity as a singleton.
    assert (1 ^ 2 ^ 3) == 0 and choose(1, "overlap") == 0


def last_query(words):
    for query in range(16):
        common = [15, 15]
        for mask in words:
            common[(mask & query).bit_count() % 2] &= mask
        if all(common):
            return True
    return False


def roots():
    feasible = Counter()
    for colors in product((1, 2, 3), repeat=4):
        masks = [sum(((c >> j) & 1) << i for i, c in enumerate(colors)) for j in (0, 1)]
        accepted = [word for word in range(16)
                    if any((word & b).bit_count() % 2 for b in masks)]
        assert all(1 << j in accepted for j in range(4))
        for query in range(16):
            branches = [[], []]
            for word in accepted:
                branches[(word & query).bit_count() % 2].append(word)
            if all(last_query(branch) for branch in branches):
                chosen = [c for j, c in enumerate(colors) if query >> j & 1]
                assert len(chosen) == 2 and len(set(chosen)) == 1
                feasible[tuple(sorted(Counter(colors).values()))] += 1
    assert feasible[(1, 1, 2)]
    print("root/query pairs", 81*16, "feasible by multiplicities", dict(feasible))


def compare():
    records = []
    earlier = tuple((64+j) << 28 for j in range(64))
    for cutoff in earlier+CUTS:
        record = search(8, cutoff, "split")
        _, width, _, _ = record
        p = width*U/L-width*(width-1)*PAIR/L**2
        assert 0 < p < width*V/L < F(".88")/8
        candidate = scores(float(p))
        net = record[0]+candidate["overlap"]-candidate["split"]
        records.append((net, cutoff, record))
    threshold = F(".502")
    idx = next(i for i, (net, _, _) in enumerate(records) if net > threshold)
    assert F("1.76")*(1-F("1.76")/8)**7 > F(1, 4)
    for i in range(max(0, idx-1), idx+1):
        approx, cutoff, record = records[i]
        _, width, h, j = record
        net, _ = certify(8, cutoff, "split", record)
        p = width*U/L-width*(width-1)*PAIR/L**2
        gross = scores(p)
        assert gross["split"] == success(8, p, "split")
        corrected = {k: net+v-gross["split"] for k, v in gross.items()}
        assert abs(float(corrected["overlap"])-approx) < 1e-10
        assert (corrected["overlap"] > threshold) == (i == idx)
        print("cutoff, width, moment, grid", cutoff, width, h, j)
        print("floors", {k: round(float(v), 11) for k, v in corrected.items()})
        print("prime count and residual seconds", cost(8, width, cutoff))


if __name__ == "__main__":
    trees()
    roots()
    compare()
