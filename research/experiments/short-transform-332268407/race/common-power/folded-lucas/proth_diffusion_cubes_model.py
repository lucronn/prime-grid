"""Independent hidden multipliers per trial prime. This is a model of factor records."""
from collections import Counter, defaultdict
from itertools import product
from math import prod

from flint import arb, ctx, fmpz


def limits():
    # Use exact integer upper rounding for the contributions of the first primes.
    step = 6*3**13
    roots = step//3
    low = 2**34
    end = 2**43
    population = 9_703_634
    scale = 2**64
    nlow = nend = each = 0
    for k in range(1, (end-1)//step+1):
        q = step*k+1
        if not fmpz(q).is_prime():
            continue
        nend += 1
        if q <= low:
            nlow += 1
        else:
            each += (scale+3*k-2)//(3*k-1)
    assert (nlow, nend) == (237, 95_718)
    early = arb(each)/scale
    print("primes", nlow, nend, "early log bound", early)
    for previous, bits, cap in [(12, 51, "2.944"), (8_271_900, 71, "7.87")]:
        cutoff = 2**bits
        count = (cutoff-1)//step
        log_lo = (arb(end)/step).log()
        log_hi = (arb(cutoff)/step).log()
        mid = (2/log_hi + 2*(log_hi/log_lo).log() - arb(roots)*nend/end)
        mid *= arb(end)/(end-1-roots)
        overlap = arb(previous*30*step)/(bits*(3*count+2))
        hit = arb(population)/(6*count)
        bound = (early+mid+overlap+hit).exp()
        print("differences", previous, "middle", mid, "overlap", overlap,
              "hit", hit, "lift", bound)
        assert bound < arb(cap)


def toy_check():
    # Enumerate all shift vectors, with equal weight per vector. Keep full
    # factor answers on prior picks and choose exactly optimal one-step odds.
    qs = (19, 37, 73)
    labels = list(product((5, 7, 11), (-1, 1)))

    def observations(q):
        for shift in range(1, q):
            hits = 0
            for i, (x, sign) in enumerate(labels):
                a = 3*pow(shift*x, 3, q) % q
                if (3*a*(a+sign)+1) % q == 0:
                    hits |= 1 << i
            yield hits

    tables = [list(observations(q)) for q in qs]
    worlds = Counter(product(*tables))
    histories = [(0, worlds)]
    for depth in range(len(labels)):
        total = 0
        following = []
        for tried, counts in histories:
            # Projection of the exact posterior onto each independent q.
            representative = next(iter(counts))
            allowed = [[w for w in values if w & tried == old & tried]
                       for old, values in zip(representative, tables)]
            assert prod(map(len, allowed)) == sum(counts.values())
            choices = [1 << i for i in range(len(labels)) if not tried & (1 << i)]
            scores = {bit: prod(sum(not w & bit for w in column) for column in allowed)
                      for bit in choices}
            pick = max(choices, key=scores.get)
            split = defaultdict(dict)
            for world, weight in counts.items():
                answer = tuple(bool(w & pick) for w in world)
                split[answer][world] = weight
            actual = sum(split.get((False,)*len(qs), {}).values())
            assert scores[pick] == actual
            total += actual
            following.extend((tried | pick, group) for group in split.values())
        print("toy step", depth+1, "histories", len(histories), "survived", total,
              "of", sum(worlds.values()))
        histories = following


if __name__ == "__main__":
    ctx.prec = 128
    limits()
    toy_check()
