"""Fourth moment of deep supply on the fixed five-factor octet grid."""

from collections import Counter
from decimal import Decimal as D, ROUND_CEILING, localcontext
from fractions import Fraction
from itertools import combinations, product
from math import comb, prod

from flint import fmpz_mat

import gfn_aligned_octet_quota as grid


def incidence_types(size):
    """All labeled row configurations without singleton columns, up to relabeling fields."""
    masks = [x for x in range(1 << size) if x.bit_count() >= 2]

    def extend(columns, start, remaining):
        if not any(remaining):
            rows = tuple(tuple(x >> i & 1 for x in columns) for i in range(size))
            if len(set(rows)) == size:
                yield rows
            return
        for j in range(start, len(masks)):
            mask = masks[j]
            rest = tuple(n - (mask >> i & 1) for i, n in enumerate(remaining))
            if min(rest) >= 0:
                yield from extend(columns + (mask,), j, rest)

    yield from extend((), 0, (5,) * size)


def check_incidence():
    examples = {}
    for size in (3, 4):
        counts = Counter()
        for rows in incidence_types(size):
            smith = fmpz_mat([list(row) for row in rows]).snf()
            diagonal = tuple(int(smith[i, i]) for i in range(size))
            odd = any(sum(column) % 2 for column in zip(*rows, strict=True))
            assert diagonal[:-1] == (1,) * (size - 1)
            index = diagonal[-1]
            assert (index == 1) == odd
            if size == 3:
                assert index == 1
            else:
                examples[index] = rows
            counts[index] += 1
        print("Distinct rows, Smith last entries", size, sorted(counts.items()))
    assert set(examples) == {0, 1, 2}
    return examples


def check_translations(examples):
    """Convolve field images and test every translated target on representative groups."""
    tested = 0
    for index, rows in examples.items():
        for k in (3, 4):
            targets = list(product(range(k), repeat=4))
            counts = Counter({(0, 0, 0, 0): 1})
            for column in zip(*rows, strict=True):
                updated = Counter()
                for base, number in counts.items():
                    for x in range(k):
                        image = tuple((a + x * b) % k for a, b in zip(base, column, strict=True))
                        updated[image] += number
                counts = updated
            total = k ** len(rows[0])
            assert sum(counts.values()) == total
            for target in targets:
                value = counts[target]
                assert value * k**3 <= total
                if index == 1 or index == 2 and k == 3:
                    assert value * k**4 == total
                tested += 1
            if index == 0:
                assert counts[targets[0]] * k**3 == total and len(counts) == k**3
            if index == 2 and k == 4:
                assert len(counts) == k**4 // 2 and counts[targets[0]] * k**4 == 2 * total
    print("Translated targets", tested)


def energy_coefficient(t):
    return comb(2 * t, t) * comb(5, t)**2


def check_energy():
    sets = [sum(1 << i for i in row) for row in combinations(range(10), 5)]
    pairs = Counter(a ^ b for a in sets for b in sets)
    for t in range(6):
        energy = sum(n**2 for z, n in pairs.items() if z.bit_count() == 2 * t)
        assert 0 < energy <= energy_coefficient(t) * len(sets)**2
    print("Small family size, pairs, total energy", len(sets), sum(pairs.values()),
          sum(n**2 for n in pairs.values()))


def fourth_ceiling(live):
    energy = sum(energy_coefficient(t) for t in range(1, 6))
    assert energy == 4652
    diagonal = Fraction(live, 4) + Fraction(3 * live * (live - 1), 16)
    exceptional = Fraction(energy * live**2, 2 * 1023**2)
    total = diagonal + exceptional
    print("Fourth moment, exceptional part", total, exceptional, float(total))
    return total


def supply_score(jobs, probability, moment, *, mean=grid.MEAN):
    slack = Fraction(mean) - jobs
    assert slack > 0
    bound = 27 * moment / (256 * slack**3)
    missing = D(bound.numerator) / bound.denominator
    filled = 1 - missing / jobs
    gross = filled * (1 - (1 - probability)**jobs)
    starts = grid.RECOVERY.capacities(jobs, grid.RECOVERY.MASS)[0] + 5000
    delivered, _ = grid.RECOVERY.delivery(jobs, probability, filled, gross, grid.RECOVERY.MASS,
                                          (starts, starts), grid.INFLATION)
    return delivered - grid.DEBIT, starts, missing


def compare():
    moment = fourth_ceiling(grid.LIVE)
    windows = int((D(2)**(grid.DEPTH - 44)).to_integral_value(rounding=ROUND_CEILING))
    bits = 44 + D(windows).ln() / D(2).ln()
    first_k = windows * (1 << 22)
    assert first_k > 1 << 59
    dependence = D(1) / (2 * (first_k - 1)**2)
    print("First unscreened k lower bound and replacement error", first_k, dependence)
    late = (windows - (1 << 26)) * grid.FEE / grid.YEAR
    mixed, overhead, retry, fixed = grid.proof_cost(
        942856113619723935324372560386171812349739009,
        1136119556520794264209259743558914178603810817, D("18.919517"))
    for density, (target, _, _) in grid.TARGETS.items():
        old, old_starts = grid.quota(bits, density)
        probability = grid.PROBABILITY * density * bits
        lo, hi = old - 64, old
        assert supply_score(lo, probability, moment)[0] < target
        while hi - lo > 1:
            mid = (lo + hi) // 2
            if supply_score(mid, probability, moment)[0] < target:
                lo = mid
            else:
                hi = mid
        score, starts, missing = supply_score(hi, probability, moment)
        prior = supply_score(hi - 1, probability, moment)[0]
        full_prior = supply_score(hi - 1, probability, Fraction(0))[0]
        assert prior <= full_prior < target <= score - dependence and hi < old
        assert missing < (D(".011") if density == 1 else D(".082"))
        print("Density, jobs, starts, missing, adjacent scores", density, hi, starts,
              round(missing, 10), round(prior, 14), round(score, 14))
        print("One fewer even at full supply", round(full_prior, 14))
        for name, plain_count, mixed_count in (("unchanged", 720, 721), *grid.LAYOUTS):
            fm, fp = grid.rates(8_033_501_696, 0, plain_count, mixed_count)
            m, p = fm * grid.PRICES[0][1], fp * grid.PRICES[0][2]
            primary_cost = overhead + (mixed * m + grid.PLAIN * p) / 1000
            retry_cost = retry + D("1.05") * grid.carry.SPAN * max(m, p) / 1000
            saved = ((old - hi) * primary_cost + (old_starts - starts) * retry_cost) / grid.YEAR
            total = (hi * primary_cost + starts * retry_cost + fixed + 3 * 86400) / grid.YEAR
            total += grid.EARLY + D(".62") * late
            print(name, "old, new, saved, percent, speedup", *(round(v, 10) for v in
                  (total + saved, total, saved, 100 * saved / (total + saved), 1 + saved / total)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable the incidence and price checks")
    check_translations(check_incidence())
    check_energy()
    with localcontext() as context:
        context.prec = 60
        compare()
