"""Transfer of base-three parity rankings on disjoint trial-sieved GFN panels."""

from collections import Counter
from dataclasses import dataclass
from hashlib import sha256
from itertools import combinations
from math import gcd, prod
from random import Random
from time import process_time

import gmpy2 as g
from flint import fmpz

from gfn_cm_base_three import certified
from structure import primes_through


def prices():
    # List-trial bit lengths from gfn_cm_base_three.md, all rates in ms.
    m, p, r, a = 166514799, 333029400, 166514601, 166514800
    t = 4 << 22
    mixed, plain = 6.4009265, 6.1468673
    wide, product, export = 6.885231, 11.020750, 7.853344
    baseline = (p-2*t)*mixed+(2*t-1)*plain
    start = (m-1-t)*mixed+t*plain+export
    terms = (r-(t-1)+6)//7+63
    side = ((a+6)//7)*(product+export)+129*product+65*wide
    prefix = (a-1)*mixed
    return {
        "split": (start/baseline, (r*wide+terms*product)/baseline),
        "stress": (start/baseline, 1.10*(r*wide+terms*12.741798)/baseline),
        "prefix": ((prefix+side)/baseline, 1-prefix/baseline),
        "ideal": (.5, .5),
    }


def factors(b):
    return [int(q) for q, _ in fmpz(b).factor()]


def sign_bits(z, m, n):
    modulus = fmpz(int(n))
    result = 0
    for j in range(24):
        coefficient = 3**((j//2) % 6)
        if j >= 12:
            coefficient *= int(m)
        value = int(z)+(coefficient if j % 2 else -coefficient)
        sign = fmpz(value).jacobi(modulus)
        if not sign:
            return None
        result |= int(sign < 0) << j
    return result


def check_prime_rows():
    # Rebuild the earlier digest using Euler powers for the signs.
    digest = sha256()
    total = 0
    for low, high, levels in ((5, 1200, (4, 8, 16)), (1201, 3600, (32, 64))):
        for s in (1, 4):
            for e in levels:
                for d in range(low, high, 2):
                    if not d % 3:
                        continue
                    b = d << s
                    m = g.mpz(b)**(e//2)
                    n = m*m+1
                    if not fmpz(int(n)).is_probable_prime():
                        continue
                    z = g.powmod(3, m, n)
                    row = sign_bits(z, m, n)
                    values = [z+u*3**j*sign for u in (1, m) for j in range(6) for sign in (-1, 1)]
                    euler = [g.powmod(value, (n-1)//2, n) for value in values]
                    assert all(x in (1, n-1) for x in euler)
                    assert row == sum(int(x == n-1) << j for j, x in enumerate(euler))
                    row |= 1 << 24 | int(b % 3 == 1) << 25
                    digest.update(f"{s} {e} {d} {row}\n".encode("ascii"))
                    total += 1
    assert total == 293
    assert digest.hexdigest() == "2c8f1491718bea8584a47c9dc4995067dc4228180b5bf405ad9b8e350e2218b9"
    print("Confirmed sign rows", total)


@dataclass
class Panel:
    size: int
    labels: int
    zero: int
    columns: list[int]
    strata: list[list[int]]


def panel(low, high, e):
    primes = [q for q in primes_through(65535) if q % (2*e) == 1]
    divisor = prod(primes)
    counts = Counter()
    records = []
    strata = [[], []]
    labels = zeros = 0
    digest = sha256()
    start = process_time()
    for d in range(low, high, 2):
        if d % 3 == 0 or g.is_power(d):
            continue
        b = 16*d
        m = g.mpz(b)**(e//2)
        n = m*m+1
        counts["raw"] += 1
        small = any(pow(b, e, q) == q-1 for q in primes)
        assert small == (gcd(int(n), divisor) != 1)
        if small:
            continue
        index = len(records)
        group = int(b % 3 == 1)
        strata[group].append(index)
        z = g.powmod(3, m, n)
        row = sign_bits(z, m, n)
        if row is None:
            zeros |= 1 << index
            row = 0
        records.append(row | group << 24)
        if g.powmod(z, m//2, n) != n-1:
            counts["Euler_composite"] += 1
        elif certified(n, factors(b)):
            labels |= 1 << index
            counts["prime"] += 1
        else:
            assert not fmpz(int(n)).is_prime()
            counts["other_composite"] += 1
        digest.update(f"{d} {(labels >> index) & 1}\n".encode("ascii"))
    columns = [sum(((row >> bit) & 1) << j for j, row in enumerate(records)) for bit in range(25)]
    print("Panel", e, len(primes), dict(counts), "survivors", len(records), "zero", zeros.bit_count(),
          "CPU", round(process_time()-start, 4))
    assert 0 < labels.bit_count() < len(records)
    expected = {
        16: "bba79708ec8ce539038b67eeed4f6308029521cd51b6d3fd61d13d662f565164",
        32: "74776a3cbb1b009f313022fd50b23c5409c55fccac8b28813d9f45f8d1fbe2f1",
    }
    assert digest.hexdigest() == expected[e]
    return Panel(len(records), labels, zeros, columns, strata)


def rules(data):
    full = (1 << data.size)-1
    for degree in (1, 2, 3):
        for bits in combinations(range(24), degree):
            mask = 0
            for j in bits:
                mask ^= data.columns[j]
            for reverse in (False, True):
                negative = mask ^ (data.columns[24] if reverse else 0)
                yield (bits, reverse, 1), (full ^ negative) | data.zero
                yield (bits, reverse, -1), negative | data.zero


def scores(data, mask, prices):
    n, p = data.size, data.labels.bit_count()
    accepted = mask.bit_count()
    retained = (mask & data.labels).bit_count()
    u, recall = accepted/n, retained/p
    composite = (accepted-retained)/(n-p)
    metrics = {}
    for name, (fixed, extra) in prices.items():
        metrics[name] = (recall/(fixed+extra*u), recall/(fixed+extra*composite))
    return metrics


def report(data, best, costs):
    mask = best[1]
    total, retained = mask.bit_count(), (mask & data.labels).bit_count()
    recall = retained/data.labels.bit_count()
    fraction = total/data.size
    print("Rule", best[0], "continued, retained", total, retained, "recall, u, lift",
          round(recall, 6), round(fraction, 6), round(recall/fraction, 6))
    for name, pair in scores(data, mask, costs).items():
        print(name, "speed, rare speed", *(round(x, 6) for x in pair))


def shuffled(data, candidates, chosen, costs):
    rng = Random(20261221515)
    p = data.labels.bit_count()
    sizes = [sum((data.labels >> j) & 1 for j in indices) for indices in data.strata]
    fixed, extra = costs["split"]
    masks = []
    for i in range(0, len(candidates), 2):
        pos, neg = candidates[i][1], candidates[i+1][1]
        assert (pos & neg) == data.zero and (pos | neg).bit_count() == data.size
        masks.append((pos, 1/(p*(fixed+extra*pos.bit_count()/data.size)),
                      1/(p*(fixed+extra*neg.bit_count()/data.size))))
    target = candidates[chosen][1]
    scale = 1/(p*(fixed+extra*target.bit_count()/data.size))

    def replay(labels):
        best = 0
        both = (data.zero & labels).bit_count()
        for pos, pscale, nscale in masks:
            count = (pos & labels).bit_count()
            best = max(best, count*pscale, (p+both-count)*nscale)
        return (labels & target).bit_count()*scale, best

    actual = replay(data.labels)
    null = []
    for _ in range(999):
        labels = sum(1 << j for group, size in zip(data.strata, sizes, strict=True)
                     for j in rng.sample(group, size))
        null.append(replay(labels))
    print("Null stratum sizes, positives", list(map(len, data.strata)), sizes)
    for j, name in enumerate(("chosen", "maximum")):
        values = sorted(pair[j] for pair in null)
        probability = (1+sum(value >= actual[j] for value in values))/1000
        print(name, "observed, null 2.5/50/97.5/99, upper p", round(actual[j], 6),
              [round(values[i], 6) for i in (24, 499, 974, 989)], probability)


def run():
    costs = prices()
    print("Fixed and continuation", costs)
    check_prime_rows()
    train = panel(5, 3600, 16)
    training = list(rules(train))
    assert len(training) == 9296
    chosen = max(range(len(training)), key=lambda i: scores(train, training[i][1], costs)["split"][0])
    report(train, training[chosen], costs)
    holdout = panel(3601, 18000, 32)
    candidates = list(rules(holdout))
    assert candidates[chosen][0] == training[chosen][0]
    report(holdout, candidates[chosen], costs)
    outcomes = [scores(holdout, mask, costs) for _, mask in candidates]
    best_after = max(range(len(candidates)), key=lambda i: outcomes[i]["split"][0])
    print("Best after seeing labels")
    report(holdout, candidates[best_after], costs)
    for model in costs:
        print("Hindsight", model, "finite and rare",
              [round(max(x[model][j] for x in outcomes), 6) for j in (0, 1)])
    shuffled(holdout, candidates, chosen, costs)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable proof and panel checks")
    run()
