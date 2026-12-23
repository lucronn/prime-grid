"""Select and transfer early rejection rules on consecutive fourth-power symbols."""

from collections import Counter
from dataclasses import dataclass
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
from math import comb, gcd, prod
from time import process_time

from flint import fmpz
import gmpy2 as g

from gfn_base_twists import predecessor
from structure import primes_through


STAGES = {4: 82, 2: 64}
SIGNS = ((1, 1), (1, -1), (-1, 1), (-1, -1))
PILOT = {5: "2203", 7: "3121", 11: "3023", 13: "2121", 17: "1132",
         19: "31xx", 23: "2321", 25: "2323", 29: "0223", 31: "3213"}


def quartic(value, m):
    """Exponent of i for (value / (1+i*m))_4 by Gaussian reciprocity, -1 for zero."""
    a, b = value, 0
    c, d = 1, m
    norm = 1+m*m
    phase = 0
    while norm > 1:
        # Divide in Z[i], rounding both coordinates of the quotient.
        u = (a*c+b*d+norm//2)//norm
        v = (b*c-a*d+norm//2)//norm
        a, b = a-u*c+v*d, b-u*d-v*c
        if not a and not b:
            return -1
        while (a-b) % 2 == 0:
            a, b = (a+b)//2, (b-a)//2
            phase += (c-1-d-d*d)//4
        while a % 2 == 0 or (a+b) % 4 != 1:
            a, b = -b, a
            phase -= norm//4
        new_norm = a*a+b*b
        if norm % 8 == new_norm % 8 == 5:
            phase += 2
        a, b, c, d = c, d, a, b
        norm = new_norm
    return phase % 4


def states(h, read, width, n):
    first = read-width+1
    exponent = (h << first) >> h.bit_length()
    x = int(g.powmod(3, exponent, n))
    values = [x]
    for width_read in range(first+1, read+1):
        bit = ((h << width_read) >> h.bit_length()) & 1
        x = x*x % n
        if bit:
            x = 3*x % n
        values.append(x)
    return values


def sums(window, column):
    i, code = divmod(column, 4)
    sigma, tau = SIGNS[code]
    return window[i]+sigma*window[i+1]+tau*window[i+2]


def pilot():
    for d, expected in PILOT.items():
        m = (16*d)**2
        n = m*m+1
        h = d**4//prod(int(r) for r, _ in fmpz(d).factor())
        window = states(h, 8, 3, n)
        codes = [quartic(sums(window, j), m) for j in range(4)]
        assert "".join("x" if c < 0 else str(c) for c in codes) == expected
    print("Local orientation pilot", 4*len(PILOT), "passed")


@dataclass(frozen=True)
class Rule:
    stage: int
    modulus: int
    pair: tuple
    reject: tuple

    def cells(self, row):
        a, b = (row[self.stage, i] for i in self.pair)
        if min(a, b) < 0:
            return None
        return self.modulus*(a % self.modulus)+(b % self.modulus)


def panel(length, first, quota, columns):
    start = process_time()
    small = [q for q in primes_through(65535) if q % (2*length) == 1]
    sieve = g.mpz(prod(small))
    digest = sha256()
    counts = Counter()
    data = []
    for d in range(first, first+100_000, 2):
        if d % 3 == 0 or g.is_power(d):
            continue
        base = 16*d
        m = base**(length//2)
        n = m*m+1
        screened = g.gcd(n, sieve) != 1
        if counts["eligible"] % 251 == 0:
            assert screened == any(pow(base, length, q) == q-1 for q in small)
        counts["eligible"] += 1
        if screened:
            continue
        prime = predecessor(n, base)
        if not prime and g.powmod(3, (n-1)//2, n) == n-1:
            assert not fmpz(n).is_prime()
            counts["extra composite checks"] += 1
        counts["primes"] += prime
        h = d**length//prod(int(r) for r, _ in fmpz(d).factor())
        row = {}
        for stage in STAGES:
            read = h.bit_length()//stage
            window = states(h, read, 6, n)
            if len(data) % 251 == 0:
                assert window == [pow(3, h >> (h.bit_length()-t), n)
                                  for t in range(read-5, read+1)]
            for column in columns[stage]:
                value = sums(window, column)
                code = quartic(value, m)
                if code < 0:
                    assert gcd(value, n) > 1
                    counts["nonunits"] += 1
                else:
                    assert g.jacobi(value, n) == (-1)**code
                if prime:
                    expected = (1, m, n-1, n-m, 0)[code]
                    assert g.powmod(value, (n-1)//4, n) == expected
                row[stage, column] = code
                counts["symbols"] += 1
        digest.update(d.to_bytes(8, "little")+bytes([prime])+bytes(c+1 for c in row.values()))
        data.append((d % 3, prime, row))
        if len(data) == quota:
            break
    assert len(data) == quota
    print("E, final d, rows, counts, CPU", length, d, len(data), dict(counts), round(process_time()-start, 3))
    print("SHA256", digest.hexdigest())
    return data


def select(data, stage, modulus):
    """Optimal rejection subset is a prefix by increasing cell prime rate."""
    primes = sum(label for _, label, _ in data)
    best_yield = Fraction(0)
    for pair in combinations(range(16), 2):
        query = Rule(stage, modulus, pair, ())
        total = Counter()
        positive = Counter()
        for _, label, row in data:
            cell = query.cells(row)
            if cell is not None:
                total[cell] += 1
                positive[cell] += label
        ordered = sorted(total, key=lambda c: (Fraction(positive[c], total[c]), c))
        rejected = lost = 0
        for k in range(len(ordered)+1):
            if k:
                cell = ordered[k-1]
                rejected += total[cell]
                lost += positive[cell]
            work = 100*len(data)-STAGES[stage]*rejected
            score = Fraction(100*len(data)*(primes-lost), primes*work)
            if score > best_yield:
                best_yield = score
                best = Rule(stage, modulus, pair, tuple(ordered[:k]))
    assert best_yield >= 1
    return best


def null_counts(groups):
    """Exact distribution of lost primes under permutations inside each d mod 3."""
    mass = Counter({0: 1})
    for n, p, rejected, _ in groups:
        joint = Counter()
        for k in range(max(0, p+rejected-n), min(p, rejected)+1):
            weight = comb(rejected, k)*comb(n-rejected, p-k)
            for j, old in mass.items():
                joint[j+k] += weight*old
        assert joint.total() == mass.total()*comb(n, p)
        mass = joint
    total = mass.total()
    observed = sum(group[3] for group in groups)
    tail = Fraction(sum(w for k, w in mass.items() if k <= observed), total)
    cumulative = 0
    interval = []
    for k in sorted(mass):
        cumulative += mass[k]
        while len(interval) < 2 and 40*cumulative >= (1, 39)[len(interval)]*total:
            interval.append(k)
    return interval, tail


def report(data, rule, confirm=False):
    groups = []
    for group in (1, 2):
        outcomes = [(label, rule.cells(row) in rule.reject) for k, label, row in data if k == group]
        groups.append((len(outcomes), sum(p for p, _ in outcomes), sum(r for _, r in outcomes),
                       sum(p and r for p, r in outcomes)))
    n, p, rejected, lost = map(sum, zip(*groups))
    recall = Fraction(p-lost, p)
    enrichment = recall*n/(n-rejected)
    saving = Fraction(STAGES[rule.stage], 100)
    score = recall/(1-saving*rejected/n)
    rare = recall/(1-saving*(rejected-lost)/(n-p))
    print(rule, "strata", groups, "recall, lift, charged, rare",
          *(round(float(v), 9) for v in (recall, enrichment, score, rare)))
    if confirm:
        interval, tail = null_counts(groups)
        print("95% null lost, lower tail", interval, float(tail))
        return min(score, rare) > 1 and tail <= Fraction(1, 80)
    return min(score, rare) > 1


def run():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    pilot()
    train = panel(8, 43_800_001, 3072, {stage: range(16) for stage in STAGES})
    rules = [select(train, stage, modulus) for stage in STAGES for modulus in (4, 2)]
    selected = [report(train, rule) for rule in rules]
    columns = {stage: sorted({i for rule in rules if rule.stage == stage for i in rule.pair})
               for stage in STAGES}
    print("Frozen transfer columns", columns)
    test = panel(16, 44_100_001, 4096, columns)
    confirmed = [report(test, rule, True) for rule in rules]
    print("Passed both samples", [r for r, a, b in zip(rules, selected, confirmed) if a and b])


if __name__ == "__main__":
    run()
