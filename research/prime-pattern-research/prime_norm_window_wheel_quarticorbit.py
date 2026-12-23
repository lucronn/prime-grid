"""Exposure decompositions over disjoint quartic trial-prime bands."""

from collections import Counter, defaultdict
from decimal import Decimal as D, localcontext
from math import exp, gcd, isqrt, lcm, log, log1p, prod
from pathlib import Path
from subprocess import run

from flint import nmod_poly

import prime_norm_window_wheel_quarticbatch as band
from prime_norm_window_wheel_quarticbatch import fifo, q


CEILING = isqrt(isqrt(2**73))
PRIMES = [p for p in q.primes_to(CEILING) if p > band.BASE]
LOW = (5, 7, 11, 13, 17, 19)
ROWS = [(v, b) for v in q.VS for b in (0, 1)]
PERIOD = 360


def census(primes=PRIMES):
    fields = q.split_catalog(102)
    rows = []
    for v in q.VS:
        capacity = prod(record[0] for record in fields[v])
        length = q.stop(102, q.optimize(v)[0][1], capacity)-q.START
        rows.append(f"{v} {length}")
    rows.append(" ".join(map(str, band.ENDS)))
    rows += list(map(str, primes))
    result = run([str(Path("/tmp") / Path(__file__).stem)], input="\n".join(rows)+"\n",
                 capture_output=True, text=True, timeout=20, check=True)
    return result.stdout


def wheel():
    assert all(pow(-2, PERIOD, p) == 1 for p in LOW)
    modulus = prod(LOW)
    classes = {}
    for v, b in ROWS:
        sign = q.high_sign(v, 0)
        live = []
        for j in range(b, PERIOD, 2):
            y = pow(-2, q.START+j, modulus)
            if gcd(y**4+sign*y**3+v*y*y+1, modulus) == 1:
                live.append(j)
        assert live
        for g in range(2, PERIOD+1, 2):
            if PERIOD%g == 0:
                count = Counter(j%g for j in live)
                classes[v, b, g] = [g*count[i]/len(live) for i in range(g)]
    return classes


def roots(p, step, v, counts):
    # Check both orbit cosets against an independent polynomial calculation.
    r = step//2
    x = nmod_poly([0, 1], p)
    f = nmod_poly([1, 0, v%p, q.high_sign(v, 0)%p, 1], p)
    all_roots = f.gcd(pow(x, p-1, f)-1).degree()
    z = pow(x, r, f)
    offset = pow(-2, r, p)
    a = f.gcd(z-1).degree()
    b = f.gcd(z-offset).degree()
    assert (a, b) == (counts[v, 0], counts[v, 1])
    assert (a == b if offset == 1 else a+b <= all_roots)
    if p%8 != 1:
        assert (p%8 == 3) == (offset == 1)
    return all_roots, offset == 1


def exposures(output):
    classes = wheel()
    effects = defaultdict(float)
    cells, bins, seen = {}, [], []
    stats = Counter()
    ordinary = [0., 0.]
    for line in output.splitlines():
        key, *values = line.split()
        data = list(map(int, values))
        if key == "cell":
            v, j, parity, *row = data
            cells[j, v, parity] = row
        elif key == "bins":
            bins = data
        elif key == "orbit":
            p, step, *hits = data
            seen.append(p)
            arm = int(p > band.FINISH)
            g = gcd(step, PERIOD)
            ordinary[arm] += log1p(-1/p)
            observed, masses = Counter(), Counter()
            for hit in hits:
                j, code = divmod(hit, 128)
                v, b = code-63, j%2
                assert j < step and (v, b) in ROWS
                observed[v, b] += 1
                masses[v, b] += classes[v, b, g][j%g]
            for (v, b), count in observed.items():
                assert count <= 4
                effects[arm, v, b, "orbit"] += log1p(-2*count/step)
                effects[arm, v, b, "wheel"] += log1p(-masses[v, b]/step)
            subset = q.VS if (len(seen)-1)%257 == 0 else ([-47] if arm else [])
            for v in subset:
                count, same = roots(p, step, v, observed)
                stats["coincident" if same else "disjoint"] += 1
                if v == -47 and arm:
                    effects[arm, v, 0, "all"] += log1p(-count/(p-1))
                    stats["all roots"] += count
                    stats["accessible"] += observed[v, 0]+observed[v, 1]
                for hit in hits:
                    if (hit&127)-63 == v:
                        j = hit >> 7
                        z = pow(-2, q.START+j, p)
                        assert (z**4+q.high_sign(v, 0)*z**3+v*z*z+1)%p == 0
                        stats["direct"] += 1
        else:
            assert key in ("stats", "cost")
            print(key, data)
    assert seen == PRIMES and len(cells) == 21*len(ROWS)
    print("band end and prime counts", CEILING, sum(p <= band.FINISH for p in seen),
          sum(p > band.FINISH for p in seen), dict(stats))
    print("ordinary products", *(exp(x) for x in ordinary))
    print("minus 47 B ordinary roots, even orbit/wheel and odd orbit/wheel",
          exp(effects[1, -47, 0, "all"]),
          *(exp(effects[1, -47, b, model]) for b in range(2) for model in ("orbit", "wheel")))
    return cells, bins, effects, ordinary


def summary(cells, bins):
    by_batch = [band.combine(cells[j, v, b] for v, b in ROWS) for j in range(21)]
    total = band.combine(by_batch)
    assert total[:2] == (10909730, 10310865)
    print("total TF17, A, B, both", total, "new unique B", total[1]-total[3])
    prefixes = [band.combine(by_batch[:j+1]) for j in range(20)]
    assert [row[0] for row in prefixes] == band.EXPECTED
    assert [row[1] for row in prefixes] == [
        96550, 193250, 289545, 386007, 506566, 651118, 844523, 1134258, 1592369, 2364849,
        3136047, 3907955, 4679308, 5451105, 6222925, 6960781, 7638425, 8251224, 8783698, 9248679]
    print("used counts", prefixes[-1])
    _, _, _, batches = fifo.best_plan(bins, 56, .8, 24)
    assert [end for end, _, _ in batches] == band.ENDS and batches[-1][1] == 2351260
    new_prefix = [0]*512
    for end, row in zip(band.ENDS, prefixes):
        new_prefix[end-1] = row[3]
    depth = D(CEILING).ln()/D(2).ln()
    score = fifo.probability(new_prefix, batches, 56, D(".9")*depth/17)[0]
    print("new prefix mean normalized min, updated score",
          min(depth*row[3]/(17*row[0]) for row in prefixes), score)


def compare(cells, effects, ordinary):
    scale = ordinary[1]/ordinary[0]
    for start in (0, 10):
        group = {(v, b): band.combine(cells[j, v, b] for j in range(start, start+10))
                 for v, b in ROWS}
        focus = band.combine(group[-47, b] for b in (0, 1))
        print("first release, -47 counts and aggregate excess", start+1, focus,
              *(log(focus[i+1]/focus[0])-ordinary[i] for i in range(2)))
        for model in ("ordinary", "orbit", "wheel"):
            raw = local = transferred = 0.
            for (v, b), (n, a, new, _) in group.items():
                assert n and a and new
                log_a, log_b = (ordinary if model == "ordinary" else
                                [effects[i, v, b, model] for i in range(2)])
                observed = log(new/n)
                forecast = log_b+scale*(log(a/n)-log_a)
                raw += n*(observed-ordinary[1])**2
                local += n*(observed-log_b)**2
                transferred += n*(observed-forecast)**2
            print(model, "raw, local, fitted from A, gain local vs raw, added transfer gain",
                  *(round(x, 7) for x in (raw, local, transferred, raw-local, local-transferred)))


def orbit_index(p):
    d = p-1
    for factor in fifo.strip.m.factors(p-1):
        if d%factor == 0 and pow(-2, d//factor, p) == 1:
            d //= factor
    return (p-1)//d


def tail_rates(outside, truncation, classes):
    totals = [0., 0.]
    for p, index in outside:
        roots = {v: [int(x) for x, _ in nmod_poly([1, 0, v%p, q.high_sign(v, 0)%p, 1], p).roots()]
                 for v in q.VS}
        for k, divisor in enumerate((index, gcd(index, truncation))):
            s = gcd(p-1, PERIOD*divisor)
            power = (p-1)//s
            unit = pow(-2, power, p)
            # Each projected value represents one coset of the (360*divisor)-th powers.
            target = pow(unit, q.START, p)
            lookup = defaultdict(list)
            for j in range(PERIOD):
                lookup[target].append(j)
                target = target*unit%p
            assert target == pow(unit, q.START, p)
            mass = 0.
            for v, values in roots.items():
                for value in values:
                    for j in lookup[pow(value, power, p)]:
                        mass += classes[v, j%2, PERIOD][j]/PERIOD
            totals[k] += s*mass/((p-1)*len(ROWS))
    return totals


def index_checks():
    truncation = lcm(*range(1, 17))
    classes = wheel()
    stats = Counter()
    for p in (23, 29, 41, 43, 73, 89, 97, 127, 131):
        index = orbit_index(p)
        d = (p-1)//index
        step = lcm(2, d)
        g = gcd(PERIOD, step)
        length = lcm(PERIOD, step)
        subgroup_index = gcd(p-1, PERIOD*index)
        assert subgroup_index == index*gcd(PERIOD, d)
        for v, parity in ROWS:
            sign = q.high_sign(v, 0)
            def value(y):
                return y**4+sign*y**3+v*y*y+1

            allowed = [j for j in range(parity, PERIOD, 2)
                       if all(value(pow(-2, q.START+j, prime))%prime for prime in LOW)]
            residues = [j for j in range(parity, step, 2)
                        if value(pow(-2, q.START+j, p))%p == 0]
            weights = classes[v, parity, g]
            predicted = sum(weights[j%g] for j in residues)/step
            wrong = sum(weights[(j+2)%g] for j in residues)/step
            live = len(allowed)*length//PERIOD
            exact = sum(value(pow(-2, q.START+j, p))%p == 0
                        for i in allowed for j in range(i, length, PERIOD))
            assert abs(predicted*live-exact) < 1e-8
            roots = [y for y in range(1, p) if value(y)%p == 0]
            count = sum(subgroup_index for i in allowed for root in roots
                        if pow(root*pow(-2, -q.START-i, p), (p-1)//subgroup_index, p) == 1)
            assert count*live == exact*(p-1)*len(allowed)
            stats["checks"] += 1
            stats["zero"] += exact == 0
            stats["rotation fails"] += abs(wrong*live-exact) > 1e-8
    print("wheel checks", dict(stats))
    assert stats["zero"] and stats["rotation fails"]
    for name, primes in (("A", [p for p in PRIMES if p <= band.FINISH]),
                         ("B", [p for p in PRIMES if p > band.FINISH])):
        outside = [(p, i) for p in primes if truncation%(i := orbit_index(p))]
        mass = sum(1/p for p, _ in outside)/sum(1/p for p in primes)
        print("unresolved index, primes, total, reciprocal fraction, max index",
              name, len(outside), len(primes), mass, max(i for _, i in outside))
        print("tail strike sums, ordinary, actual, truncated", sum(1/p for p, _ in outside),
              *tail_rates(outside, truncation, classes))


def replay(output):
    cells, bins, effects, ordinary = exposures(output)
    summary(cells, bins)
    compare(cells, effects, ordinary)


if __name__ == "__main__":
    with localcontext() as ctx:
        ctx.prec = 44
        index_checks()
        replay(census())

