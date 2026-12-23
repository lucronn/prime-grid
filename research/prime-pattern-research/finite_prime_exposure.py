"""Condition a selector on one positive row, with sparse and unrestricted observations."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from math import comb, factorial, gcd, prod

from flint import arb, ctx, fmpz

from finite_prime_probe import frequency, leaf, policy, quartet_counts


K = 234858361249 << 22
ROWS = comb(115, 5)
JOBS = 4_301_440
CAP = 2_000_000


def anchored(fields):
    """Fix the first row, then assign columns internal and external to it."""
    totals = Counter()
    for common, a, b in product(range(6), repeat=3):
        c = 5-common-a-b
        if c < 0 or 5-common > fields-5:
            continue
        parts = (a, b, c)
        nonempty = sum(t > 0 for t in parts)
        if nonempty < 2:
            continue
        internal = factorial(5)//(factorial(common)*prod(factorial(t) for t in parts))
        external = comb(fields-5, 5-common)*factorial(5-common)//prod(factorial(t) for t in parts)
        totals[nonempty] += internal*external
    for key in totals:
        assert totals[key] % 6 == 0
    result = totals[2]//6, totals[3]//6
    for count, all_rows in zip(result, quartet_counts(fields), strict=True):
        assert count*comb(fields, 5) == 4*all_rows
    return result


def sparse(h):
    """Exact single-row TV bound over every integer position, using ordinal counts."""
    r, t = anchored(115)
    power = K-1
    target = sum(Fraction(2**(j-1)*comb(ROWS-1, j-1)*h**j, j*power**j)
                 for j in (1, 2, 3))
    rectangle = Fraction(12*h*h*r, 2*power**2)
    triples = Fraction(4*h**3*(2*comb(ROWS-1, 3)+t), 3*power**3)
    return target+rectangle+triples


def pre_factor(h, jobs=15):
    return (jobs+JOBS*sparse(h))/CAP


def log_price(bits, use_signs):
    """Log upper bound on the maximal reciprocal weight for T=2**bits reveals."""
    endpoint = 1 << (bits+10)
    assert endpoint > 1 << 302
    scale = arb(K+1)/(K-1)
    if use_signs:
        before = 4*(302*arb(2).log()/arb(K).log()).log()
        after = 2*(arb(bits+10-151)/151).log()
    else:
        before = 4*((bits+10)*arb(2).log()/arb(K).log()).log()
        after = 0
    return scale*(before+after)+arb(1 << bits)/(endpoint-1)


def gross(bits, use_signs, h, jobs=15):
    p = pre_factor(h, jobs)
    return log_price(bits, use_signs).exp()*p.numerator/p.denominator


def physical():
    for fields in range(5, 17):
        anchored(fields)
    print("Anchored counts", anchored(115))
    for h in (1, 1024, 1 << 20, 1 << 30):
        print("H, TV, gross", h, float(sparse(h)), float(pre_factor(h)))
    assert pre_factor(1 << 30) < Fraction(5, 1000)
    for signs in (False, True):
        lo, hi = 303, 2048
        h = 1 << 20
        while hi-lo > 1:
            mid = (lo+hi)//2
            if gross(mid, signs, h) < arb(".5"):
                lo = mid
            else:
                hi = mid
        assert gross(lo, signs, h) < arb(".5") < gross(hi, signs, h)
        print("Signs, last exponent, adjacent gross", signs, lo,
              *(gross(b, signs, h).str(18) for b in (lo, hi)))
        value = gross(1600, signs, h)
        charge = log_price(1600, signs)
        print("1600 log, multiplier, gross", charge.str(18), charge.exp().str(18), value.str(18))
        if signs:
            assert value < arb(".456720")
    # An 80-bit budget stays below the split. Use the unsigned integral.
    upper = 4*arb(K+1)/(K-1)*(90*arb(2).log()/arb(K).log()).log()
    upper += arb(1 << 80)/((1 << 90)-1)
    p = pre_factor(1 << 20)
    print("80-bit budget, multiplier and gross", upper.exp().str(18),
          (upper.exp()*p.numerator/p.denominator).str(18))


def decision_checks():
    """Expand a leaf event until the target row or a third other row is constrained."""
    checks = forced = 0
    rectangle = [{a, b, 4, 5, 6} for a in (0, 1) for b in (2, 3)]
    torsion = [{i for i, edge in enumerate(combinations(range(4), 2)) if j in edge} | {6, 7}
               for j in range(4)]
    for rows in (rectangle, torsion, rectangle+[{0, 1, 4, 5, 6}]):
        for k, h in ((3, 1), (3, 2), (4, 2), (5, 2)):
            space = frequency(rows, k)
            target = [x for x in space if x[0] == 0]
            assert len(space) == k*len(target)
            for seed in (1, 2, 5):
                def remap(node):
                    if isinstance(node, int):
                        return node
                    i, y, miss, hit = node
                    # At each target node, choose a value different from its strike.
                    if i == 0:
                        y = (y-seed) % k
                        assert 1 <= y <= h < k
                    return i, y, remap(miss), remap(hit)

                tree = remap(policy(len(rows), k, h, seed))
                p = Counter(leaf(tree, x) for x in space)
                q = Counter(leaf(tree, x) for x in target)
                winners = {j for j in q if k*q[j] > p[j]}
                delta = sum(k*q[j]-p[j] for j in winners)
                terms = Counter()
                low = Counter()

                def expand(node, fixed, chosen, sign):
                    if isinstance(node, int):
                        low[chosen] += sign*(node in winners)
                        return
                    i, y, miss, hit = node
                    if i in fixed:
                        expand(hit if fixed[i] == y else miss, fixed, chosen, sign)
                        return
                    expand(miss, fixed, chosen, sign)
                    extended = chosen+((i, y),)
                    if i == 0 or len(extended) == 3:
                        terms[extended] += 1
                    else:
                        expand(hit, {**fixed, i: y}, extended, sign)
                        expand(miss, {**fixed, i: None}, extended, -sign)

                expand(tree, {}, (), 1)
                assert all(len(term) <= 2 and all(i != 0 for i, _ in term) for term in low)
                groups = Counter()
                compatible = 0
                error = 0
                for term, count in terms.items():
                    group = frozenset(i for i, _ in term)
                    groups[group] += count
                    mass = [x for x in space if all(x[i] == y for i, y in term)]
                    strike = sum(x[0] == 0 for x in mass)
                    assert len(mass)*k**len(term) == len(space)
                    if 0 in group:
                        assert term[-1][0] == 0 and strike == 0
                    elif group == {1, 2, 3} and rows != torsion:
                        compatible += count*int(strike > 0)
                        assert strike in (0, len(mass))
                    error += count*(len(mass)+k*strike)

                for group, count in groups.items():
                    assert count <= 2**(len(group)-1)*h**len(group)
                assert compatible <= 12*h*h
                forced += compatible
                assert delta <= error
                checks += 1
    assert forced > 0
    print("Conditional adaptive trees, forced terms", checks, forced)


def selective_checks():
    """One dense choice after seeing two sparse answers, including a shared rectangle."""
    total = changed = 0
    for k in (3, 4, 5):
        # Coordinates in order target, neighbor, neighbor, opposite corner.
        space = [(a, b, c, (b+c-a) % k) for a, b, c in product(range(k), repeat=3)]
        width = len(space)
        for mask in range(16):
            for observed in (0, 3):
                records = Counter()
                error = Counter()
                for x, y in product(space, repeat=2):
                    choices = (x, y)
                    path = int(x[observed] == 1)+2*int(y[3] == 1)
                    reveal = (mask >> path) & 1
                    # A genuine inquiry on the paid row occurs only after the reveal.
                    selected = (choices[reveal][0] != 0 and choices[reveal][1] <= 1)
                    if selected:
                        live = 1
                        records[0] += 1
                        for step, row in enumerate(choices):
                            if step != reveal:
                                error[step] += live*(k*int(row[0] == 0)-1)
                            factor = k-1 if step == reveal else k
                            live *= factor*int(row[0] != 0)
                            records[step+1] += live
                # The sparse branch is bounded by its exact absolute change.
                for step in range(2):
                    difference = records[step+1]-(k-1)*records[step]
                    assert difference <= abs(error[step])
                assert records[2] <= width**2*(k-1)**2
                changed += 0 < mask < 15 and records[1] != (k-1)*records[0]
                total += 1
    assert changed
    print("Two-position policies, adaptive with nonzero change", total, changed)


def signs():
    checks = 0
    for d in (8, 16, 32):
        for s in (3, 5*7, 3*5*7, 5*7*11*13*17):
            valid = 0
            for k in range(2*s):
                q = d*k+1
                if gcd(q, s) != 1:
                    continue
                matches = fmpz(q).jacobi(s) == (-1)**k
                valid += matches
                assert fmpz(512*s).jacobi(q) == fmpz(q).jacobi(s)
                checks += 1
            assert valid == int(fmpz(s).euler_phi())
    print("CRT unit checks", checks)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all checks")
    with ctx.workprec(192):
        physical()
    decision_checks()
    selective_checks()
    signs()
