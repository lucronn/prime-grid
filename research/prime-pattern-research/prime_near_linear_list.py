"""Fixed parity batches on the wrapped near-square population."""

from collections import Counter
from decimal import Decimal as D
from fractions import Fraction as F
from functools import reduce
from itertools import combinations, combinations_with_replacement
from math import ceil, comb, exp
from operator import xor

from flint import fmpz_mod_poly_ctx
from prime_near_parity_budget import ANNUAL, CAP, DENSITY, RISK, SURVIVAL, proof_time, seconds
from theta_decode import Field


def tiny_decoder(columns, width, guesses, denominator, totals):
    """Exact optimal list per transcript at p = 1/denominator."""
    n = len(columns)
    m = min(n, guesses)
    choices = [sum(1 << i for i in group) for group in combinations(range(n), m)]
    states = [[] for _ in range(1 << width)]
    for mask in range(1 << n):
        t = reduce(xor, (v for i, v in enumerate(columns) if mask >> i & 1), 0)
        states[t].append((mask, (denominator-1)**(n-mask.bit_count())))
    counts = Counter(columns)
    shortened = max(counts.values()) <= guesses
    successes = 0
    assigned = Counter()
    triples = 0
    deficiency = 0
    for t, panel in enumerate(states):
        mass, choice = max((sum(w for mask, w in panel if mask & guess), guess)
                           for guess in choices)
        successes += mass
        for i, v in enumerate(columns):
            other = t ^ v
            multiple = sum(w for mask, w in panel if mask >> i & 1 and mask.bit_count() >= 2)
            unit = multiple*denominator*(denominator-1)
            if unit > denominator**n:
                totals["missing multiplicity"] += 1
            if not shortened:
                if unit > guesses*denominator**n:
                    totals["missing shortening"] += 1
                continue
            assert unit <= guesses*denominator**n
            totals["multiple inequalities"] += 1
            if choice >> i & 1:
                matches = sum(c*counts[u ^ other] for u, c in counts.items())
                deficiency += guesses*n-matches
        if not shortened:
            continue
        for mask, _ in panel:
            hit = mask & choice
            if hit and mask.bit_count() == 2 and t not in counts:
                i = (hit & -hit).bit_length()-1
                assigned[t ^ columns[i]] += 1
            if hit and mask.bit_count() == 3:
                triples += 1
    if shortened:
        pairs = sum(assigned.values())
        assert pairs <= n*n//2
        assert deficiency*(n*n-pairs) >= n*pairs**2
        assert 2*triples+deficiency <= (1 << width)*guesses**2*n
        totals["joint inequalities"] += 1
    return F(successes, denominator**n)


def exhaustive():
    totals = Counter()
    for width in (1, 2):
        for m in (1, 2, 3):
            for denominator in (10, 3):
                best = {}
                for n in range(1, 7):
                    for columns in combinations_with_replacement(range(1 << width), n):
                        counts = Counter(columns)
                        fixed = tuple(v for v, count in counts.items() for _ in range(min(count, m)))
                        value = tiny_decoder(columns, width, m, denominator, totals)
                        best[columns] = value
                        assert value <= best[fixed]
                        totals["panels"] += 1
                        totals["strict"] += value < best[fixed]
                        p = 1/denominator
                        assert value <= (exp(-1)+(1 << width)*m*m*p*p)/(1-p)
    assert totals["missing shortening"] and totals["missing multiplicity"]
    assert .8 > (exp(-1)+4*.2**2)/.8
    print("enumerated", dict(totals))


def envelope():
    p = DENSITY*(1+D("1e-12"))/(D("2.995")/48-D("3e-18"))
    s = p/(1-p)
    basic = (D(-1).exp()+2**34*100*p*p)/(1-p)
    assert basic < D(".482")
    a = D(".227871")
    assert 2**35*100*s*s < a and s < D(".000000257525")
    lo, hi = D(".69"), D("1.5")
    assert 1-(-lo).exp() < D(".499")
    b = (-hi/(1+s)).exp()
    assert hi*b+a*(1-b)/hi < D(".453")
    assert lo**2*(1-(lo/(lo+2)).sqrt()) > a
    x = 2*a.sqrt()
    remainder = a*a/2*(x/(x*x-a)+(x*x+a)/(x*x-a)**2)
    left = 1-x+x**3/6-a*(1+x)/2+remainder
    right = 1-x+x**4/24-a*(D(".5")+x/6+x*x/6)+remainder
    assert left > D(".067") and right < D("-.0053")
    h = 1+x*x/2+x**3/6-a*(1+x/2)+a*a*x/(2*(x*x-a))
    peak = 1-(-x).exp()*h
    slack = (hi*s).exp()-1+100*s*hi
    assert slack < D(".00004") and peak+slack < D(".499494")
    # Independent scan of each support-size term, including the near-cusp maximum.
    cap = float(a)
    maximum = 0
    for j in range(6900, 15001):
        u = j/10000
        alpha = min(.5, cap/u**2, 1-(u/(u+2))**.5)
        pairs = alpha*u*u
        triples = cap*u/2-u**3*alpha**2/(2*(1-alpha))
        four = min(u**4/24, cap*u*u/6)
        five_up = exp(u)-(1+u+u*u/2+u**3/6+u**4/24)
        maximum = max(maximum, exp(-u)*(u+pairs+triples+four+five_up))
    assert 0 <= float(peak)-maximum < 2e-6
    print("TF48 p", float(p), "34 basic", float(basic), "35 cusp", float(x),
          "peak", float(peak), "with slack", float(peak+slack), "grid", maximum)


def moments():
    ring = fmpz_mod_poly_ctx(2)
    x = ring([0, 1])
    assert (x**19+x**5+x**2+x+1).is_irreducible()
    field = Field(4)
    tags = range(1, 16)
    codes = {}
    totals = Counter()
    for size in (1, 2, 3):
        for marked in combinations(tags, size):
            first = reduce(xor, marked)
            third = reduce(xor, (field.power(v, 3) for v in marked))
            code = first, third
            if size == 3:
                if code in codes:
                    assert set(codes[code]).isdisjoint(marked)
                    totals["triple aliases"] += 1
                continue
            assert first and code not in codes
            codes[code] = marked
            product = field.mul(field.power(first, 3) ^ third, field.inverse(first))
            roots = tuple(v for v in tags if field.mul(v, v ^ first) == product)
            assert roots == marked
            totals["decoded"] += 1
    assert totals["triple aliases"]
    assert reduce(xor, tags) == reduce(xor, (field.power(v, 3) for v in tags)) == 0
    assert all((v ^ v, field.power(v, 3) ^ field.power(v, 3)) == (0, 0) for v in tags)
    print("field", dict(totals), "all fifteen cancel")


def projected_pairs():
    field = Field(3)
    for direction in range(1, 8):
        images = set()
        for a, b in combinations(range(1, 8), 2):
            cube = field.power(a, 3) ^ field.power(b, 3)
            images.add((a ^ b, min(cube, cube ^ direction)))
        assert len(images) == (4-1)*(4+2)
    size = 2**19
    groups = size-1
    pairs = (size//2-1)*(size//2+size//4)-groups
    p = DENSITY*(1+D("1e-12"))/(D("2.995")/48-D("3e-18"))
    s = p/(1-p)
    success = (1-p)**(10*groups)*(10*groups*s+100*pairs*s*s)
    assert success > D(".52714")
    print("projected pairs", pairs, "TF48 comparison", float(success))


def dense_control():
    n = 13_000_000
    mean_low = 4*n*(D("2.995")/43-D("3e-18"))
    mean_high = 4*n*SURVIVAL
    shortage = mean_high/(mean_high+(mean_low-D(".9")*CAP)**2)
    weight = D(".15")*CAP-14
    assert 2**38*(D(31)/32)**weight < D(2)**-2000
    assert 6*n*n*D(2)**-2040 < D(2)**-1980
    assert (D("2.995")/43-D("3e-18"))/64 > 2*DENSITY
    ceiling = 1-(D(63)/64)**7+shortage+D(2)**-1900
    assert ceiling < D(".105")
    print("dense control", "shortage", float(shortage), "upper", float(ceiling))


def bernstein_floor(func, degree, left, right, pieces):
    """Recover exact Bernstein coefficients from forward differences."""
    lower = F(1)
    for j in range(pieces):
        xs = [left+(right-left)*F(j*degree+k, pieces*degree) for k in range(degree+1)]
        samples = [func(x) for x in xs]
        # Interpolate in the local variable t on [0,1] at t=k/degree.
        power = [F(0)]*(degree+1)
        basis = [F(1)]
        for k in range(degree+1):
            for i, c in enumerate(basis):
                power[i] += samples[0]*c
            samples = [b-a for a, b in zip(samples, samples[1:])]
            basis = [(a*degree-b*k)/(k+1) for a, b in zip([F(0)]+basis, basis+[F(0)])]
        coefficients = [sum(power[i]*F(comb(k, i), comb(degree, i)) for i in range(k+1))
                        for k in range(degree+1)]
        assert coefficients[0] == func(xs[0]) and coefficients[-1] == func(xs[-1])
        lower = min(lower, *coefficients)
    return lower


def two_marks(z):
    a, b = 1-z+z*z/2, z-z*z
    return 4*a**3*(1-a)+6*a*a*b*b


def priority(z, empty):
    r = F(6, 11)
    return r*(1-empty**4)+4*(1-r)*z*(1-z)*empty**3


def buckets():
    capacity = [0, 1]
    previous = [0, 0]
    for bits in range(2, 144):
        best, used = max((min(8*capacity[k]//3+1, capacity[k]+7*((1 << (bits-k))-1)), k)
                         for k in range(1, bits))
        capacity.append(best)
        previous.append(used)
    assert capacity[142] < 4_800_000 <= capacity[143]
    k = 143
    ends = []
    while k:
        ends.append(min(4_800_000, capacity[k]))
        k = previous[k]
    ends.reverse()
    sizes = [right-left for left, right in zip([0]+ends, ends)]
    assert sum(((b+6)//7).bit_length() for b in sizes) == 143
    assert all(8*h >= 3*(m-1) for h, m in zip(ends, ends[1:]))
    print("priority capacities", capacity[-2:], "buckets", sizes)
    first = Counter()
    for mask in range(1, 1 << 16):
        for start, end in ((0, 1), (1, 3), (3, 9), (9, 16)):
            selected = ((mask % (1 << end)) >> start).bit_count()
            if selected:
                first[mask.bit_count()] += selected == 1
                break
    assert first[1] == 16
    assert min(F(first[t], comb(16, t)) for t in range(2, 17)) > F(6, 11)
    assert F(15, comb(16, 2)) < F(6, 11)
    print("priority toy minimum", min(F(first[t], comb(16, t)) for t in range(2, 17)))


def annual():
    for bits, n, cap in ((38, 13_000_000, CAP), (143, 2**24, 4_800_000)):
        z = n*F(DENSITY)
        if bits == 38:
            gross = bernstein_floor(two_marks, 8, z, F(1, 2), 4)
            assert gross == two_marks(z)
            # Two marks can touch the dropped group or share any retained group.
            placement = D(14)/cap+D(6)/(cap-1)
        else:
            lower = bernstein_floor(lambda t: priority(t, 1-t), 5, z, F(1), 8)
            upper = bernstein_floor(lambda t: priority(t, 1-t+t*t/2), 8, z, F(1), 8)
            gross = min(lower, upper, F(45, 88))
            assert gross == F(45, 88)
            placement = D(0)
        mean = 4*n*SURVIVAL
        assert mean < cap
        overflow = mean/(mean+(cap-mean)**2)
        net = D(gross.numerator)/gross.denominator-overflow-placement-RISK-4*D(2)**-12-D(2)**-70
        assert net > D(".505")
        print("fixed", bits, "z", float(z), "gross", float(gross), "overflow", float(overflow),
              "placement", float(placement), "net", float(net))
        per_block, _ = seconds(n, 12)
        fixed = 4*per_block+80*ceil((4*510+16*cap)/41524201)+D(".003")*cap+7200
        for ms in (0, 1):
            left = ANNUAL-fixed-proof_time(ms, 7)
            assert left > 0
            print("clock", ms, "setup", float(fixed), "available", float(left),
                  "per bit", float(left/bits))


if __name__ == "__main__":
    exhaustive()
    envelope()
    moments()
    projected_pairs()
    dense_control()
    buckets()
    annual()
