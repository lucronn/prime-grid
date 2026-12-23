"""Selection on common TF61 lifts via weighted CRT digit exposures."""

from fractions import Fraction
from math import exp, fsum, gcd, isqrt, log, prod, sqrt

from prime_norm_window_wheel_quarticcondition import NOMINAL, TOP, cap


BITS = (8, 32, 64, 128, 256, 384, 512, 4096, 8192, 12288, 14336, 16384, 24576, 32768)
CUTS = (0, 20000, 32768, 50000, 65536, 100000, 131072, 200000)
LIMIT = 1 << 20
SCALE = cap.SCALE


def ceil_ratio(a, b):
    return (a+b-1)//b


def unit_mass(base, limit):
    # A unit contributes valuation zero with probability (p-2)/(p-1)
    # and positive valuation k with probability p^-k until saturation.
    constant = Fraction(1)
    for p in base:
        if p > 2:
            constant *= Fraction(p-2, p-1)
    initial = ceil_ratio(constant.numerator*SCALE, constant.denominator)
    mass = [initial if d%2 == 0 else 0 for d in range(limit+1)]
    mass[0] = 0
    for p in cap.primes_to(limit):
        if p not in base:
            for d in range(p, limit+1, p):
                mass[d] = 0
            continue
        if p != 2:
            for d in range(2*p, limit+1, 2*p):
                mass[d] = ceil_ratio(mass[d]*(p-1), p-2)
        full = p**base[p]
        for d in range(full, limit+1, full):
            mass[d] = 0 if d%(full*p) == 0 else ceil_ratio(mass[d]*p, p-1)
    return [0]+[ceil_ratio(mass[d], d) for d in range(1, limit+1)]


def integrated_mass(base):
    mass = unit_mass(base, cap.BOUND)
    total = 0
    # The omitted log-series tails plus downward rounding are below 1e-14.
    assert 12*(Fraction(2, 3**33*33)*Fraction(9, 8)+Fraction(16, SCALE)) < Fraction(1, 10**14)
    assert cap.HIGH < 2**11*cap.LOW
    for d in range(2, cap.BOUND+1, 2):
        a = max(cap.LOW, cap.K*d)
        total += mass[d]*(cap.lower_log(cap.HIGH, a, cap.LOG_TWO)+10**10)
    print("capped integral numerator at scale 10^48", total)
    assert total*1000 < 2512*SCALE**2


def exposures(base):
    prime = bytearray([1])*LIMIT
    for p in range(2, isqrt(LIMIT)+1):
        if prime[p]:
            prime[p*p::p] = bytes(len(range(p*p, LIMIT, p)))
    amounts = []
    for p in range(2, LIMIT):
        if prime[p]:
            denominator = (p-1)*p**base[p]
            square = ceil_ratio(SCALE*p*p, denominator**2*(p*p-1))
            amounts.append((denominator, square))
    assert min(amounts)[0] == 3660
    amounts.sort()
    # For each of eight coprime residues modulo 30, one first term
    # plus the integral majorizes its infinite arithmetic progression.
    first = LIMIT-1
    tail = 8*(Fraction(1, first*first)+Fraction(1, 30*first))*Fraction(LIMIT**2, LIMIT**2-1)
    all_squares = sum(z for denominator, z in amounts)
    remaining = all_squares + ceil_ratio(SCALE*tail.numerator, tail.denominator)
    assert remaining*10**8 < 860*SCALE
    print("digit square sums, before and after tail", all_squares/SCALE, remaining/SCALE)
    index = 0
    no_hit = SCALE
    bounds = {}
    for cut in CUTS:
        while index < len(amounts) and amounts[index][0] < cut:
            denominator, square = amounts[index]
            no_hit = no_hit*(denominator-1)//denominator
            remaining -= square
            index += 1
        bounds[cut] = (SCALE-no_hit, remaining)
        print("cut, paid coordinates, union, remainder", cut, index,
              (SCALE-no_hit)/SCALE, remaining/SCALE)
    return bounds


def grid(bounds):
    baseline = 3*float(NOMINAL)*TOP/log(cap.LIMIT)*exp(-2.2144)
    for bits in BITS:
        options = []
        for cut, (union, squared) in bounds.items():
            deviation = sqrt(bits*log(2)*squared/(2*SCALE))
            change = 2.512*(union/SCALE+(1-union/SCALE)*deviation)
            options.append((change, cut))
        best, cut = min(options)
        uncut = options[0][0]
        print("bits, ordinary, best, split, log loss", bits, round(baseline*exp(uncut), 9),
              round(baseline*exp(best), 9), cut, round(best, 9))


def certify(bounds):
    # The cost in natural logs is rounded up to the next 1e-6.
    # The old .0026 debit has slack for the new uniform GRH rounding.
    assert cap.LOG_TWO+10**10 < 693148*SCALE//10**6
    allowances = [
        (128, 0, 49, 1139000),
        (256, 0, 70, 1164000),
        (14336, 0, 519, 1823000),
        (16384, 20000, 486, 1764000),
    ]
    for bits, cut, debit, multiplier in allowances:
        union, squares = bounds[cut]
        variance = Fraction(bits*693148*squares, 2*10**6*SCALE)
        deviation = Fraction(isqrt((10**12*variance.numerator)//variance.denominator)+1, 10**6)
        fraction = Fraction(union, SCALE)
        assert variance < deviation**2 < 1
        amount = Fraction(2512, 1000)*(fraction+(1-fraction)*deviation)
        assert amount < Fraction(debit, 1000)
        power = Fraction(22144-10*debit, 10**4)
        assert multiplier*17*cap.LOG_TWO*cap.exp_lower(power) > TOP*SCALE
        ceiling = 3*multiplier*NOMINAL
        assert ceiling < Fraction(1, 2)
        print("bits, log charge, multiplier, three-slot ceiling", bits, float(amount),
              multiplier, float(ceiling))
    failure = Fraction(9306635, 2**64)
    assert failure < Fraction(51, 10**14)
    print("128-bit union over labels and wheels", float(failure))


def exact_mass():
    from collections import Counter

    for base in ({2: 1, 3: 1}, {2: 3, 3: 2}, {2: 4, 3: 1, 5: 1}, {2: 2, 5: 2, 7: 1}):
        wheel = prod(p**e for p, e in base.items())
        counts = Counter(gcd(u-1, wheel) for u in range(wheel) if gcd(u, wheel) == 1)
        mass = unit_mass(base, wheel)
        size = sum(counts.values())
        for d in range(1, wheel+1):
            assert 0 <= size*mass[d]-SCALE*counts[d] < 8*size


def entropy_tests(w, m):
    from collections import Counter

    # Selected laws on j modulo length. A divisor of length gives
    # the joint histogram on the corresponding low prime-power digits.
    length = m//w
    law = Counter()
    for u in range(m):
        if gcd(u, m) == 1:
            d = gcd(w, u-1)
            law[d, gcd(m, u-1)//d] += 1
    size = sum(law.values())
    projections = [r for r in range(1, length+1) if length%r == 0]
    digits = []
    prefix = 1
    for q in cap.primes_to(length):
        power = q
        while length%power == 0:
            prefix *= q
            exposure = sum(n for (d, r), n in law.items() if r%power == 0)
            covered = 1
            while w%(covered*q) == 0:
                covered *= q
            assert exposure*covered*(power//q)*(q-1) == size
            digits.append((power, prefix, exposure/size))
            power *= q
    assert prefix == length
    max_weight = max(item[2] for item in digits)
    square_sum = sum(item[2]**2 for item in digits)
    cutoff = sorted({d for d, r in law})[0]
    retained = sum(n for (d, r), n in law.items() if d <= cutoff)/size
    assert 0 < retained <= 1
    laws = [[(mask >> i) & 1 for i in range(length)] for mask in range(1, 2**length)]
    laws.extend([[1+(i*i+b*i)%7 for i in range(length)] for b in range(5)])
    for weights in laws:
        total = sum(weights)
        tv, entropy = {}, {}
        for r in projections:
            counts = [sum(weights[j::r]) for j in range(r)]
            tv[r] = sum(abs(r*c-total) for c in counts)/(2*r*total)
            entropy[r] = fsum(c/total*log(r*c/total) for c in counts if c)
        previous = 0.
        charges = {}
        for power, prefix, exposure in digits:
            charges[power] = max(0., entropy[prefix]-previous)
            previous = entropy[prefix]
        for r in projections:
            seen = [charge for power, charge in charges.items() if r%power == 0]
            assert entropy[r] <= sum(seen)+1e-12
            assert tv[r] <= sum(sqrt(c/2) for c in seen)+1e-12
        mean = sum(n*tv[r] for (d, r), n in law.items())/size
        paid = sum(n*tv[r] for (d, r), n in law.items() if d <= cutoff)/size
        assert paid <= retained*mean + 1e-12
        assert mean**2 <= min(max_weight, square_sum)*entropy[length]/2 + 1e-12
    return len(laws)


def ranking():
    from collections import Counter
    from itertools import product

    bases = (2, 3, 5, 7, 11)
    lifts = list(product(*(range(p) for p in bases)))
    forecasts = []
    for label in (0, 1):
        sums, counts, records = Counter(), Counter(), []
        for point in lifts:
            values = tuple((x+label*(p//2))%p < (p+1)//2 for x, p in zip(point, bases))
            # Two fixed partitions hide different coordinates of the same lift.
            record = values[:label]+values[label+1:]
            sums[record] += sum(values)
            counts[record] += 1
            records.append(record)
        forecasts.append([Fraction(sums[record], len(bases)*counts[record]) for record in records])
    mean = sum(Fraction((p+1)//2, p) for p in bases)/len(bases)
    assert all(sum(row) == mean*len(lifts) for row in forecasts)
    best = [min(pair) for pair in zip(*forecasts)]
    tail = Fraction(3, 10)
    failure = sum(x <= mean-tail for x in best)/len(best)
    bound = 2*exp(-2*float(tail)**2*len(bases))
    assert 0 < failure < bound < 1
    print("adaptive toy ranking, lifts, observed, upper", len(best), failure, bound)
    # One of two identical fair bits always reveals the selected bit.
    # Treating the two as independent would halve the conditional divergence.
    prior = [(0, 0), (1, 1)]
    joint = log(len(prior))
    revealed = sum(log(len({x[i] for x in prior})) for i in range(2))/2
    assert revealed > joint/2
    survival = [(0, 0), (1, 1)]
    assert sum(prod(row) for row in survival)/2 > prod(sum(col)/2 for col in zip(*survival))


if __name__ == "__main__":
    base = cap.census()
    integrated_mass(base)
    bounds = exposures(base)
    grid(bounds)
    certify(bounds)
    exact_mass()
    print("selection laws", [entropy_tests(w, m) for w, m in ((2,24), (6,60), (12,72), (6,54))])
    ranking()
