"""A one-choice upper sieve when only a common middle increment is hidden."""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product
from math import gcd, isqrt, lcm, prod

from flint import arb, ctx

ctx.prec = 150
B = 1 << 25
LOG2 = arb(2).log()
LOW = arb(".03240017066179")*arb("1.781")
HIGH = arb(".03240017180909")*arb("1.782")
A = arb("25.044")


def reciprocal(t, upper=False):
    """Bounds on the sum of 1/(p-1) for B < p <= 2^t."""
    x = t*LOG2
    if upper:
        return (HIGH*(x+1/(2*x))).log() + arb(1)/B
    return (LOW*(x-1/(2*x))).log()


def normalizer(z):
    # Positive series through degree 20 for the continuous prime-pair mass.
    u = 1-2*A/z
    partial, odd_sum, power = arb(0), arb(0), u
    for j in range(2, 21):
        if j % 2 == 0:
            odd_sum += arb(1)/(j-1)
        power *= u
        partial += 2*odd_sum*power/j
    diagonal = arb(1)/(2*(B-1))
    return 1+reciprocal(z)+partial-diagonal


def divisor_counts(z):
    """Prime and (one plus semiprime) count bounds divided by 2^z."""
    log_d = z*LOG2
    prime = (1+arb("1.5")/log_d)/log_d
    # Partial summation of 1/((p-1)(z-log2(p))) on B < p <= sqrt(D).
    integral = ((z-A)/A).log()
    boundary = 2*(reciprocal(z/2, upper=True) - (z/(2*A)).log())
    pairs = (1+3/log_d)*(integral+boundary)/log_d
    correction = -2/log_d**2 + ((50-z)*LOG2).exp()
    return prime, pairs+correction


def coefficients(z):
    assert 50 < z < 75
    g = normalizer(z)
    count = sum(divisor_counts(z))
    norm = arb(1)/B+(1+arb(1)/B)**2*count/g
    return g, count, norm


def bound(data, z, hidden):
    g, _, norm = data
    return 1/g + norm**2*((2*z-hidden)*LOG2).exp()


def direct_cross(primes, pairs, ratio):
    """Independent upper check of the binned cross term with fixed-point integers."""
    scale = 1 << 80
    size = len(primes)**2
    left = [int((scale*p).ceil().unique_fmpz()) for p in primes]
    right = [int((scale*q).ceil().unique_fmpz()) for q in pairs]
    total = 0
    for i, first in enumerate(left):
        for j, second in enumerate(right):
            den = ratio*i*j
            weight = scale if den <= size else (scale*size + den-1)//den
            total += first*second*weight
    return arb(total)/scale**3


def tapered(hidden):
    ratio, bins = 98, 512
    z = (hidden+arb(ratio).log()/LOG2)/2
    g, count, _ = coefficients(z)
    factor = (1+arb(1)/B)**2
    normal = g-factor*count
    upper = reciprocal(z, upper=True)
    assert 1+upper+upper**2/2 < 3

    # Upper prefix masses dominate both positive decreasing kernel variables.
    previous = [arb(0), arb(0)]
    masses = [[], []]
    for j in range(1, bins+1):
        x = arb(j)/bins
        endpoint = z+x.log()/LOG2
        assert endpoint > 50
        for index, density in enumerate(divisor_counts(endpoint)):
            current = x*density*factor
            assert current > previous[index]
            masses[index].append((current-previous[index])*(bins+1-j)/bins)
            previous[index] = current
    primes, pairs = masses
    p_max, q_max = sum(primes), sum(pairs)

    # For i fixed, min(1, bins²/(ratio*i*j)) is constant up to a threshold.
    prefix = [arb(0)]
    for mass in pairs:
        prefix.append(prefix[-1]+mass)
    tail = [arb(0)]*(bins+1)
    for j in range(bins-1, 0, -1):
        tail[j] = tail[j+1]+pairs[j]/j
    cross = primes[0]*prefix[-1]
    for i in range(1, bins):
        border = min(bins, bins*bins//(ratio*i)+1)
        cross += primes[i]*(prefix[border]+bins*bins*tail[border]/(ratio*i))
    if hidden in (125, 128):
        assert 0 < direct_cross(primes, pairs, ratio)-cross < arb(2)**(-60)

    center = z/2-1
    scale = center*LOG2
    q_min = (15*(reciprocal(center)-arb(1)/B)/(32*(z-25)*LOG2)
             -3*((1+arb("1.5")/scale)/scale)**2/16)
    assert 0 < q_min < q_max
    extra = arb(3)/B
    small = ratio*extra*(2*(p_max+q_max)+extra)
    prime_loss = max(arb(0), ratio*p_max**2-p_max)
    pair_loss = max(ratio*q_max**2-q_max, ratio*q_min**2-q_min)
    residual = prime_loss+pair_loss+2*ratio*cross+small
    assert residual > 0
    result = 1/normal+residual/normal**2
    print("taper h, J lower, primes, pairs lower/upper, cross, residual, upper", hidden,
          *(v.str(13) for v in (normal, p_max, q_min, q_max, cross, residual, result)))
    return result


def physical():
    assert LOW*LOG2*(1-1/(2*(25*LOG2)**2))*A > 1
    grid = [(j, arb(j)/32) for j in range(63*32, 67*32+1)]
    data = {j: coefficients(z) for j, z in grid}
    for h in range(124, 130):
        values = [(bound(data[j], z, h), j) for j, z in grid]
        best, j = min(values, key=lambda item: float(item[0]))
        assert all(index == j or value > best for value, index in values)
        if h >= 126:
            assert best < arb(".5")
        else:
            assert best > arb(".5")
        print("best h, log2 D, ceiling", h, j/32, best.str(15))
    for z, h, cap in ((65, 126, ".49990"), (66, 128, ".49430")):
        g, count, norm = data[z*32]
        value = bound((g, count, norm), z, h)
        assert value < arb(cap)
        print("integer cutoff h, z, G, count/D, absolute weight/D, principal, error, upper",
              h, z, *(v.str(14) for v in (g, count, norm, 1/g, value-1/g, value)))
    caps = [tapered(h) for h in range(124, 129)]
    assert caps[0] > arb(".5") and caps[1] < arb(".49995") and caps[-1] < arb(".49160")


def prime(n):
    return n > 1 and all(n % j for j in range(2, isqrt(n)+1))


def square_controls():
    stats = Counter()
    for base, limit in ((5, 89), (7, 163)):
        wheel = prod(p for p in range(2, base+1) if prime(p))
        primes = [p for p in range(base+1, limit+1) if prime(p)]
        divisors = {}
        for d in range(1, limit+1):
            factors = [p for p in primes if d % p == 0]
            if prod(factors) == d:
                divisors[d] = (-1)**len(factors), prod(p-1 for p in factors)
        g = sum(Fraction(1, phi) for _, phi in divisors.values())
        pairs = [(p, q) for p in primes for q in primes if p < q and p*q <= limit]
        assert len(divisors) == 1 + len(primes) + len(pairs)
        assert g == (1 + sum(Fraction(1, p-1) for p in primes)
                     + sum(Fraction(1, (p-1)*(q-1)) for p, q in pairs))
        weights = {}
        for d, (mu, phi) in divisors.items():
            tail = sum(Fraction(1, f) for c, (_, f) in divisors.items()
                       if c*d <= limit and gcd(c, d) == 1)
            weights[d] = Fraction(mu*d, phi)*tail/g
            assert abs(weights[d]) <= 1
            if d*base > limit:
                assert abs(weights[d]) == Fraction(d, phi)/g
            elif d > 1:
                stats["omitted tail"] += tail != 1
        assert weights[1] == 1
        main = sum(u*v/lcm(d, e) for d, u in weights.items() for e, v in weights.items())
        assert main == 1/g
        mass = sum(map(abs, weights.values()))
        assert mass <= Fraction(limit, base)+(1+Fraction(1, base))**2*len(weights)/g
        taper = {d: 1-Fraction(d, limit) for d in divisors}
        normal = sum(taper[d]/phi for d, (_, phi) in divisors.items())
        signed = {}
        for d, (mu, phi) in divisors.items():
            tail = sum(taper[d*c]/f for c, (_, f) in divisors.items()
                       if c*d <= limit and gcd(c, d) == 1)
            signed[d] = Fraction(mu*d, phi)*tail
            if d*base > limit:
                assert tail == taper[d]
        assert signed[1] == normal and max(map(abs, signed.values())) <= g
        exact = sum(u*v/lcm(d, e) for d, u in signed.items() for e, v in signed.items())
        assert exact == sum(taper[d]**2/phi for d, (_, phi) in divisors.items())
        errors = {}
        for length in (16, 31, 64, 127):
            cap = Fraction(0)
            for d, u in signed.items():
                for e, v in signed.items():
                    loss = abs(u*v)
                    if u*v < 0 and min(d, e)*base > limit:
                        assert gcd(d, e) == 1
                        loss *= min(1, Fraction(length, d*e))
                    cap += loss
            assert cap < sum(map(abs, signed.values()))**2
            errors[length] = cap
            stats["signed improvement"] += 1
        for length, shift, residue in product((16, 31, 64, 127), (0, 1, 3), (1, 11, 17, 19)):
            step = wheel << shift
            start = wheel*(limit+1)+residue
            square = Fraction()
            tapered_square = Fraction()
            for x in range(length):
                n = start+step*x
                value = sum(w for d, w in weights.items() if n % d == 0)**2
                if prime(n):
                    assert value == 1
                    stats["primes"] += 1
                square += value
                tapered_square += sum(w for d, w in signed.items() if n % d == 0)**2
                stats["terms"] += 1
            assert abs(square-length*main) <= mass**2
            assert tapered_square-length*exact <= errors[length]
            stats["progressions"] += 1
            stats["rounding needed"] += square > length*main
        stats["divisors"] += len(weights)
    assert stats["omitted tail"] and stats["rounding needed"]
    print("square checks", dict(stats))


def observation_controls():
    stats = Counter()
    for h, groups in product((1, 2, 3, 4), (2, 3)):
        length = 1 << h
        observed = defaultdict(Counter)
        signed = Counter()
        for words in product(range(length), repeat=groups):
            differences = tuple(value-words[0] for value in words[1:])
            signed[differences] += 1
            relative = tuple(value % length for value in differences)
            choice = sum((j+1)*v for j, v in enumerate(relative)) % groups
            observed[relative][words[choice]] += 1
            stats["draws"] += 1
            stats["wrapped"] += differences != relative
        for relative, counts in observed.items():
            assert counts == Counter(range(length))
            stats["conditional cells"] += 1
        stats["signed singleton"] += sum(count == 1 for count in signed.values())
    assert stats["wrapped"] and stats["signed singleton"]
    print("observation checks", dict(stats))


if __name__ == "__main__":
    physical()
    square_controls()
    observation_controls()
