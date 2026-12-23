"""Small exact checks and finite prices for a threshold on a sum of binary votes."""

from collections import Counter
from fractions import Fraction as Fr
from itertools import product
from math import comb, gcd, isqrt, lcm, pi, prod, sin
from flint import arb, ctx

from prime_norm_half_lottery_anchors import unary
from prime_norm_half_lottery_tails import folded_product, supported
from structure import primes_through


def matching_moments():
    stats = Counter()
    for n in range(4, 13, 2):
        for parity in (0, 1):
            masses = [2*comb(n, j) if j % 2 == parity else 0 for j in range(n+1)]
            for k in range(n+1):
                diff = sum((masses[j]-comb(n, j))*j**k for j in range(n+1))
                assert (diff == 0) == (k < n)
                stats["equal"] += not diff
            for cutoff in range(1, n+1):
                gap = sum(masses[cutoff:])-sum(comb(n, j) for j in range(cutoff, n+1))
                assert abs(gap) == comb(n-1, cutoff-1)
                stats["threshold gaps"] += 1
    print("parity-conditioned bits", dict(stats))


def prefix_norms():
    # All values in these controls are Gaussian integers below 2^53.
    stats = Counter()
    for moduli in ((3, 4, 5, 6), (2,)*8):
        # Equal-probability local symbols, with arbitrary repetitions of each phase.
        tables = [[1j**((j*j+2*i*j+i) % 4) for j in range(m)] for i, m in enumerate(moduli)]
        means = [sum(table) for table in tables]
        centers = [(int(m*m-(s*s.conjugate()).real), int((s*s.conjugate()).real))
                   for m, s in zip(moduli, means)]
        norms = [Counter() for _ in moduli]
        parity_norms = [Counter() for _ in moduli]
        for outcome in product(*(range(m) for m in moduli)):
            coeff = [1]
            full = 1
            for i, (m, j) in enumerate(zip(moduli, outcome)):
                value = m*tables[i][j]
                center = value-means[i]
                updated = [0]*(len(coeff)+1)
                for k, term in enumerate(coeff):
                    updated[k] += term*means[i]
                    updated[k+1] += term*center
                for k, term in enumerate(coeff):
                    previous_error = full-sum(coeff[:k+1])
                    current_error = value*full-sum(updated[:k+1])
                    assert current_error == value*previous_error+center*term
                    stats["prefix identities"] += 1
                full *= value
                assert sum(updated) == full
                for k, term in enumerate(updated):
                    square = (term*term.conjugate()).real
                    assert square.is_integer() and square < 2**53
                    norms[i][k] += int(square)
                    if sum(outcome) % 2 == 0:
                        parity_norms[i][k] += int(square)
                coeff = updated
        counts = [1]
        for i, (variance, mean_square) in enumerate(centers):
            new = [0]*(len(counts)+1)
            for k, mass in enumerate(counts):
                new[k] += mean_square*mass
                new[k+1] += variance*mass
            counts = new
            for k, mass in enumerate(counts):
                assert norms[i][k] == mass*prod(moduli)
                stats["squared norms"] += 1
                if moduli[0] == 2 and 2*k < len(moduli):
                    assert parity_norms[i][k]*2 == norms[i][k]
                    stats["dependent norms"] += 1
    print("centered products", dict(stats))


def sign_approx(x):
    if x == 0:
        return arb(0)
    y = arb(abs(x.numerator))/x.denominator
    remainder = arb(2).zeta(y)-1/y-1/(2*y*y)
    assert remainder > 0 and remainder < 1/(6*y**3)
    return (1 if x > 0 else -1)*(1-2*(y.sin_pi()/arb.pi())**2*remainder)


def sampling():
    stats = Counter()
    for width in (Fr(2), Fr(5, 2), Fr(13, 4), Fr(6), Fr(11), Fr(35, 2), Fr(32)):
        for j in range(-40, 41):
            x = Fr(2*j+1, 2)/width
            y = arb(x.numerator)/x.denominator
            kernel = y.sinc_pi()**2
            plus = (1+sign_approx(x)+kernel)/2
            before = (1+sign_approx(x-1))/2
            square = (y.sinc_pi()+(y-1).sinc_pi())**2
            assert (2*(plus-before)-kernel-square).contains(0)
            assert not (plus < int(x >= 0) or before < 0 or before > 1)
            if x < 0:
                assert before < arb(".01")
            stats["shift checks"] += 1
        radius = 2048
        total = 0.
        for j in range(-radius, radius):
            x = (j+.5)/float(width)
            left = sin(pi*x)/(pi*x)
            right = 1 if x == 1 else sin(pi*(x-1))/(pi*(x-1))
            total += (left*left+(left+right)**2)/2
        # Two tails, using |sinc(x-1)| <= 1/(pi*(|x|-1)).
        gap = 1.5*float(width)-total
        assert -1e-10 <= gap <= 5*float(width)**2/(pi*pi*(radius-1-float(width)))
        stats["sampled sums"] += 1
    print("bandlimited comparison", dict(stats))


def selection():
    stats = Counter()
    for length in range(1, 11):
        for hits in product((0, 1), repeat=length):
            prefix = 1
            gains = 0
            leakage = 0
            for i, hit in enumerate(hits):
                # Extreme wrong-side leakage, with relaxed gates also on the right.
                before = 1 if not hit else 63
                plus = 3 if not hit else 102
                gain = plus*prefix*100**(length-i-1)
                if hit and not any(hits[:i]):
                    assert gain >= 99**i*100**(length-i)
                    stats["winners"] += 1
                gains += gain
                leakage += (plus-before)*100**(length-1)
                prefix *= 100-before
            assert gains <= 100**length+leakage
            stats["groups"] += 1
    print("ordered decisions", dict(stats))


def crt_panels():
    xs, ys = unary(600)
    stats = Counter()
    for periods in ((5, 7, 11), (5, 7, 10), (5, 5, 11), (7, 11, 13), (7, 11, 14), (7, 7, 11)):
        words = [folded_product(xs, ys, q) for q in periods]
        width = lcm(*periods)
        slots = (0, 1, 4, 7)

        def scores(residues):
            return tuple(sum((word >> ((r+s) % q)) & 1
                             for word, q, r in zip(words, periods, residues)) for s in slots)

        direct = Counter()
        raw = Counter()
        for a in range(width):
            direct[scores([a]*len(periods))] += 1
        for residues in product(*(range(q) for q in periods)):
            raw[scores(residues)] += 1
        multiplier = prod(periods)//width
        if multiplier > 1:
            changed = any(raw[key] != multiplier*v for key, v in direct.items())
            assert changed == (periods[0] == 7)
            stats["shared-factor failures" if changed else "hidden by zeros"] += 1
            continue
        assert raw == direct
        for candidate in slots:
            admissible = Counter(scores([a]*len(periods)) for a in range(width)
                                 if gcd(96*(a+candidate)+31, width) == 1)
            independent = Counter()
            for residues in product(*(range(q) for q in periods)):
                if all(gcd(96*(a+candidate)+31, q) == 1 for a, q in zip(residues, periods)):
                    independent[scores(residues)] += 1
            assert admissible == independent
            assert 0 < sum(admissible.values()) < width
            for q, word in zip(periods, words):
                symbols = [a for a in range(q) if gcd(96*(a+candidate)+31, q) == 1]
                for s in slots:
                    actual = Fr(sum((word >> ((a+s) % q)) & 1 for a in symbols), len(symbols))
                    base = Fr(word.bit_count(), q)
                    assert len(symbols)*actual*(1-actual) <= q*base*(1-base)
                    stats["unit variances"] += 1
            for cutoffs in product((1, 2, 3), repeat=len(slots)):
                index = slots.index(candidate)
                def won(counts):
                    return sum(n for row, n in counts.items() if row[index] >= cutoffs[index]
                               and all(row[i] < cutoffs[i] for i in range(index)))
                assert won(admissible) <= won(raw)
                stats["unit decisions"] += 1
    print("signed CRT", dict(stats))


def sieve_controls():
    stats = Counter()
    modulus = 5*7
    count = 431
    for z in (19, 31, 67):
        factors = supported([p for p in primes_through(z) if p > 7], z)
        weights = {n: Fr(1, prod(p-1 for p in ps)) for n, ps in factors.items()}
        denominator = sum(weights.values())
        coeff = {n: (-1)**len(ps)*n*sum(w for v, w in weights.items() if v % n == 0)
                 / denominator for n, ps in factors.items()}
        assert all(abs(x) <= 1 for x in coeff.values())
        label = [96*(i+100)+31 for i in range(count)]
        cells = Counter()
        for i, value in enumerate(label):
            measure = sum(c for n, c in coeff.items() if value % n == 0)**2
            prime = all(value % p for p in range(2, isqrt(value)+1))
            assert measure >= int(prime)
            cells[i % modulus] += measure
            stats["prime majorants"] += 1
        for r in range(modulus):
            assert abs(cells[r]-Fr(count, modulus)/denominator) <= len(coeff)**2
            stats["partial cells"] += 1
    print("Selberg", dict(stats))


def residual_powers():
    stats = Counter()
    for y in (8, 16, 32):
        prime_powers = [0]*(y**3)
        for p in primes_through(y**3-1):
            for i in range(p, y**3, p):
                prime_powers[i] = p
        wheel = lcm(*range(1, y+1))
        for q in range(1, y**3):
            n = q
            powers = []
            while n > 1:
                p = prime_powers[n]
                power = 1
                while n % p == 0:
                    power *= p
                    n //= p
                if power > y:
                    powers.append(power)
            assert len(powers) <= 2
            extended = wheel
            if len(powers) == 2:
                small = min(powers)
                assert q > y*y and small*small <= q
                extended = lcm(extended, small)
                stats["pairs"] += 1
            extra = q//gcd(q, extended)
            if extra > 1:
                p = prime_powers[extra]
                if wheel % p == 0:
                    stats["nested powers"] += 1
                while extra % p == 0:
                    extra //= p
                assert extra == 1
            stats["periods"] += 1
    print("residual blocks", dict(stats))


def ordered_price(r, share, envelope):
    cost = arb(".42")*2*arb.pi()
    current = sum(cost/(2*(envelope-i*share)) for i in range(r))
    earlier = (r-1)*cost*(1+1/(12*arb.pi()**2))/share
    return (1+current+earlier)/(r*arb(".99")**(r-1))


def unit_ratio(exponent):
    log_x = exponent*arb(2).log()
    return (arb(".110454")/3*arb("1.782")*log_x
            *(1+1/(2*log_x**2))*(arb(1)/exponent).exp())


def extended_price():
    base = 24*1077871+24*2**18
    assert base < 33000000
    assert 320*10**9*8*18109703 < 2**66
    assert 33000000+64*2**42 < 2**49
    assert 33000000+24*2**42 < 2**47
    slack = 221461780-33000000-166096420-29-27-200000*(64+43)-2
    assert slack > 900000
    assert Fr(270**2, 1-2*Fr(1, 2**22)) < 72901
    assert (100000-72901)**2/(400000*arb(2).log()) > 2600
    assert 27/arb.pi() > 8
    assert 24/(23*(2*arb.pi()).sqrt())+8*(-arb(8)**2*arb(".45")).exp() < arb(".42")
    marginal = arb("1.30289e-8")/arb(".11")
    price = ordered_price(10, 27, 270)
    for exponent in (47, 49):
        ratio = unit_ratio(exponent)
        total = 7600000*marginal*(ratio*price+arb(2)**-70)
        assert total < arb(".5")
        print("extended", exponent, "base", base, "slack", slack, "ratio", ratio,
              "average", price, "shallow", total)
    for low, high in ((0, 450), (450, 650), (650, 870)):
        cost = arb(".42")*2*arb.pi()
        best = 2/(1+(1+high/cost).sqrt())
        bound = 7600000*6*best/(arb(".11")*arb(2).log()*(157708128-210*low**2))
        assert bound > arb(".5")
        print("optimistic deep cost inequality", low, high, bound)


def prices():
    log2 = arb(2).log()
    unit_price = unit_ratio(46)
    assert unit_price < arb("2.15")
    print("extra unit ratio", unit_price)
    degree = 220000
    order = 2*degree
    envelope = 420
    overhead = 64*order+41*order
    prime_slack = 213073146-166096420-29-27-overhead-2
    sieve_slack = 157708128-2*52000000-overhead-28
    assert prime_slack > 700000 and sieve_slack > 700000
    assert Fr(envelope**2, 1-2*Fr(1, 2**22)) < 176401
    tail_bits = (degree-176401)**2/(4*arb(degree)*log2)
    assert tail_bits > 3100
    print("expanded moment slack", prime_slack, sieve_slack, "norm bits", tail_bits)
    atom_constant = (24/arb(23))/(2*arb.pi()).sqrt()
    assert atom_constant+11*(-arb(11)**2*arb(".45")).exp() < arb(".42")
    assert envelope/(12*arb.pi()) > 11
    assert 1/(6*arb.pi()**2*arb("1.2")**3) < arb(".01")
    assert 1/(6*arb.pi()**2)*(arb(".2").sin_pi())**2 < arb(".01")
    cap = 3800000
    marginal = arb("1.30289e-8")/arb(".11")
    price = arb("2.15")
    loss = arb(".99")
    for r in range(8, 13):
        mass = arb(".42")*3*arb.pi()*r/envelope
        per_slot = (arb(1)/r+mass)/loss**(r-1)
        total = 2*((cap+r-1)//r)*r*marginal*(price*per_slot+arb(2)**-70)
        print("group", r, "mass", mass, "avg", per_slot, "shallow", total)
        assert total < arb(".5")
    r = 12
    optimized = ordered_price(r, 35, envelope)
    factor = 2*((cap+r-1)//r)*r*(price*optimized+arb(2)**-70)
    print("split group", optimized, "shallow", factor*marginal,
          "deep", factor*3/(arb(".11")*52000000*log2))
    shift = arb(".42")*2*arb.pi()/envelope+arb(2)**-70
    for name, bound in (("shallow", marginal*price),
                        ("deep", 3*price/(arb(".11")*52000000*log2))):
        required = arb(".5")/bound-2*cap*shift
        print(name, "per slot", bound, "CDF gap", shift, "expected shortlist above", required)


if __name__ == "__main__":
    ctx.prec = 96
    matching_moments()
    prefix_norms()
    sampling()
    selection()
    crt_panels()
    sieve_controls()
    prices()
    residual_powers()
    extended_price()
