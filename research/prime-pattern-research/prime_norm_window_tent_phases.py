"""Independent small controls for dyadic tent phases and conditional energy."""

from cmath import exp
from collections import Counter, defaultdict
from math import pi, sin
from random import Random


def phase(q, k):
    return exp(2j*pi*(k % q)/q)


def gauss(q, quadratic, linear):
    return sum(phase(q, quadratic*x*x+linear*x) for x in range(q))


def completed(q, z, a, c, target):
    if (z+a) % 4 or c % 2:
        return 0j
    n = 9*a*a+2*c*c
    numerator = (72*target+17)*z+18*a-8*c+n*pow(z, -1, 8*q)
    unit = 1j if z % 8 < 4 else -1j
    return unit*8**.5/q*phase(8*q, -pow(9, -1, 8*q)*numerator)


def complete_checks(stats):
    rng = Random(272)
    for q in (8, 16, 32, 64, 128, 256):
        for trial in range(64):
            z = rng.randrange(1, q, 2)
            a = rng.randrange(-q//2, q//2)
            c = rng.randrange(-q//2, q//2)
            target = rng.randrange(-100, 101)
            if trial % 2:
                a -= (a+z) % 4
                c -= c % 2
            direct = (gauss(q, 2*z, z+a)*gauss(q, 9*z, c-2*z)
                      * phase(q, -z*target)/q**2)
            value = completed(q, z, a, c, target)
            assert abs(direct-value) < 1e-12
            stats["nonzero Gauss" if value else "zero Gauss"] += 1

    # At Q=64, A=8, N=-55 and n=9 the first derivative vanishes
    # modulo 8A, yet the quadratic term in the reciprocal survives.
    lifts = [completed(64, 1+8*i, -1, 0, -1) for i in range(8)]
    assert abs(sum(lifts)-8*lifts[0]) > .1


def histogram(s, radius):
    """Integer convolution from the original norm, then a positive-sign DFT."""
    modulus = s*s
    counts = [0]*modulus
    for x in range(1-radius, radius):
        for v in range(1-radius, radius):
            norm = 9*(4*x+1)**2+8*(9*v-1)**2
            counts[((norm-17)//72) % modulus] += (radius-abs(x))*(radius-abs(v))
    values = [modulus*w/radius**4 for w in counts]
    roots = [phase(modulus, i) for i in range(modulus)]
    spectrum = [sum(w*roots[k*t % modulus] for t, w in enumerate(values))/modulus
                for k in range(modulus)]
    assert abs(spectrum[0]-1) < 1e-12
    return values, spectrum


def spatial_weights(q, radius):
    """Aggregate equal norms before evaluating any target phases."""
    inverse = pow(9, -1, 8*q)
    weights = {}
    for a in range(-q//2, q//2):
        if a == 0:
            weights[a] = 1
        elif a*radius % q == 0:
            weights[a] = 0
        else:
            weights[a] = (sin(pi*a*radius/q)/(radius*sin(pi*a/q)))**2
    by_class = {1: defaultdict(complex), 3: defaultdict(complex)}
    for a in range(1-q//2, q//2, 2):
        terms = by_class[-a % 4]
        for c in range(-q//2, q//2, 2):
            if weights[c]:
                terms[9*a*a+2*c*c] += (weights[a]*weights[c]
                                        * phase(8*q, -inverse*(18*a-8*c)))
    return by_class


def grouped(spectrum, g, q, low, target):
    step = q//low
    return {z: sum(spectrum[g*u]*phase(q, -target*u) for u in range(z, q, step))
            for z in range(1, step, 2)}


def energy_check(terms, spectrum, g, q, low, target, stats):
    coarse = min(low, 1 << ((q.bit_length()-4)//2))
    step = q//coarse
    assert step % (8*coarse) == 0 and low**2 <= 16*g*coarse**2
    inverse = pow(9, -1, 8*q)
    norm = 72*target+17
    reference = grouped(spectrum, g, q, coarse, target)
    for u in range(1, 8*coarse, 2):
        kept = [(n, value) for n, value in terms[u % 4].items()
                if (n-norm*u*u) % (8*coarse) == 0]
        observed = 0.
        for z in range(u, step, 8*coarse):
            reciprocal = pow(z, -1, 8*q)
            total = sum(value*phase(8*q, -inverse*n*reciprocal) for n, value in kept)
            unit = 1j if z % 8 < 4 else -1j
            amplitude = unit*8**.5/step*phase(8*q, -inverse*norm*z)
            assert abs(reference[z]-amplitude*total) < 1e-11
            observed += abs(total)**2
            stats["grouped modes"] += 1

        bins = defaultdict(complex)
        for n, value in kept:
            bins[n % step] += value*phase(8*q, -inverse*n*pow(u, -1, 8*q))
        predicted = step//(8*coarse)*sum(abs(v)**2 for v in bins.values())
        assert abs(predicted-observed) < 1e-9
        stats["inversion classes"] += 1

    coarse_energy = sum(abs(v)**2 for v in reference.values())
    exact_energy = sum(abs(v)**2 for v in grouped(spectrum, g, q, low, target).values())
    assert exact_energy <= (low//coarse)*coarse_energy+1e-12
    stats["coarsened" if coarse < low else "unchanged"] += 1
    stats["coarsened even g"] += coarse < low and g > 1
    return exact_energy


def replay(stats):
    for s, h in ((8, 2), (16, 2), (16, 4)):
        modulus, radius = s*s, s*h
        values, spectrum = histogram(s, radius)
        c = s//h
        assert all(abs(spectrum[k]) < 1e-12 for k in range(c, modulus, c))
        modes = {g: spatial_weights(modulus//g, radius)
                 for g in (1 << i for i in range(c.bit_length()-1))}
        for low in (2, 4, 8, 16):
            if low > s:
                continue
            physical = (low//2-2)*pow(9, -1, low) % low
            for target in (physical, physical-1):
                costs = [energy_check(terms, spectrum, g, modulus//g, low, target, stats)
                         for g, terms in modes.items()]
                # Mimic an odd wheel stride times the low modulus. All four
                # translates are sampled at each common high word.
                targets = [(target+15*low*i) % modulus for i in range(modulus//low)]
                assert len(set(targets)) == modulus//low
                profiles = [[values[(t+d*4*modulus) % modulus] for t in targets]
                            for d in range(4)]
                assert all(row == profiles[0] for row in profiles)
                assert sum(profiles[0]) == len(targets)
                variance = sum((w-1)**2 for w in profiles[0])/len(targets)
                assert abs(variance-sum(costs)) < 1e-11
                average = [sum(column)/4 for column in zip(*profiles)]
                joint = sum((w-1)**2 for w in average)/len(targets)
                assert joint == variance
                stats["wrong independent variance"] += abs(joint-variance/4) > 1e-10
                stats["systems"] += 1


def physical_bounds():
    a, r = 110_730_963, 166_096_404
    for extra in (0, 22_146_000, 27_682_500):
        s = a+extra
        h = r-3-s
        assert 2*s <= 2*r-18 and 2*s-a <= 221_229_713-49_116_055
        assert 2*h-a == -87-2*extra
        assert 1+(4*s+4)*.694 < 2**29 and r-3 < 2**28
        exponent = 158+a-4*h
        assert exponent == -110_730_631+4*extra
        assert exponent+22 <= -609
        assert 800*2**-64+96_468_992*2**-87+2**-609 < 2**-54
        print("extra, variance exponent, distinct floor", extra, exponent, 17+2*h)


if __name__ == "__main__":
    counts = Counter()
    complete_checks(counts)
    replay(counts)
    assert all(counts[k] for k in ("coarsened even g", "unchanged", "wrong independent variance"))
    print(dict(counts))
    physical_bounds()
