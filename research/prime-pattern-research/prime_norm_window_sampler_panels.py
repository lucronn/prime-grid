"""Exact cyclic panel probabilities, including repeated indices and empty screens."""

from collections import Counter
from fractions import Fraction
from math import gcd, lcm

from flint import acb, arb, ctx

from prime_norm_window_triad_check import totient
from prime_norm_window_triad_resonance import mobius_table
from prime_norm_window_turns import proof, trial


def progression(depth, extra, size):
    d = 3**depth
    step = 56*d*extra
    # Separate the two depth-five populations before applying their wheel residues.
    lower = d**3//4 if extra == 1 else d**3//2
    first = lower+(1-lower) % d
    origin = next(n for n in range(first, first+step, d)
                  if n % 8 == 5 and n % 7 == 2 and n % extra == 1 % extra)
    values = [origin+j*step for j in range(size)]
    assert values[-1] < d**3 and gcd(origin, step) == 1
    return step, values


def scores(step, values, level):
    """Integer numerator of the score, with a separate primitive Fourier check."""
    mu = mobius_table(level)
    orders = [q for q in range(1, level+1) if gcd(q, step) == 1 and mu[q]]
    scale = lcm(*(totient(q) for q in orders))
    peak = sum(scale//totient(q) for q in orders)
    exact = [0]*len(values)
    waves = [acb(0) for _ in values]
    for q in orders:
        weight = mu[q]*(scale//totient(q))
        divisors = [d for d in range(1, q+1) if q % d == 0]
        roots = [acb(2*arb(j)/q).exp_pi_i() for j in range(q)]
        primitive = [j for j in range(q) if gcd(j, q) == 1]
        for i, n in enumerate(values):
            exact[i] += weight*sum(d*mu[q//d] for d in divisors if n % d == 0)
            waves[i] += weight*sum(roots[j*n % q] for j in primitive)
    assert all(abs(w-v) < arb(2)**-80 for w, v in zip(waves, exact))
    return scale, peak, exact


def coset_sums(weights, width):
    """Sum over slopes at a fixed slot index. Each reachable value repeats g times."""
    size = len(weights)
    result = {}
    for gap in range(1, width):
        g = gcd(gap, size)
        result[gap] = [g*sum(weights[h % g::g]) for h in range(size)]
    return result


def panel_probabilities(weights, primes, width, peak, stats):
    """Accumulate the exact success numerator by total weight, and all conditional sums."""
    size = len(weights)
    selected = Counter()
    conditional = [[0]*size for _ in range(width)]
    for x in range(size):
        for y in range(size):
            indices = [(x+i*y) % size for i in range(width)]
            total = sum(weights[h] for h in indices)
            stats['panels'] += 1
            stats['duplicates'] += int(len(set(indices)) < width)
            stats['empty'] += int(total == 0)
            for i, h in enumerate(indices):
                conditional[i][h] += total
                if primes[h]:
                    assert weights[h] == peak**2 and total > 0
                    selected[total] += weights[h]
    chance = sum(Fraction(amount, total) for total, amount in selected.items())/size**2
    return chance, conditional


def verify_screen(weights, primes, width, peak, energy, scale, level, margin, stats):
    size = len(weights)
    chance, conditional = panel_probabilities(weights, primes, width, peak, stats)
    cosets = coset_sums(weights, width)
    unconditional = sum(weights)
    max_g = max(gcd(gap, size) for gap in range(1, width))
    cap = (size+max_g*(level**2-1))*scale*peak
    jensen = Fraction(0)
    marked = 0
    for i in range(width):
        for h in range(size):
            other = 0
            for j in range(width):
                if i == j:
                    continue
                gap = abs(j-i)
                amount = cosets[gap][h]
                assert margin**2*amount <= energy[gap][h] <= cap
                stats['unequal to independent'] += int(amount != unconditional)
                stats['conditional pairs'] += 1
                other += amount
            assert conditional[i][h] == size*weights[h]+other
            if primes[h]:
                jensen += Fraction(peak**2, conditional[i][h])
                marked += other
    expected_primes = Fraction(width*sum(primes), size)
    mean_other = Fraction(marked, width*sum(primes)*size*peak**2)
    coarse = expected_primes/(1+mean_other)
    lower = expected_primes/(1+(width-1)*cap/(size*peak**2*margin**2))
    assert 0 < lower <= coarse <= jensen <= chance <= 1
    if all(w in (0, peak**2) for w in weights):
        # For integer occupancies the chord joining adjacent reciprocals
        # is a lower bound on every possible value after conditioning.
        left = 1+int(mean_other)
        chord = expected_primes*(2*left-mean_other)/(left*(left+1))
        assert coarse <= chord <= chance
        stats['integer improvements'] += int(chord > coarse)
    return float(chance), float(lower)


def replay(depth, extra, size, level, width, stats):
    step, values = progression(depth, extra, size)
    scale, peak, exact = scores(step, values, level)
    primes = [trial(n) for n in values]
    assert values[0] > level and any(primes)
    assert all(f == peak for f, prime in zip(exact, primes) if prime)
    squared = [f*f for f in exact]
    energy = coset_sums(squared, width)
    available = [w > 0 for w in squared]
    result = [verify_screen(squared, primes, width, peak, energy, scale, level,
                            Fraction(1), stats)]
    for delta in (Fraction(0), Fraction(1, 250), Fraction(3, 40), Fraction(1, 3)):
        # Give exact hits the lowest legal estimate and all misses the highest.
        estimates = [f-delta*peak if f >= peak else f+delta*peak for f in exact]
        weights = [peak**2 if f >= (1-delta)*peak else 0 for f in estimates]
        for i, estimate in enumerate(estimates):
            assert abs(estimate-exact[i]) <= delta*peak
            assert not primes[i] or weights[i] > 0
            stats['strict threshold misses'] += int(primes[i] and estimate == (1-delta)*peak)
            stats['added marks'] += int(weights[i] > 0 and exact[i] < peak)
            available[i] |= weights[i] > 0
        result.append(verify_screen(weights, primes, width, peak, energy, scale, level,
                                    1-2*delta, stats))
    for n, prime, active in zip(values, primes, available):
        if active:
            assert proof(n, depth) == prime
            stats['proof pass' if prime else 'proof reject'] += 1
    print('depth, extra, K, z, slots', (depth, extra, size, level, width),
          'first', values[0], 'primes', sum(primes), 'G', Fraction(peak, scale))
    print('actual/floor squared, threshold exact, .004, .075, 1/3',
          ' '.join(f'{p:.7f}/{q:.7f}' for p, q in result))
    return values


if __name__ == '__main__':
    totals = Counter()
    seen = set()
    with ctx.workprec(150):
        for parameters in ((4, 1, 32, 5, 4), (5, 1, 128, 13, 8),
                           (5, 5, 64, 29, 8), (6, 1, 128, 65, 8)):
            labels = replay(*parameters, totals)
            assert seen.isdisjoint(labels)
            seen.update(labels)
    assert all(totals[key] for key in ('duplicates', 'empty', 'unequal to independent',
                                      'strict threshold misses', 'added marks', 'proof reject'))
    print('distinct labels', len(seen), 'checks', dict(totals))
