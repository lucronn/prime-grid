"""Check the Fourier factor screen on small Mersenne numbers and bound its scale."""

from collections import Counter
from fractions import Fraction
from itertools import product
import json
from math import factorial, gcd
from pathlib import Path
import sys

from flint import acb, arb, ctx, fmpz


HERE = Path(__file__).resolve().parent
RANKING = HERE.parents[1] / "broad-screen" / "ranking.json"


def fourier_mass(weights):
    norm2 = sum(a*a for a in weights)
    amplitudes = acb.dft([acb(a) for a in weights])
    probabilities = [(z.real*z.real + z.imag*z.imag) / (len(weights)*norm2)
                     for z in amplitudes]
    assert abs(sum(probabilities) - 1) < arb(2)**-100
    return probabilities


def small_gain():
    p = 11
    n = 2**p - 1
    support = {(1 + 2**gap)*2**j % n for gap in (2, 4) for j in range(p)}
    assert len(support) == 22
    probabilities = fourier_mass([int(x in support) for x in range(n)])
    proper = [k for k in range(n) if 1 < gcd(k, n) < n]
    for d in (23, 89, n):
        counts = Counter(x % (n//d) for x in support)
        pairs = sum(c*c for c in counts.values())
        assert abs(sum(probabilities[::d])*d*len(support) - pairs) < arb(2)**-100
    assert abs(sum(probabilities[k] for k in proper)*n - 180) < arb(2)**-100
    assert len(proper) == 110
    factors = sorted({gcd(5*2**i - 17, n) for i in range(p)} - {1})
    assert factors == [23, 89]
    return dict(n=n, support_size=len(support), factors=factors,
                uniform=f"{len(proper)}/{n}", fourier=f"180/{n}",
                gain=str(Fraction(180, len(proper))))


def divisors_above_one(n):
    return [d for d in range(2, n+1) if n % d == 0]


def sparse_checks(p):
    n = 2**p - 1
    divisors = divisors_above_one(n)
    powers = [1 << j for j in range(p)]
    supports = {w: set() for w in (1, 2, 3)}
    checks = 0
    for digits in product((-1, 0, 1), repeat=p):
        x = sum(a*b for a, b in zip(digits, powers)) % n
        weight = p - digits.count(0)
        for w, support in supports.items():
            if weight <= w:
                support.add(x)
        if x:
            d = n // gcd(n, x)
            assert factorial(weight) * 2**p <= (2*d)**weight
            checks += 1

    window_tests = 0
    for w, support in supports.items():
        for d in divisors:
            width = (d-1).bit_length() + 1
            counts = Counter(x % (n//d) for x in support)
            largest = max(counts.values())
            assert p*(largest-1) <= largest*width*w
            assert largest**p * 256**(width*p) <= 257**(width*p) * 512**(width*w)
            window_tests += 1
    return checks, window_tests


def carry_sum(offset, p):
    """Trace of the product of twice the normalized carry matrices."""
    a, b, c, d = 1, 0, 0, 1
    for j in range(p):
        if (offset >> j) & 1:
            a, b, c, d = -a, 2*b-a, -c, 2*d-c
        else:
            a, b, c, d = 2*a-b, -b, 2*c-d, -d
    return a+d


def dense_checks(p):
    n = 2**p - 1
    weights = [(-1)**x.bit_count() for x in range(n)]
    weights[0] += (-1)**p
    assert weights[0] == 0
    probabilities = fourier_mass(weights)
    correlations = acb.dft([acb(a*(n-1)) for a in probabilities])
    assert abs(correlations[0] - (n-1)) < arb(2)**-100
    for t in range(1, n):
        assert abs(correlations[t] - carry_sum(t, p)) < arb(2)**-100, (p, t)
    classes = 0
    for d in divisors_above_one(n):
        width = (d-1).bit_length()
        carry_limit = arb(4) / 2**(p//(width+1))
        pair_limit = 4*(arb(16)/27)**(width//2)
        for j in range(d):
            chance = sum(probabilities[j::d])
            assert abs(chance - arb(1)/d) < carry_limit
            assert chance < pair_limit
            classes += 1
    return n-1, classes


def scale():
    lead = json.loads(RANKING.read_bytes())["leaders"][0]
    p, bits = lead["p"], lead["bits"]
    assert (p, bits) == (337223773, 84) and fmpz(p).is_prime()
    prime_count = p // bits
    log_two = arb(2).log()
    divisor_cost = (arb(2)*prime_count / (2**(bits//4) - 1)).exp()
    assert divisor_cost.log()/log_two < arb("5.524")

    w = 10**6
    gap = arb(p)/(2*w) - 1 + (arb(2*w).log() - 1)/log_two
    assert gap > arb("187.1") and p*log_two > 2*w
    assert 3*224*w < 2*p
    rate = (arb(257)/256).log()/log_two + arb(9)*w/p
    assert rate < arb("0.033")
    short = arb(2)*prime_count*(prime_count+1)/2**187
    long = divisor_cost * ((225*rate - arb(223)*3/4)*log_two).exp()
    assert short + long < arb(2)**-142

    cutoff = 30000
    blocks = p//(cutoff+1)
    assert blocks == 11240 and cutoff % 4 == 0
    small = arb(2)**(2 + cutoff//4 - blocks)
    # Beyond the cut, the worst product bound is at the first odd width.
    assert arb(2).sqrt()*16/27 < 1
    large = 4*(log_two*(cutoff+1)/4).exp()*(arb(16)/27)**(cutoff//2)
    assert large < small and arb(2)**(-3*cutoff//4) < small
    assert small*divisor_cost < arb(2)**-3732
    uniform = arb(prime_count)/2**bits
    assert uniform + arb(2)**-142 < arb("2.08e-19")
    return dict(exponent=p, assumed_trial_bits=bits, prime_divisors_at_most=prime_count,
                max_signed_terms=w, collision_log2_d_above=187,
                sparse_l1_below_power_of_two=-142, dense_cutoff_bits=cutoff,
                dense_min_blocks=blocks, dense_l1_below_power_of_two=-3732,
                proper_factor_probability_below="2.08e-19")


def main():
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("enable assertions, use --record for the first calculation")
    ctx.prec = 192
    sparse = [sparse_checks(p) for p in (3, 5, 7, 11)]
    dense = [dense_checks(p) for p in (3, 5, 7, 9, 11, 13)]
    result = dict(example=small_gain(), signed_differences=sum(x for x, _ in sparse),
                  window_tests=sum(y for _, y in sparse),
                  correlations=sum(x for x, _ in dense),
                  frequency_classes=sum(y for _, y in dense), scale=scale())
    path = HERE / "interference.json"
    if sys.argv[1:]:
        with path.open("x") as stream:
            json.dump(result, stream, indent=2)
            stream.write("\n")
    assert json.loads(path.read_bytes()) == result
    print(result)


if __name__ == "__main__":
    main()
