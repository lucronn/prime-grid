"""Interval simulation of the two-register Salié transform and the zero-shift event."""

from fractions import Fraction
from math import gcd, prod
from pathlib import Path
import json
import sys

from flint import acb, arb, ctx, fmpz


def salie_state(n):
    """Unit input with Jacobi and reciprocal phases, then positive-sign QFT."""
    wave = [acb(0)] * n
    phi = 0
    for a in range(1, n):
        symbol = fmpz(a).jacobi(n)
        if symbol:
            phase = acb(2 * pow(a, -1, n)) / n
            wave[a] = symbol * phase.exp_pi_i()
            phi += 1
    scale = (arb(n) / phi).sqrt()
    return [z * scale for z in acb.dft(wave, inverse=True)], phi


def check(actual, expected):
    if isinstance(expected, Fraction):
        expected = arb(expected.numerator) / expected.denominator
    assert abs(actual - expected) < arb(2)**-85


def local_probability(q, e):
    if e == 1:
        return Fraction(2*q-3, q*(q-1))
    return Fraction(2, q**e)


def run(n):
    # Evolve the whole state before comparing it with the local formulas.
    assert n % 4 == 3
    wave, phi = salie_state(n)
    inv4 = pow(4, -1, n)
    squares = [t*t*inv4 % n for t in range(n)]
    distribution = []
    for d in range(n):
        branch = [wave[(d + offset) % n] for offset in squares]
        amplitudes = acb.dft(branch)
        # Uniform t preparation and the negative-sign QFT each give 1/sqrt(n).
        distribution.append([(z.real*z.real + z.imag*z.imag)/(n*n)
                             for z in amplitudes])

    factors = [(int(q), e) for q, e in fmpz(n).factor()]
    roots = [k for k in range(n) if k*k % n == 1]
    assert len(roots) == 2**len(factors)
    if all(q >= 5 for q, e in factors):
        multiplicities = [0] * n
        for b in squares:
            multiplicities[b] += 1
        assert max(multiplicities)**2 <= n
        assert max(m for b, m in enumerate(multiplicities) if gcd(b, n) == 1) == len(roots)
    zero = prod(local_probability(q, e) for q, e in factors)
    check(sum(distribution[0]), zero)
    check(sum(distribution[0][k] for k in roots), Fraction(len(roots)*phi, n*n))

    proper = [d for d in range(n) if 1 < gcd(d, n) < n]
    chance = sum(sum(distribution[d]) for d in proper)
    chance_unit = prod(1 - local_probability(q, 1) if e == 1
                       else 1 - Fraction(2, q) for q, e in factors)
    split = 1 - chance_unit - zero
    check(chance, split)
    classical = Fraction(sum(1 < gcd(k*k-1, n) < n for k in range(n)), n)
    if all(q >= 5 for q, e in factors):
        assert split <= classical

    extra = arb(0)
    for k in range(n):
        check(sum(row[k] for row in distribution), Fraction(1, n))
        if gcd(k*k-1, n) == 1:
            for q, e in factors:
                conditional = n * sum(row[k] for row in distribution[::q])
                check(conditional, Fraction(1, q*(q-1)) if e == 1 else 0)
        if all(gcd(value, n) in (1, n) for value in (k*k-1, k-1, k+1)):
            extra += sum(distribution[d][k] for d in proper)
    upper = Fraction(2, n) + sum(Fraction(1, q*(q-1)) for q, e in factors if e == 1)
    assert extra < arb(upper.numerator)/upper.denominator + arb(2)**-85
    return dict(n=n, roots=len(roots), zero=str(zero),
                root_given_zero=str(Fraction(len(roots)*phi, n*n)/zero),
                d_split=str(split), classical_split=str(classical),
                extra_per_billion=int((extra*10**9 + arb("0.5")).floor().unique_fmpz()))


def scale():
    sieve = json.loads((Path(__file__).resolve().parent.parent / "folded-lucas/sieve.json").read_bytes())
    height = sieve["m"] + 30
    bound = sieve["trial_limit"]
    survivors = sieve["noncube_survivors"]
    assert bound == 2**27 and survivors == 12082520
    assert 2**30 < sieve["k0"] < sieve["k0"] + 6*(sieve["count"]-1) < 2**31
    max_primes = (height+1) // 27
    exponent = height - max_primes
    extra = arb(1)/bound + 2*survivors*arb(2)**-height
    assert exponent == 319889400 and extra < arb("7.451e-9")
    assert height//2 - max_primes == 153792981
    assert height - 2*max_primes == 307585962
    return dict(max_distinct_primes=max_primes, zero_probability_below_two_to=-exponent,
                product_state_joint_exponent=max_primes-height//2,
                unit_product_state_joint_exponent=2*max_primes-height,
                survivors=survivors, extra_split_upper_per_trillion=7451)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("use assertions and reserve --record for the first run")
    ctx.prec = 160
    ctx.threads = 1
    tests = [run(n) for n in (7, 15, 27, 35, 55, 63, 75, 99, 143, 175, 231)]
    result = dict(experiments=tests, probabilities=sum(row["n"]**2 for row in tests),
                  target=scale())
    path = Path(__file__).with_suffix(".json")
    if sys.argv[1:]:
        with path.open("x") as out:
            json.dump(result, out, indent=2)
            out.write("\n")
    assert result == json.loads(path.read_bytes())
    print(result)
