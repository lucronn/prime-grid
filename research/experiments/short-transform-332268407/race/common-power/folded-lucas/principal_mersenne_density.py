"""Local character scores for Mersenne candidates. See the accompanying conditional bounds."""

from fractions import Fraction
from itertools import combinations, product
import json
from math import ceil, factorial, gcd, log, log1p, prod
from pathlib import Path

from flint import arb, ctx

from principal_window import prime_table

ctx.prec = 160
LOG2 = arb(2).log()
GAMMA = arb.const_euler()
LOG_MIN = 99_999_999 * arb(10).log()
LOG_Z = 400_000_000
MARGIN = arb("1.1e-7")
SLOPE = arb("0.54") * arb("1.001")
P_MAX = 10**9
PRIMES = (2, 3, 5)


def intersect(m, modulus):
    """Normalized component count when m divides the congruence modulus."""
    phi = modulus
    for ell in PRIMES:
        if modulus % ell == 0:
            phi -= phi//ell
    return Fraction(1 + int(m % 2 == 0 and modulus % 8 == 0), phi)


def local_checks():
    subsets = [prod(group) for i in range(4) for group in combinations(PRIMES, i)]
    signs = [(-1)**sum(h % ell == 0 for ell in PRIMES) for h in subsets]
    densities = 0
    for valuations in product(range(5), range(4), range(3)):
        d = prod(ell**v for ell, v in zip(PRIMES, valuations))
        for cap in (1, 2, 3, 6, 60, d):
            m = gcd(d, cap)
            total = sum(sign*intersect(m, d*h) for sign, h in zip(signs, subsets))
            expected = Fraction(1)
            for ell, v in zip(PRIMES, valuations):
                if v == 0:
                    expected *= Fraction(ell-2, ell-1)
                else:
                    expected *= Fraction(1, ell**v)
            if m % 2 == 0:
                expected *= 1 + int(d % 8 == 0) - int(d % 8 == 4)
            assert total == expected
            densities += 1

    samples = 0
    for q in prime_table(401):
        if q <= 13:
            continue
        units = range(1, q)
        d = 1
        for ell in PRIMES:
            while (q-1) % (d*ell) == 0:
                d *= ell
        for p in (7, 11, 13):
            primitive = {x for x in units if x != 1 and pow(x, p, q) == 1}
            for cap in (1, 2, 3, 6, 60, d):
                m = gcd(d, cap)
                coset = {2*pow(x, m, q) % q for x in units}
                roots = sum(pow(x, m, q) == 2 for x in units)
                rho = len(primitive)*roots
                assert rho == (p-1)*m*int((q-1) % p == 0 and pow(2, (q-1)//m, q) == 1)
                assert Fraction(len(primitive & coset), len(coset)) == Fraction(rho, q-1)
                assert pow(2, p, q) != 1 or rho > 0
                samples += 1
    print("valuation cases and finite field checks", densities, samples)


def constants():
    # Remove the prime powers and the elementary remainder in the smoothed formula.
    x = arb(2)**76
    remainder = 1/((x-1)*x.log())
    squares = 1/x + 1/(332_192_807*x.sqrt())
    higher = 1/x**(arb(2)/3) + 2/(3*x)
    assert (remainder+squares+higher)*x.sqrt()*x.log() < arb("0.01")
    assert 99_999_999*arb(10).log()/2 > 10**8
    assert P_MAX*LOG2/2 < LOG_Z
    assert (arb(10**8)/(10**8-LOG2)).log() + arb("1e-7") < MARGIN
    assert (5_100_000*LOG2 + 30*LOG2) < 10**8-LOG2
    assert prod(prime_table(29)) > P_MAX
    assert 2/(1-(LOG2*(1/x.log()-1)).exp()) < 5
    assert 10*(arb(1).exp()-1) < 18
    mertens_error = ((5*x.log()+8)/16+2)/x.sqrt()
    assert (GAMMA+mertens_error).exp() < 2


def report(label, bits, loss, error, upper):
    assert 76 <= bits <= 5_100_000
    log_x = bits*LOG2
    missed = loss*(LOG_Z/log_x).log()
    ratio = (1/log_x + MARGIN + missed + error).exp()
    multiplier = GAMMA.exp()*log_x*ratio
    union = 13*multiplier/LOG_MIN
    assert multiplier < upper and union < arb("0.5")
    print(label, bits, "loss, error, ratio, C, 13C/log M_min",
          *(val.str(12) for val in (arb(loss), error, ratio, multiplier, union)))


def finite():
    p = 337_224_000
    for b in (76, 81, 84):
        for m in (2, 6, 60):
            error = SLOPE*m*p*arb(2*p*m).log()/((arb(2)**b).sqrt()*b*LOG2)
            report(f"m={m}", b, 0, error, 110)


def nine():
    bits = 376
    loss = arb(18)/4096
    conductor_log = arb(2*P_MAX).log() + 108*LOG2 + LOG_Z
    error = SLOPE*P_MAX*10*conductor_log/(2**80*bits*LOG2)
    report("nine", bits, loss, error, 497)


def arbitrary(k, upper):
    assert 16 <= k <= 20_000
    log_l = (k+60)*LOG2
    # L=2^(k+60), Y=L^32. At most Y L^63 intersections and Y 2^k guards.
    bits = 254*(k+60)+160
    assert arb(2*P_MAX).log()+127*log_l+LOG_Z < 500_000_000
    harmonic = (2*log_l).log()+1
    volume = 2*arb(1).exp()*log_l
    large_d = 2*arb(-14).exp()
    truncation = 2*volume*harmonic**64/factorial(64)
    guards = 4*volume/2**60
    loss = large_d+truncation+guards
    assert loss < arb("0.00000167")
    error = SLOPE*2*P_MAX*500_000_000/(2**80*bits*LOG2)
    report(f"support<=2^{k}", bits, loss, error, upper)


def budget():
    path = Path(__file__).resolve().parents[2]/"broad-screen/cuda/summary.json"
    summary = json.loads(path.read_text())
    trial = min(summary["trials"], key=lambda row: row["checked_ms"])
    seconds = trial["checked_ms"]*trial["exponent"]/1000
    assert abs(86400*summary["days"]-seconds) < 1e-7
    tests = ceil(log(0.5)/log1p(-1/2_231_746.1413538274))
    year = 365*86400
    assert tests == summary["equal_odds_tests_for_half"]
    assert int(year/seconds) == 13
    print("tests, T4 years, seconds per input before/after two passes",
          tests, tests*seconds/year, year/tests, (year-2*seconds)/tests)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for verification")
    local_checks()
    constants()
    finite()
    nine()
    for k, upper in ((16, 25_000), (84, 46_000), (256, 100_000),
                     (1024, 341_000), (20_000, 6_300_000)):
        arbitrary(k, upper)
    budget()
