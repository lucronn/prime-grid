"""Modeled limits on higher-residue rankings of C=4z^4 at a common 85-bit cut."""

from collections import Counter
from math import gcd

from flint import arb, ctx
import numpy as np

from gfn_family_four_profile import SCALE, table
from gfn_lift_profile import kernel
from structure import primes_through


N = 1 << 21
D = 4*N
X = 1 << 85
MIN_HEIGHT = 332_192_806
MAX_HEIGHT = 333_192_839
POOL = 4_093_353
QUOTA = 1_500_000


def local(powers):
    """Compare every coset's strike frequency with a count of two field equations."""
    checks = Counter()
    for n in powers:
        degree = 4*n
        for q in primes_through(1024)[1:]:
            roots = [r for r in range(1, q) if pow(r, degree, q) == q-1]
            strikes = [z for z in range(1, q) if pow(4*z**4, n, q) == q-1]
            if (q-1) % (2*degree):
                assert not roots and not strikes
                checks["empty"] += 1
                continue
            targets = []
            for r in roots:
                w = pow(r, degree//4, q)
                root_two = (w + pow(w, -1, q)) % q
                assert root_two**2 % q == 2
                targets.append(r*pow(root_two, -1, q) % q)
            assert len(targets) == degree and sorted(targets) == strikes
            for k in (1, 2, 3, 4, 5, 6, 7, 8, 9, 12, 30, 60, 120, 210, 420, 840):
                assert k % q
                size = (q-1)//gcd(k, q-1)
                symbols = [pow(y, size, q) for y in range(1, q)]
                counts = Counter(symbols[z-1] for z in strikes)
                without_twist = Counter(symbols[z-1] for z in roots)
                lifts = [pow(y, k, q) for y in range(1, q)]
                actual = Counter(t*y % q for t in targets for y in lifts)
                for z, symbol in enumerate(symbols, 1):
                    assert actual[z]*size == counts[symbol]*(q-1)
                    checks["units"] += 1
                    checks["wrong twist"] += counts[symbol] != without_twist[symbol]
                    checks["wrong multiplicity"] += counts[symbol] != actual[z]
                if max(counts.values()) < size:
                    masses = np.array([actual[z] for z in range(q)])
                    costs = np.rint(SCALE*np.log1p(-masses/(q-1))).astype(np.int64)
                    assert np.array_equal(costs, table(q, n, k))
                    checks["scores"] += 1
                checks["panels"] += 1
    assert min(checks.values()) > 0 and checks["wrong twist"] > 0
    print("Small powers, field and score controls", powers, dict(checks))


def error(k, shift):
    """Both signs of log-product error for the fixed physical height interval."""
    d = D*k
    log2 = arb(2).log()
    disc = d*arb(d).log()+(k-1)*159*N*log2
    x = arb(X)
    h = arb(1)/(1 << shift)
    zeros = d*kernel((disc/2+arb("1.5"))/d, h, sharp=False)

    def endpoint(start, log_lower):
        left = start*(-h).exp()
        budget = zeros/left.sqrt()+d/(left-1)+h/2
        return budget/(log_lower-h)

    # At the remote edge use 2^256 in the decaying terms only.
    near = endpoint(x, x.log())
    far = endpoint(arb(2)**256, 160_000_000*log2)
    powers = d*(2/x+1/(D*x.sqrt())+3/x.root(3)**2)
    nonlinear = d/x+arb(d)**2/(2*(x-1-d))
    return near+far+powers+nonlinear


def spreads(k):
    err, shift = min((error(k, j), j) for j in range(3, 14))
    ratio = arb(MAX_HEIGHT)/MIN_HEIGHT*(2*err).exp()
    fraction = arb(QUOTA)/POOL
    retained = ratio/(1+fraction*(ratio-1))
    return ratio, retained, err, shift


def selection():
    for k in (2, 60, 120, 210, 420, 840, 1260, 2520, 10000):
        ratio, retained, err, shift = spreads(k)
        print("k, ramp exponent, log ppm, pair and selection premiums %", k, shift,
              *(round(float(x), 9) for x in (10**6*err, 100*(ratio-1), 100*(retained-1))))
    assert spreads(120)[0] < arb("1.005") and spreads(840)[1] < arb("1.01")
    for index in (0, 1):
        for target in (arb("1.01"), arb(100)/99):
            low, high = 1, 10000
            while high-low > 1:
                mid = (low+high)//2
                if spreads(mid)[index] < target:
                    low = mid
                else:
                    high = mid
            left, right = spreads(low)[index], spreads(high)[index]
            assert left < target < right
            print("Pair/selection, target, last below, first above", index, float(target),
                  low, float(left), high, float(right))


def huge_indices():
    """Use a later lower endpoint to cover all joint orders k through 2^(2^24)."""
    log2 = arb(2).log()
    b_max = 1 << 24
    max_bits = 130+2*b_max
    assert max_bits < MIN_HEIGHT//2
    # d / sqrt(Z) <= 2^-42. Bound the sharp prime sum divided by d log Z.
    lower = 130*log2
    assert (arb(23)+arb(159)/4)/130 < arb(".5")
    c = (1/(2*arb.pi())+2/lower)/2 + 1/lower
    e = 1/(8*arb.pi())+2/lower**2
    coef = c+e+2*(1+1/lower)*(c+e*(1+2/lower))
    error_max = coef*max_bits*log2/(1 << 42)
    assert error_max < arb(".000004")
    print("Maximum log-error bound ppm", (error_max*10**6).str(12))
    # Give the price of the fastest standard eligible step to all required steps.
    year = 31_557_600_000
    assert 18*332_192_594*5269 < 1000*year < 19*332_192_594*5269
    for b in (32, 256, 4096, 65536, 1 << 20, 1 << 21, 1 << 24):
        bits = 130+2*b
        probability = arb(2*bits)/MIN_HEIGHT*arb(".000004").exp()
        count = int((1/(2*probability)).ceil().unique_fmpz())
        assert (count-1)*probability < arb(".5") < count*probability
        print("log2 k cap, free through bits, probability ceiling, union jobs, 18-test sum",
              b, bits, probability.str(12), count, (18*probability).str(12))
        if b == 1 << 21:
            assert 18*probability < arb(".455")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks for the arithmetic bounds")
    with ctx.workprec(224):
        local((2, 4))
        selection()
        huge_indices()
        local((8, 16))
