"""Quadratic splitting, exact residue oracles and finite-supply model bounds."""

from collections import Counter
from fractions import Fraction
from math import gcd, isqrt, lcm, prod
from time import process_time

from flint import arb, ctx, fmpz


N = 13_886_960
B = 1 << 24
Y_BITS = 166_096_435
CENTRAL = Fraction(7153, 4000)
LABELS = (0, 8, 16, 32, 64, 128, 29, 232, 464)
ATTEMPTS = (12, 12, 8, 4, 3, 2, 3, 2, 2)
LOW_ATTEMPTS = (12, 12, 10, 4, 3, 3, 3, 2, 2)


def accepted(p, q):
    """q=0 denotes the principal genus, all other q are literal moduli."""
    if q == 0:
        return p % 8 in (1, 3)
    return p % q == 1


def split(x):
    minus_two = 1 if x % 8 in (1, 3) else -1
    return minus_two*pow(x, 14, 29) % 29 == 1


def reduced_forms():
    forms = []
    for a in range(1, isqrt(232//3)+1):
        for b in range(-a+1, a+1):
            c, rem = divmod(b*b+232, 4*a)
            if not rem and a <= c and (a != c or b >= 0):
                forms.append((a, b, c))
    assert forms == [(1, 0, 58), (2, 0, 29)]
    print("Reduced forms", forms)


def tiny_roots():
    """Exhaust the original rings, without first separating their primes."""
    for s in (1, 7, 13):
        n = 1+58*(4*s)**2
        totals = [0]*4
        for x in range(n):
            y = pow(x, 4, n)
            totals[0] += x*x % n == 29
            totals[1] += y == n-1
            totals[2] += y*y % n == n-1
            # Phi_232(x)=Phi_29(-x^4), and 29 is a unit.
            totals[3] += pow(-y, 29, n) == 1 and gcd(y+1, n) == 1
        primes = [int(p) for p, _ in fmpz(n).factor()]
        for q, degree, count in zip((0, 8, 16, 232), (2, 4, 8, 112), totals):
            expected = degree**len(primes) if all(accepted(p, q) for p in primes) else 0
            assert count == expected
        print("Tiny modulus, root counts", n, totals)


def exact_controls():
    passes = Counter()
    distinct = set()
    wheel = int(fmpz.primorial_ui(128))
    cases = proofs = 0
    for i in range(4096):
        s = 3073+6*i
        n = 1+58*(s << 16)**2
        if gcd(n, wheel) > 1:
            continue
        assert 29*s*s < 1 << 33 and n % lcm(232, 128) == 1
        factors = [(int(p), e) for p, e in fmpz(n).factor()]
        assert prod(p**e for p, e in factors) == n
        proven = pow(3, (n-1)//2, n) == n-1
        assert proven == bool(fmpz(n).is_prime())
        proofs += proven
        for p, _ in factors:
            distinct.add(p)
            assert fmpz(p).is_prime() and split(p) and pow(-58, (p-1)//2, p) == 1
            assert (pow(29, (p-1)//2, p) == 1) == accepted(p, 0)
        for q in LABELS:
            full = all(accepted(p, q) for p, _ in factors)
            small = all(accepted(p, q) for p, _ in factors if p*p <= n)
            assert full == small and (full or not proven)
            passes[q] += full
        if i == 0:
            assert len(factors) == 2 and all(p % 232 == 1 for p, _ in factors)
            print("Mod-232 composite", n, factors)
        cases += 1
        if cases == 256:
            break
    print("Last index, cases, distinct factors, primes", i, cases, len(distinct), proofs)
    print("Passes", [(q, passes[q]) for q in LABELS])


def toy_model():
    """Enumerate the shared unit choices and check conditional marginals."""
    labels = (1, 7, 13, 19, 31, 61, 67)
    full = (1 << len(labels))-1

    def law(primes):
        masks = Counter({full: 1})
        for p in primes:
            assert split(p)
            updated = Counter()
            for z in range(1, p):
                survive = sum(1 << j for j, s in enumerate(labels) if (1+58*(s*z)**2) % p)
                for mask, weight in masks.items():
                    updated[mask & survive] += weight
            masks = updated
        return masks

    visible, hidden = (31, 37), (59, 67)
    assert all(not accepted(p, 0) for p in visible) and all(accepted(p, 0) for p in hidden)
    observed, other = law(visible), law(hidden)
    base = Fraction(3, 8)*prod(Fraction(p-3, p-1) for p in visible+hidden)
    rates = set()
    for mask in observed:
        for j, s in enumerate(labels):
            alpha = base*prod(Fraction(p-1, p-3) for p in visible+hidden if s % p)
            posterior = base*prod(Fraction(p-1, p-3) for p in visible if s % p)
            rates.add(posterior)
            hits = sum(weight for h, weight in other.items() if h & mask & (1 << j))
            value = alpha*Fraction(hits, sum(other.values()))
            assert value == (posterior if mask & (1 << j) else 0)
    total = sum(observed.values())*sum(other.values())
    assert total == prod(p-1 for p in visible+hidden)
    print("Toy joint unit draws, visible masks, posteriors", total, len(observed), sorted(rates))


def posterior(q):
    modulus = lcm(232, q or 1)
    units = [x for x in range(1, modulus) if gcd(x, modulus) == 1]
    classes = [x for x in units if split(x)]
    good = [x for x in classes if accepted(x, q)]
    assert modulus <= 10_000 and 2*len(classes) == len(units)
    rho = arb(len(good))/len(classes)
    a = 33*arb(2).log()
    delta = arb(len(units))/840
    integral = (arb(Y_BITS)/33).log()-delta*(1/a+3/(2*a*a))
    prior = arb(CENTRAL.numerator)/CENTRAL.denominator/N
    lower = prior*((1-rho)*integral).exp()
    upper = (-rho*integral).exp()
    return len(good), len(classes), lower, upper


def guaranteed(floor, ceiling, attempts, mean):
    """All rational except one outward-rounded integer square root per chord."""
    bins = 1000
    eps = Fraction(24, 10**8)
    penalty = Fraction(221, 10**6)
    assert (Fraction(B, B-2)**2-1) < eps
    assert Fraction(4*12*11, B-1)+Fraction(2*66*12*2, B) < penalty
    answer = Fraction(1)
    for j in range(floor, ceiling):
        mu_low = CENTRAL*bins/(j+1)
        # At most one large prime divides a label parameter s.
        mu_high = CENTRAL*bins/j*Fraction(B, B-2)
        rate = Fraction(j, bins)*mean/CENTRAL*Fraction(B-2, B)
        best = Fraction(0)
        for h in range(1, attempts+1):
            second = mu_high+eps*mu_high**2+max((mu_low-h)**2, (mu_high-h)**2)
            root = Fraction(1+isqrt(int(second*10**18)), 10**9)
            assert root**2 > second
            mass = (mu_low+h-root)/(2*h)
            best = max(best, (1-(1-rate)**h)*mass-penalty)
        answer = min(answer, best)
    return (answer.numerator*1_000_000)//answer.denominator


def estimates():
    assert arb("1.02358e-7")*arb("1.4008726") > arb("1.78825")/N
    for q, r, low_r in zip(LABELS, ATTEMPTS, LOW_ATTEMPTS, strict=True):
        good, total, lower, upper = posterior(q)
        lo = int((lower*1000).floor().unique_fmpz())
        hi = int((upper*1000).ceil().unique_fmpz())
        print("Modulus, classes, rate range", q, (good, total), lower.str(12), upper.str(12))
        if q in (0, 8):
            cap = 1-(1-upper)**12+arb(4*12*11)/(2**33-1)
            assert cap < (arb("0.005353") if q == 0 else arb("0.226218"))
            print("Twelve-try upper, gain upper", cap.str(12), (upper*N/arb("1.78825")).str(12))
        else:
            central = guaranteed(lo, hi, r, CENTRAL)
            low = guaranteed(lo, hi, low_r, Fraction(3, 2))
            assert min(central, low) > 500_000
            print("Central and low attempts, lower bounds in ppm", r, central, low_r, low)
            print("Central selection seconds per label", (31_535_000-(r+1)*2_300_000)/N)


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 128
    start = process_time()
    reduced_forms()
    tiny_roots()
    exact_controls()
    toy_model()
    estimates()
    print("Total CPU", round(process_time()-start, 6))
