"""Relaxed odd-order witnesses and conditional matched prices on the Gaussian grid."""

from collections import Counter
from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext
from fractions import Fraction
from math import gcd, prod

from flint import arb, ctx, fmpz

from gfn_cell_budget import DEBIT, RECOVERY, YEAR, carry, tariff
from gfn_gaussian_norm import M, gaussian_power
from gfn_gaussian_scale import RATES, SCREEN, scale_candidates, target_angles
from gfn_gaussian_scale_screen import GATES, H, MAX_WIDTH

TAIL_STEPS = 65536
RESERVE = 20
ORDERS = 1 << 24
PANELS = (
    (1570382, "1", ".000036", ".500088250031", ("112353.622917", "125907.975915")),
    (1586320, ".99", ".000040", ".500088407582", ("113470.930130", "127163.444289")),
)


def parts(d, threshold):
    powers = {}
    for p, _ in fmpz(d).factor():
        p = int(p)
        if p == 2:
            continue
        t = p
        while t < threshold:
            t *= p
        powers[p] = t
    w = prod(powers.values())
    return powers, w, w//prod(powers)


def alternate_witness(n, t):
    for base in range(2, 101):
        alt = pow(base, (n-1)//t, n)
        if pow(alt, t, n) == 1 and gcd(alt-1, n) == 1:
            return base
    raise AssertionError("unresolved small label")


def check_candidate(n, powers, w, counts):
    prime = bool(fmpz(n).is_prime())
    counts["labels"] += 1
    counts["prime"] += prime
    y = pow(3, (n-1)//(2*w), n)
    euler = pow(y, w, n)
    assert euler == pow(3, (n-1)//2, n)
    if euler != n-1:
        assert not prime
        return
    ordinary = False
    fallback = False
    for p, t in powers.items():
        ordinary |= gcd(pow(3, (n-1)//p, n)-1, n) > 1
        v = pow(y, w//t, n)
        assert v*v % n == pow(3, (n-1)//t, n)
        assert gcd(v+1, n) == gcd(v*v-1, n)
        if gcd(v+1, n) != 1:
            fallback = True
            alternate_witness(n, t)
        if prime:
            # Raising to the odd power t retains the minus-one test but
            # destroys this p-witness, even when the original one succeeded.
            forced = pow(y, t, n)
            assert pow(forced, w, n) == n-1
            assert pow(forced, w//t, n) == n-1
            alternate_witness(n, t)
            counts["forced"] += 1
    assert prime
    counts["ordinary inconclusive"] += ordinary
    counts["relaxed inconclusive"] += fallback


def small():
    counts = Counter()
    seen = set()
    m = 8
    for a in range(18, 23):
        for b in range(1, a):
            g = a*a+b*b
            if g % 2 == 0 or gcd(a, b) != 1 or any(e > 1 for _, e in fmpz(g).factor()):
                continue
            _, imag = gaussian_power(a, b, m)
            for d in (5, 7, 25, 35):
                powers, w, r = parts(d, 25)
                h = 1
                while (1 << (h*m//2))*d**m <= 4*r**3*g**m:
                    h += 1
                f = (1 << (h*m//2))*d**m
                assert f % w == 0 and f//r > (1+r*g**(m//2))**2
                for sign in (-1, 1):
                    n = f*f*g**m+2*sign*f*imag+1
                    seen.add(n)
                    check_candidate(n, powers, w, counts)
    print("Fresh unique and counters", len(seen), dict(counts))
    pilot = Counter()
    _, imag = gaussian_power(2, 1, m)
    powers, w, r = parts(5, 25)
    f = (1 << 12)*5**m
    assert f > 4*r**3*5**m
    check_candidate(f*f*5**m-2*f*imag+1, powers, w, pilot)
    print("Pilot", dict(pilot))
    assert pilot["prime"] == pilot["ordinary inconclusive"] == 1
    # Independent holdout at the relaxed threshold still needs a fallback.
    missed = Counter()
    _, imag = gaussian_power(3, 2, m)
    f = (1 << 28)*5**m
    assert f > 4*r**3*13**m
    n = f*f*13**m+2*f*imag+1
    assert n == 8969054128736001058970533888000000001
    assert pow(3, (n-1)//50, n) == n-1
    check_candidate(n, powers, w, missed)
    assert missed["prime"] == missed["relaxed inconclusive"] == 1
    assert gcd(pow(2, (n-1)//25, n)-1, n) == 1
    print("Independent relaxed witness miss", dict(missed))


def target():
    angles = target_angles()
    scales = scale_candidates(angles, H)[113]
    records = []
    for d in scales:
        powers, w, r = parts(d, ORDERS)
        # Checking d^11 suffices since all prime exponents in W are at most 11.
        assert d**11 % w == 0 and len(powers) <= 6 and w < 1 << 166 and r < 1 << 144
        tails = [w]+[w//t for t in powers.values()]
        ops = sum(z.bit_length()+z.bit_count()-2 for z in tails)
        risk = sum(Fraction(1, t) for t in powers.values())
        records.append((len(powers), w.bit_length(), r.bit_length(), ops, risk))
    maximum = tuple(map(max, zip(*records, strict=True)))
    assert maximum[3] < TAIL_STEPS and maximum[4] <= Fraction(6, ORDERS)
    margin = arb(M)/2*(arb((scales[0]**2) << H)/angles[0][0]**2).log()/arb(2).log()
    assert margin > 2+3*maximum[2]
    print("Max odd factors, W bits, R bits, binary tail products, risk, log margin",
          *maximum[:4], float(maximum[4]), float(margin))
    assert (MAX_WIDTH+TAIL_STEPS+carry.SPAN-1)//carry.SPAN <= RECOVERY.INTERVALS == 318


def probability(n, density, supply, reference):
    depth = 83+(arb(5)/4).log()/arb(2).log()
    p = arb.const_euler().exp()*depth*arb(density)/MAX_WIDTH
    p_floor = D(int((p*10**24).floor().unique_fmpz()))/D(10**24)
    gross = 1-(1-p_floor)**n
    retry = RECOVERY.capacities(n, RECOVERY.MASS)[0]+5000
    fail = RECOVERY.pressure(n, RECOVERY.MASS, (retry, retry), D(1))[0]
    replacement = D(17)/((5 << 57)-1)
    debit = DEBIT+D(supply)+D(6)/ORDERS+replacement
    net = gross*(1-fail)-debit
    needed = 1-((1-(D(reference)+debit)/(1-fail)).ln()/n).exp()
    print("Jobs, retries, incident, gross, net, margin, relative density needed",
          n, retry, *(round(v, 15) for v in
                      (fail, gross, net, net-D(reference), needed/p_floor)))
    assert fail < D(".000032")
    return retry, net


def compare():
    with redirect_stdout(None):
        fees = carry.prices()
        bill = tariff(4, fees)
    print("Overhead, retry base seconds, fixed years, residual risk",
          bill.overhead, bill.retry, bill.fixed/YEAR, DEBIT)
    assert abs(SCREEN*13246-D("1953.673723792")) < D("1e-20")
    for n, density, supply, reference, baseline in PANELS:
        starts, net = probability(n, density, supply, reference)
        for terms, old in zip(RATES, baseline, strict=True):
            mixed, plain = (D(v)/1000 for v in terms[2:])
            target = D(old)
            suffix = H*M//2
            main = n*((MAX_WIDTH+TAIL_STEPS-suffix)*mixed+suffix*plain+bill.overhead)/YEAR
            retries = starts*(bill.retry+D("1.05")*carry.SPAN*mixed)/YEAR
            screen = GATES*SCREEN
            full_steps = 3*RESERVE*(MAX_WIDTH+TAIL_STEPS)
            alternate = full_steps*mixed+RESERVE*bill.overhead
            assert alternate > RESERVE*carry.window_price(fees[-1])
            reserve = alternate/YEAR
            fixed = (bill.fixed+3*86400)/YEAR
            total = main+retries+screen+reserve+fixed
            margin = target-total
            mixed_steps = n*(MAX_WIDTH+TAIL_STEPS-suffix)+D("1.05")*starts*carry.SPAN+full_steps
            mixed_years = mixed_steps*mixed/YEAR
            stressed = total+D(".005")*mixed_years
            print("Density, main, retries, screen, reserve, fixed, total", density,
                  *(round(v, 6) for v in (main, retries, screen, reserve, fixed, total)))
            print("Meets odds, margin years, saving %, speedup, mixed or screen margin %, stresses",
                  net >= D(reference), *(round(v, 8) for v in
                  (margin, 100*margin/target, target/total, 100*margin/mixed_years,
                   100*margin/screen, stressed, total+screen/4)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable witness checks")
    with ctx.workprec(160), localcontext() as decimal_ctx:
        decimal_ctx.prec = 60
        small()
        target()
        compare()
