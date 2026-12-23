"""Primitive norm multiplicities versus a direct inert sieve at rank one."""

from decimal import Decimal, ROUND_CEILING, localcontext
from fractions import Fraction as F
from collections import Counter
from math import gcd, isqrt, prod
from pathlib import Path
from subprocess import check_output, run
from tempfile import TemporaryDirectory

from gfn_aligned_supply import prime_count, prime_flags
from gfn_theta_line_circle_discriminants import character, primes_through
from gfn_theta_line_lift_price import DAY, TARIFF, YEAR
from gfn_theta_line_linear import BITS, EXECUTION, FLOOR, rate


def inventory():
    with TemporaryDirectory() as directory:
        executable = Path(directory)/"prefix"
        source = Path(__file__).with_suffix(".c")
        run(["cc", "-O2", "-std=c11", "-Wall", "-Wextra", "-Werror",
             str(source), "-o", str(executable)], check=True)
        rows = check_output([str(executable)], text=True).splitlines()
    products = {}
    for line in rows[:-1]:
        key, exponent, lower, upper = line.split()
        products[key] = (int(exponent), int(lower, 16), int(upper, 16))
    counts = tuple(map(int, rows[-1].split()[1:]))
    return products, counts


def quotient(products, top, bottom):
    delta = products[top][0]-products[bottom][0]
    assert abs(delta) < 10
    return (F(2)**delta*F(products[top][1], products[bottom][2]),
            F(2)**delta*F(products[top][2], products[bottom][1]))


def tiny():
    for cutoff, shift, count in ((5, 3, 65), (13, 4, 79), (17, 5, 45)):
        primes = [p for p in primes_through(cutoff) if p >= 5]
        split = [p for p in primes if character(p) == 1]
        inert = [p for p in primes if character(p) == -1]
        factor = (1 << shift)*prod(split)
        start = next(w for w in (1, 5) if factor*w % 3 == 1)
        candidates = [1+factor*(start+6*i) for i in range(count)]
        bound = isqrt(candidates[-1])
        mu = [1]*(bound+1)
        for p in primes_through(bound):
            for k in range(p, bound+1, p):
                mu[k] = 0 if k % (p*p) == 0 else -mu[k]
        marks = set()
        for p in inert:
            first = -candidates[0]*pow(6*factor, -1, p) % p
            marks.update(range(first, count, p))
        results = Counter()
        for j, n in enumerate(candidates):
            passed = all(n % p for p in inert)
            assert passed == (j not in marks)
            prime = all(n % k for k in range(3, isqrt(n)+1, 2))
            common = ordinary = primitive = 0
            for y in range(1, isqrt(n//2)+1):
                x = isqrt(n+2*y*y)
                if x*x == n+2*y*y and x > 2*y:
                    ordinary += 1
                    common += gcd(x, y) > 1
            for r in range(1, isqrt(n)+1):
                if n % (r*r) or mu[r] == 0:
                    continue
                level = n//(r*r)
                ideals = sum(character(d) for d in range(1, isqrt(level)+1) if level % d == 0)
                if r == 1:
                    assert ideals == ordinary
                primitive += mu[r]*ideals
            assert primitive == ordinary-common
            assert passed or primitive == 0
            assert not prime or (passed and primitive == 1)
            results["direct"] += passed
            results["records"] += primitive
            results["primes"] += prime
            results["removed"] += common
            results["duplicates"] += primitive > 1
        minus = prod(F(p-1, p) for p in inert)
        split_factor = prod(F(p-1, p) for p in split)
        square = prod(F(p*p-1, p*p) for p in inert)
        combined = prod(1-F(character(p), p) for p in primes)
        assert split_factor*square/minus == combined and split_factor/minus != combined
        assert results["primes"] and results["removed"]
        print("Tiny cutoff, starts, direct and record populations", cutoff, count, dict(results))


def inert_tail(start, last):
    flags = bytearray([1])*(last-start)
    for p, is_prime in enumerate(prime_flags(isqrt(last))):
        if is_prime:
            j = -(start+1) % p
            flags[j::p] = bytes(len(range(j, len(flags), p)))
    values = [start+i+1 for i, flag in enumerate(flags) if flag and character(start+i+1) == -1]
    assert len(values) == 497 and values[-1] == last
    return values


def bounds():
    products, counts = inventory()
    original, split, inert, last, beyond, extra, reciprocal = counts
    z = beyond-1
    added = products["last_added"][1]
    last_inert = products["last_inert"][1]
    tail_primes = inert_tail(z, last_inert)
    assert original == 2_063_687
    assert prime_count(z) == split+inert+2
    assert prime_count(added) == split+inert+2+497
    assert prime_count(70_000_000) == split+inert+2+extra
    assert character(last) == character(beyond) == 1 and last < beyond
    sizes = {}
    for key, (shift, low, high) in products.items():
        assert low.bit_length() == high.bit_length()
        sizes[key] = shift+low.bit_length()
    assert sizes["split"] < sizes["base"] < sizes["beyond"]
    assert sizes["split"] <= 48_402_919 and sizes["inert"] < 48_500_000
    assert 332_192_808-26-112_000_000-sizes["split"]-4 > 171_700_000
    assert split+3-166_096_404 < -5_600_000
    assert 166_096_418+30-171_700_000 < -5_600_000
    assert sizes["inert"]+inert-171_700_000 < -5_600_000
    print("Prime counts, endpoints, extra", counts[:-1], added, last_inert)
    print("Bit lengths", {k: sizes[k] for k in ("base", "split", "inert", "beyond")})
    print("Inert marking slope", float(F(reciprocal, 2**60)), float(F(reciprocal+inert, 2**60)))
    error = F(1, 2**200)
    ell = sum(F(1, (2*k+1)*2**(k+1)) for k in range(100))
    assert sum(gcd(j, 2310) == 1 for j in range(2310)) == 480
    tail = 1-F(480, 2310*(z-2310))
    masses = []
    for side in (0, 1):
        def relative(key):
            return quotient(products, key+"_minus", key)[side]
        unit = relative("split")
        direct = relative("inert")
        inert_plus = quotient(products, "inert_plus", "inert")[side]
        ordinary = F(4, 3)*(ell+side*F(1, 2**100))*unit
        primitive = ordinary*direct*inert_plus*(tail if side == 0 else 1)
        delta = error if side else -error
        masses.append(dict(unit=unit, direct=direct+delta, ordinary=ordinary+delta,
                           primitive=primitive+delta, added=relative("added"),
                           n496=relative("n496"), n497=relative("n497"),
                           i496=relative("i496"), i497=relative("i497")))
    for side in (0, 1):
        masses[side]["ratio"] = masses[side]["primitive"]/masses[1-side]["direct"]
    for key in masses[0]:
        assert masses[0][key] <= masses[1][key]
        print(key, *(format(float(m[key]), ".13f") for m in masses))
    low, high = masses
    assert F(999, 1000) < low["ratio"] < high["ratio"] < 1
    assert high["n497"]+error < low["ratio"] < high["ratio"] < low["n496"]-error
    for size in (496, 497):
        exact = F(prod(p-1 for p in tail_primes[:size]), prod(tail_primes[:size]))
        assert low["i"+str(size)] <= exact <= high["i"+str(size)]
    assert high["i497"]+error < low["ratio"] < high["ratio"] < low["i496"]-error
    proposal = F(4, 3)*high["unit"]*F(707107, 1000000)*(1+F(1, 2**24))
    assert 2*707107**2 > 10**12 and low["primitive"]/proposal > F(827, 1000)
    print("Proposal and acceptance bounds", float(proposal), float(low["primitive"]/proposal))
    return masses


def decimal(q):
    return Decimal(q.numerator)/q.denominator


def threshold():
    failure = 1-F(FLOOR)-F(EXECUTION)-F(36, 25*(2**25-1))-F(1, 2**127)
    z = (1-failure)/(1+failure)
    lower = 2*sum(z**(2*j+1)/(2*j+1) for j in range(30))
    return lower, lower+2*z**61/(61*(1-z*z))


def prices(masses):
    with localcontext() as ctx:
        ctx.prec = 70
        proof = 2*TARIFF*(2*BITS-112_000_000)
        debit = EXECUTION+Decimal("1.2")**2/(2**25-1)+Decimal(2)**-127
        failure = 1-FLOOR-debit
        lower, upper = threshold()
        print("Proof tariff, retained failure", proof, failure)
        for density in (Decimal(1), Decimal(".99")):
            for name in ("direct", "ratio", "n496", "n497", "i496", "i497"):
                outcomes = []
                for side in (0, 1):
                    m = masses[side]
                    scale = m["added"]
                    if name != "direct":
                        scale *= m[name]
                    scale += (2*side-1)*F(1, 2**180)
                    p = rate(25, density)/decimal(scale)
                    need = failure.ln()/(1-p).ln()
                    t = int(need.to_integral_value(rounding=ROUND_CEILING))
                    assert (1-p)**(t-1) > failure+Decimal("1e-25")
                    assert (1-p)**t < failure-Decimal("1e-25")
                    exact = F(1781, 1000)*25*(1-1/(2*(25*F(69314, 100000))**2))
                    exact *= F(density)/(333192839*scale)
                    assert (t-1)*(exact+exact**2/(2*(1-exact))) < lower
                    assert t*(exact+exact**2/2) > upper
                    years = (75*DAY+(t+1)*proof)/YEAR
                    outcomes.append((t, round(years, 6)))
                cap = (max(x[0] for x in outcomes)*1000+823)//824
                assert 2*cap*9 > 128*700_000 and cap < 2**23
                assert outcomes[0] == outcomes[1]
                print("Price", density, name, outcomes[0], cap if name == "ratio" else "")
                if name == "direct":
                    direct = t
                if name == "ratio":
                    assert direct-t == 37
                    print("Saving %, speed, per proposal",
                          round(100*37*proof/(75*DAY+(direct+1)*proof), 9),
                          round((75*DAY+(direct+1)*proof)/(75*DAY+(t+1)*proof), 9),
                          round(37*proof/cap, 6))


if __name__ == "__main__":
    tiny()
    prices(bounds())
