"""Check the 17-field ternary lift and its cost against the binary GFN schedule."""

from collections import Counter
from decimal import Decimal, localcontext
from fractions import Fraction
from itertools import product
from math import gcd, log2, prod
from random import Random

from flint import arb, ctx, fmpz

from gfn_discovery_parity_check import N, RATIO
from gfn_discovery_parity_grid import LOW, PRIMES, VARIABLE
from gfn_discovery_resident_price import WINDOWS, baseline, blocks
from gfn_discovery_trits import HEIGHT, L, convolve, encode, first, second
from gfn_discovery_trits_check import apply_h, auxiliary
from gfn_dither import center, dot, nearest, shift, square, value


RIGHT = PRIMES[:6]
T = prod(RIGHT)
COFACTORS = [T//q for q in RIGHT]
FIXED = VARIABLE[:11]
DRAW = 8192


def guards():
    assert N == 2**21 and len(set(PRIMES)) == 64
    assert all(fmpz(q).is_prime() and (q-1) % (N//4) == 0 for q in PRIMES)
    assert sorted(PRIMES, reverse=True) == list(PRIMES)
    with ctx.workprec(384):
        upper = int((arb(2)**(arb(HEIGHT)/N)).ceil().unique_fmpz())
        assert N*arb(upper-1).log() < HEIGHT*arb(2).log() < N*arb(upper).log()
        energy = arb(1)/200-arb(1)/DRAW**2
        risk = (N+683)*(16*N*(-arb(4)*6400**2/N).exp()+(-2*N*energy**2).exp())
        assert risk < arb("1e-20")
        print("Radix cap and span risk", upper, risk.str(12))

    # The half-base digit vector attains this regardless of the field split.
    extreme = Fraction(N**2*LOW**3, 16*max(PRIMES)**17)
    perturbation = Fraction(11*(upper+1), 2*T)
    assert extreme-perturbation > Fraction(3, 2)
    print("Minimum all-half |c|/Q", float(extreme))

    mass = sum(q//2 for q in RIGHT)
    small, large = Fraction(T, upper), Fraction(9*T, LOW)
    approximation = 1+Fraction(mass, 2*L)+Fraction(mass, 2*L**2)
    top = 3*large+approximation
    lift_error = approximation/small+top/(2*L**2)
    rounding = Fraction(mass, 2*L**2)+Fraction(3, 2*L)+large/(LOW-1)
    assert top < 2**31 and top*(L**2/small+1) < 2**63
    assert (mass//2+L)*L < 2**63 and (top+mass+4)*L < 2**63
    assert rounding < Fraction(1, 2*DRAW)
    print("Lift and inverse-coordinate errors", float(lift_error), float(rounding))

    # Original five factors times T are at least RATIO * B^2 on the grid.
    fixed = Fraction(T*prod(FIXED), upper**3)
    rotations = Fraction(RATIO*prod(FIXED[5:]), upper)
    cube = (1+Fraction(1, LOW))**3 * Fraction(6656*255*N, 980)
    for label, ratio in (("fixed", fixed), ("rotations", rotations)):
        limit = cube/ratio+perturbation
        assert limit+lift_error < Fraction(1, 2)
        assert 3*(large+1)+large*limit+2 < 2**31
        print(label, "Q/B³ floor, d/T ceiling, lift margin",
              float(ratio), float(limit), float(Fraction(1, 2)-limit-lift_error))
    return upper


def absorb(words, correction, expected):
    """Move the correction into distinct terms of the opposite sign."""
    adjusted = list(words)
    for i, q in enumerate(RIGHT):
        if adjusted[i]*correction < 0:
            direction = 1 if correction > 0 else -1
            adjusted[i] += direction*q
            correction -= direction
        assert abs(adjusted[i]) < q
    assert correction == 0 and dot(adjusted, COFACTORS) == expected


def step(x, base, modulus, fields, s, multiplier, rng, counts):
    cube = convolve(square(x), x)
    k = auxiliary(cube, base, modulus, fields, s)
    numerator = [c-r for c, r in zip(cube, apply_h(k, base), strict=True)]
    scale = multiplier*T
    weights = [nearest(scale*L**2, base*q) for q in RIGHT]
    high = [nearest(w, L) for w in weights]
    low = [center(w, L) for w in weights]
    reciprocal = nearest(L**2*base, scale)
    whole = nearest(scale, base)
    fraction = nearest((scale-base*whole)*L, base)
    inverses = [pow(s*t, -1, q) for t, q in zip(COFACTORS, RIGHT, strict=True)]
    carries, rows = [], []
    for z in numerator:
        v = [center(z*u, q) for u, q in zip(inverses, RIGHT, strict=True)]
        a = dot(v, high)
        level = -nearest((a//L)*reciprocal, L**2)
        d = dot(v, COFACTORS)+level*T
        assert s*d == z and abs(level) <= 3
        draw = (2*rng.randrange(DRAW)+1)*(L**2//(2*DRAW))
        h = level*whole+(a+(dot(v, low)+draw)//L+level*fraction)//L
        rows.append((v, level, d))
        carries.append(h)

    out = []
    for (v, level, d), h, prev in zip(rows, carries, shift(carries), strict=True):
        delta = prev-base*h
        e = multiplier*d+delta
        assert abs(e) <= base
        w = [center(multiplier*r+delta*pow(t, -1, q), q)
             for r, t, q in zip(v, COFACTORS, RIGHT, strict=True)]
        correction = center(multiplier*(sum(v)+level)+delta-sum(w), 8)
        assert abs(correction) <= 3 and dot(w, COFACTORS)+correction*T == e
        absorb(w, correction, e)
        counts["coefficients"] += 1
        counts["nonzero corrections"] += int(correction != 0)
        out.append(e)
    assert value(out, base)*s % modulus == multiplier*pow(value(x, base), 3, modulus) % modulus
    counts["updates"] += 1
    return out


def replay(upper):
    largest = max(PRIMES)
    assert largest+largest//2 < 2**31
    assert 6*largest*(largest//2) < 2**63
    for level in range(-3, 4):
        direction = -1 if level > 0 else 1
        row = [direction*(q//2) if i < 2*abs(level) else 0
               for i, q in enumerate(RIGHT)]
        expected = dot(row, COFACTORS)+level*T
        assert abs(expected) <= LOW
        absorb(row, level, expected)
    rng = Random(20261222701)
    counts = Counter()
    for plan in (first(), second()):
        base = plan.radix
        factors = tuple(q for q in VARIABLE if base % q == 0)
        assert len(factors) == 5 and prod(factors) == plan.s and base <= upper
        rotations = factors+tuple(q for q in VARIABLE if q not in factors)[:6]
        for fields, n in product((FIXED, rotations), (2, 8, 32)):
            s, modulus = prod(fields), base**n+1
            assert gcd(modulus, s*T) == 1 and len(set(fields)) == 11
            residue = rng.randrange(1, modulus)
            for block in ((0, 1, 2), (2, 1, 0)):
                x = encode(residue, base, n)
                for trit in block:
                    x = step(x, base, modulus, fields, s, 3**trit, rng, counts)
                    residue = pow(residue, 3, modulus)*3**trit % modulus
                reset = pow(s, (3**len(block)-1)//2, modulus)
                stored = value(x, base)
                assert stored*reset % modulus == residue
                assert stored*(reset+1) % modulus != residue
                counts["reset faults"] += 1
    print("Short rings", dict(counts))


def carry_cost(wide, fee, exit_columns):
    # Two reductions per T field, one per output, one low product.
    carry = 2*(6+6+17)+1+(6+2)*wide
    for rows, columns in ((6, 11), (2, 6), (11, exit_columns), (6, 3)):
        pair = min(2*rows*wide, (rows+1)*wide+2*rows*fee)
        carry += (columns//2)*pair+(columns%2)*rows*wide
    return carry


def prices():
    for wide, fee in ((1, .5), (44/37, .5), (2, .5), (1, 0), (2, 0)):
        binary = 11*(504+512+83+72*wide)/16+36*11*fee
        binary += 47+min(108*wide, 71*wide+88*fee)
        budget = binary*log2(3)
        terminals = ((2, 4, 1), (4, 14, 2), (8, 52, 6))
        # Relax root restrictions so every field gets the cheapest terminal.
        costs = [((21-log2(size))*(3.5+2*fee)+4.5+(wide*raw+3*weights)/size, size)
                 for size, raw, weights in terminals]
        wing, width = min(costs)
        carry = carry_cost(wide, fee, 7)
        total = 17*wing+carry
        print("Wide, add, width, wings, carry, total, allowance, excess %",
              wide, fee, width, 17*wing, carry, total, budget, 100*(total/budget-1))
        fixed = sum(min(cost for cost, size in costs if (q-1) % (2*N//size) == 0)
                    for q in RIGHT)
        shorter = carry_cost(wide, fee, 6)
        assert abs(carry-shorter-11*wide) < 1e-9
        proposal = fixed+11*wing+shorter+17*3*fee/2
        print("Six terms, fixed-field premium, total, deficit, excess %",
              fixed-6*wing, proposal, proposal-budget, 100*(proposal/budget-1))
        if fee == .5:
            assert min(total, proposal) > budget


def campaign():
    with localcontext() as dec:
        dec.prec = 60
        case, bills = baseline(Decimal(1))
        assert (case.jobs, case.starts) == (1_591_069, 3_169_437)
        p = blocks.depth.GRID.PROBABILITY*blocks.depth.depth(WINDOWS)
        print("T4-years, reciprocal odds, gross", round(max(bills), 6),
              round(1/p, 6), round(1-(1-p)**case.jobs, 12))
        for rate in ("1", ".99975", ".99974", ".99", ".95"):
            score, grants = blocks.delivery(case.jobs, Decimal(rate), WINDOWS)
            assert grants == case.starts
            print("Yield and fixed-quota net", rate, round(score, 12))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable integer checks")
    campaign()
    prices()
    replay(guards())
