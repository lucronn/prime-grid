"""Exact low/high rank checks for cyclic masks of the signed-gap panel."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from math import gcd, prod

from flint import arb, ctx, fmpz

from prime_norm_prefix_rank import crt
from prime_norm_window_chirp import binary_rank
from prime_norm_window_gap import D_EXP, G_EXP, H, J_EXP, SLOTS, T_EXP
from primitive import divide, phi, rotate
from quadratic_line_radius_strip_ternary_line import positive, trial


# Nonzero offsets in (1+E^(J/9))(1+E^(J/3)+E^(2J/3)).
GUARDS = {1: 7, 3: 11, 4: 19, 6: 23, 7: 31}
GUARD_PRODUCT = prod(p*p for p in GUARDS.values())
AUX_BITS = 55_365_220


def physical():
    ctx.prec = 160
    log2 = arb(2).log()
    log3 = arb(3).log()/log2
    low, high = T_EXP*log3, J_EXP*log3
    guard_bits = arb(GUARD_PRODUCT).log()/log2
    assert all(trial(p) and p % 4 == 3 and h % p for h, p in GUARDS.items())
    assert guard_bits < 40
    assert G_EXP == D_EXP+T_EXP+J_EXP
    assert G_EXP*log3+4 < H
    assert 3*AUX_BITS+3 < G_EXP*log3
    # A prime p = 3 mod 4 exists at this scale by the two-endpoint GRH bound.
    # The main term is at least 2^A/(2(A+1)ln 2), error below 2^((A+1)/2+30).
    assert 2*(AUX_BITS+1)*log2 < 2**27
    assert AUX_BITS-27 > F(AUX_BITS+1, 2)+30
    # After dividing by p^2, the progression still lies below X/p^2.
    assert D_EXP*log3+3+guard_bits < G_EXP*log3-2*(AUX_BITS+1)
    bound = guard_bits+2*(AUX_BITS+1)
    assert low-bound > 20 and high-bound > 23
    # The normalized error unit is K/(R p^2), with K=TJ and R=guard product.
    margin = low+high-H//2-(AUX_BITS+1)-guard_bits-30
    assert margin > 149
    lower = 2/(3*H*log2)-arb(2)**-149
    rank_ratio = lower*9/(2*(1+arb(2)**-20)**2)
    assert rank_ratio > arb(2)**-27
    assert 3**17 < SLOTS < 3**18 and 2*3**17 < SLOTS <= 8*3**16
    print("guard product, bits, error margin, rank/p, rank exponent",
          GUARD_PRODUCT, float(guard_bits), float(margin), float(rank_ratio), AUX_BITS-27)


def small_diagonals():
    """Count every prime quotient and check a full crossed matrix by positive norms."""
    for d, t, size, p, extra in [(9, 243, 729, 7, 1), (9, 243, 729, 5, 1),
                                 (9, 729, 2187, 13, 5)]:
        base, jump = 8*d*t*size+1+4*d, 8*d
        groups = defaultdict(dict)
        start = -base*pow(jump, -1, p*p) % (p*p)
        count = 0
        for k in range(start, t*size, p*p):
            label = base+jump*k
            if extra == 5 and (label//p) % 5 not in (2, 3):
                continue
            if trial(label//(p*p)):
                x, r = divmod(k, t)
                groups[r % p, r % extra, x % extra].setdefault(r % (p*p), (r, x))
                count += 1
        sites = list(max(groups.values(), key=len).values())
        assert len(sites) >= 5
        for i, (r, _) in enumerate(sites):
            for j, (_, x) in enumerate(sites):
                label = base+jump*(r+t*x)
                assert positive(label, 4) % 2 == (i == j)
                assert label % p == 0 and (label % (p*p) == 0) == (i == j)
                if extra == 5:
                    assert (label//p) % 5 in (2, 3)
        print("small p, extra guard, eligible, rank", p, extra, count, len(sites))
    # p = 13 permits a crossed mark without the extra nonsquare guard.
    base = 8*9*243*729+37
    for r, x in ((129, 53), (64, 248)):
        label = base+72*(r+243*x)
        assert label % 169 == 0 and trial(label//169) and positive(label, 4) % 2
    crossing = base+72*(129+243*248)
    assert crossing == 13*1147**2 and positive(crossing, 4) % 2
    print("unguarded marked crossing", crossing)


def guarded_diagonal():
    """Simultaneously force every shifted cross to have a specified inert divisor."""
    d, t, size, p = 3**41, 3**33, 3**43, 43
    y = 8*d*t*size
    base, jump = y+1+4*d, 8*d
    moduli = [p*p]+[ell*ell for ell in GUARDS.values()]
    modulus = prod(moduli)
    values = [0]+[ell-h*(y//9) for h, ell in GUARDS.items()]
    target = crt(values, moduli)
    assert modulus < min(t, size) and 4*y < d**3
    # One row class modulo pR, one representative for each lift modulo p²R.
    index = (target-base)*pow(jump, -1, modulus) % modulus
    sites = []
    attempts = 0
    for lift in range(p):
        r = lift*p*GUARD_PRODUCT
        first = (index-r)*pow(t, -1, modulus) % modulus
        for x in range(first, 2*size//9, modulus):
            label = base+jump*(r+t*x)
            quotient, rem = divmod(label, p*p)
            assert not rem and quotient % 8 == 5 and quotient > p
            attempts += 1
            if fmpz(quotient).is_prime():
                sites.append((r, x))
                break
        else:
            raise AssertionError("no prime quotient in the test lift")
    checks = 0
    for i, (r, _) in enumerate(sites):
        for j, (_, x) in enumerate(sites):
            label = base+jump*(r+t*x)
            assert label % p == 0 and (label % (p*p) == 0) == (i == j)
            for h, ell in GUARDS.items():
                shifted = base+jump*(r+t*((x+h*(size//9)) % size))
                assert shifted == label+h*(y//9) and shifted % (ell*ell) == ell
                checks += 1
    print("guarded minor, quotient trials, base entries, shifted entries",
          len(sites), attempts, len(sites)**2, checks)


def mask_controls():
    """Exhaust all 8-bit masks, including where the top primitive component vanishes."""
    stats = Counter()
    slots = 8
    for size in (9, 27):
        t, d = 27, 3
        base = 8*t*d*size+1+4*d
        rows = [sum((positive(base+8*d*(r+t*x), 4) % 2) << x for x in range(size))
                for r in range(t)]
        # Forward shift of the address acts by right rotation of the packed bits.
        top = 1 | (1 << (size//3))
        second = 1 | sum(1 << (h*(size//9)) for h in GUARDS)
        projections = (top, second)
        ranks = []
        for projection in projections:
            values = []
            for row in rows:
                answer = 0
                for shift in range(size):
                    if projection >> shift & 1:
                        answer ^= rotate(row, -shift, size)
                values.append(answer)
            ranks.append(binary_rank(values))
        assert all(ranks)
        for slope in range(size):
            period = size//gcd(slope, size)
            shifts = [[rotate(row, -slope*u, size) for row in rows] for u in range(slots)]
            filtered = [0]*t
            polynomial = 0
            # Gray order changes just one summand per update.
            for index in range(1, 1 << slots):
                bit = (index & -index).bit_length()-1
                mask = index ^ (index >> 1)
                polynomial ^= 1 << ((slope*bit) % size)
                filtered = [x ^ y for x, y in zip(filtered, shifts[bit])]
                if period < slots:
                    if mask == (1 | (1 << period)):
                        assert not polynomial and not any(filtered)
                        stats["repeated cancellations"] += 1
                    continue
                usable = [bool(divide(mask, phi(order))[1]) for order in (period, period//3)]
                assert any(usable)
                if mask == (1 << slots)-1:
                    assert usable[0]
                    stats["full XOR"] += 1
                a, b = (1 << size)+1, polynomial
                while b:
                    a, b = b, divide(a, b)[1]
                actual_rank = binary_rank(filtered)
                for good, projection, rank in zip(usable, projections, ranks):
                    assert good == (divide(projection, a)[1] == 0)
                    if good:
                        assert actual_rank >= rank
                        stats["recoverable projections"] += 1
                stats["only second"] += not usable[0]
                stats["masks"] += 1
        print("period and projection ranks", size, ranks)
    assert stats["only second"] and stats["repeated cancellations"]
    print("cyclic masks", dict(stats))


if __name__ == "__main__":
    physical()
    small_diagonals()
    guarded_diagonal()
    mask_controls()
