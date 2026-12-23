"""Exact inert guards and a clipped pair word on a translated TF25 rectangle."""

from collections import Counter
from fractions import Fraction as F
from functools import reduce
from math import floor, isqrt, prod
from operator import xor

from flint import fmpz

from prime_moment_row import monomial
from prime_norm_half_jump import positive
from prime_norm_half_lottery import K_BITS, L, PAIR
from prime_norm_half_lottery_slope import MODULUS, SEED
from prime_norm_half_lottery_window import WIDTH, advance, projected_floor, quotient, window
from prime_norm_prefix import H
from primitive import divide, multiply


ROWS = WIDTH//2
PERIOD = 2**23-1
DEPTH = H-30


def times(a, b):
    return divide(multiply(a, b), MODULUS)[1]


def power(j):
    return monomial(j % PERIOD, MODULUS)


def full_guards():
    """Assign one complete square residue at a time. Prefer the first equal score."""
    guards = set(range(2, 65))
    assignments = {}
    for p in range(5, 1000, 6):
        if not fmpz(p).is_prime():
            continue
        best = set()
        for h in sorted({j % p for j in guards}):
            if h < 2 or (p == 5 and h != 3):
                continue
            group = {j for j in guards if j % p == h}
            for a in range(p):
                hits = {j for j in group if j % p**2 != h+a*p}
                if len(hits) > len(best):
                    best = hits
                    root = h+a*p
                if len(hits) == len(group):
                    break
        if best:
            assignments[p] = root
            guards -= best
        if not guards:
            break
    assert not guards
    # Check all core and guard valuations directly from the chosen residues.
    covered = Counter()
    for p, root in assignments.items():
        stride = 24*pow(2, DEPTH, p**2)
        start = -root*stride % p**2
        assert start % p and (start+stride) % p
        if p == 5:
            assert start % 5 == 2 and (start+stride) % 5 == 3
        for j in range(2, 65):
            value = (start+j*stride) % p**2
            covered[j] += bool(value and value % p == 0)
    assert min(covered.values()) >= 1 and len(covered) == 63
    factor = prod(assignments)
    loss = factor.bit_length()+factor.bit_length() % 2
    assert 2**(loss-2) < factor < 2**loss and loss < 1000
    assert 3*(117_521_799-loss)-H-24 > 60
    print("assignments", sorted(assignments.items()))
    print("primes, maximum, bits, dyadic loss", len(assignments), max(assignments),
          factor.bit_length(), loss)
    return loss


def physical():
    assert K_BITS == H//2+400 and 2*ROWS < 2**32
    high = F(1, 2**27)+F(3*11, 2**56)
    assert PERIOD == 47*178481 and all(fmpz(p).is_prime() for p in (47, 178481))
    assert monomial(PERIOD, MODULUS) == 1
    for cut, cap, seven in ((14, F(1, 2**17), 3), (30, F(".334"), 5)):
        depth = H-cut
        assert 24*pow(2, depth, 5) % 5 == 1
        assert 24*pow(2, depth, 7) % 7 == seven and (3+seven) % 7
        stride = 24*pow(2, depth, 121)
        start = (11-2*stride) % 121
        assert start % 11 and (start+stride) % 11 and (start+2*stride) % 121 == 11
        assert high*2**cut/24 < cap and 2*(1+cap) < 3
        assert high+64*F(24, 2**cut) < F(511, 512)
        inverse = pow(2, -depth, PERIOD)
        assert power(-inverse*pow(2, depth, PERIOD)) == power(-1)
        assert power(-inverse*PERIOD) == 1
    assert 24*pow(2, H-31, 5) % 5 not in (1, 4)
    assert 2**32 > 24*2**27
    margin = F(1, 2**40)
    assert 2**16*(1-margin)**2 > 221**2*F("1.334")*(1+margin)**2
    net, _, triple, _, _ = projected_floor(WIDTH, 64, guard=False)
    eta = 2*31**2*(1+F(1, 2**820))/(83_048_000*F(".69314"))**2
    core = net-WIDTH*(F(1, 2)-triple/3)*(eta-PAIR/L**2)
    protected = core-63*ROWS*(F(1, 2**48)+F(1, 2**400))
    assert core > F(".50019900") and protected > F(".50019812")
    print("old and exact probabilities", float(protected), float(core))


def compact():
    """Bounded numerator in the translation variable for 65 consecutive taps."""
    _, denominator = quotient(SEED, MODULUS)
    checks = failures = 0
    for rows in (1, 3, 68, 69, 70, 113, ROWS):
        # The physical check jumps directly to each endpoint by modular powering.
        first = window(SEED, MODULUS, 201)
        last = window(times(SEED, power(2*rows)), MODULUS, 201)
        if rows < ROWS:
            direct = window(SEED, MODULUS, 2*rows+201)
            assert direct >> (2*rows) == last
        else:
            tail = window(times(SEED, power(2*(rows-69))), MODULUS, 201)
        omitted = 0
        for t in range(65):
            pieces = []
            for word in (first, last):
                taps = sum(((word >> (t+2*j)) & 1) << j for j in range(69))
                pieces.append(multiply(taps, denominator) % 2**69)
            assert all(pieces)
            if rows < ROWS:
                expected = sum(((direct >> (t+2*j)) & 1) << j for j in range(rows))
                assert multiply(expected, denominator) == pieces[0] ^ (pieces[1] << rows)
                omitted += multiply(expected, denominator) != pieces[0]
            else:
                # Coefficients of the full polynomial near its trailing boundary.
                end = sum(((tail >> (t+2*j)) & 1) << j for j in range(69))
                assert multiply(end, denominator) >> 69 == pieces[1]
            checks += 1
        if rows < ROWS:
            assert omitted == 65
            failures += omitted
    print("compact masks, short endpoint failures", checks, failures)


def toy():
    gap = 2**16
    stride = 24*gap
    limit = 3*gap//2-1
    step = 96*5*121
    # Expand each clipped Euler factor separately.
    triangle = sum(1 << (j*(j+1)//2) for j in range(isqrt(2*limit)+1)
                   if j*(j+1)//2 <= limit)
    terms = [2*j*(3*j-1) for j in range(-isqrt(limit), isqrt(limit)+1)
             if 2*j*(3*j-1) <= limit]
    tape = reduce(xor, (triangle << t for t in terms), 0)
    assert tape.bit_length() <= 2*limit+1 < 3*gap
    counts = positive(24*(2*gap+gap//2)+7)
    root = -pow(gap, -1, PERIOD)
    stats = Counter()
    for lift in (11, 0):
        initial = next(n for n in range(31, step, 96)
                       if n % 5 == 3 and (n+2*stride) % 121 == lift)
        for a in range(3):
            for b in range(3):
                starts = [(initial-7)//24+(step//24)*(a+i*(2*b+1)) for i in range(3)]
                assert starts[-1]+gap <= limit
                registers = cyclic = twisted = 0
                actual = 0
                for i, e in enumerate(starts):
                    d = 2-i
                    bits = [(tape >> (e+j*gap)) & 1 for j in range(3)]
                    for j in range(2):
                        label = 24*(e+j*gap)+7
                        assert label % 5 in (2, 3) and label % 11 != 0
                        assert bits[j] == counts[label] % 2
                        registers = advance(registers, MODULUS) ^ bits[j]
                        stats["core bits"] += 1
                    guard = 24*(e+2*gap)+7
                    assert guard % 121 == lift
                    if lift:
                        assert counts[guard] == bits[2] == 0
                    else:
                        stats["bad lift spills"] += bits[2]
                    for j, flag in enumerate(bits):
                        if not flag:
                            continue
                        cyclic ^= power(2*d+1-j)
                        exponent = e+j*gap+starts[-1]-e
                        twisted ^= power(2*d+1+root*(exponent-starts[-1]))
                        for k in range(64):
                            t = 1+k-j
                            if t >= 0:
                                word = times(SEED, power(2*d+t))
                                actual ^= (word >> 68) << k
                assert twisted == cyclic
                wanted = window(times(registers, SEED), MODULUS, 64)
                if lift:
                    assert registers == cyclic and actual == wanted
                    stats["exact outputs"] += 64
                else:
                    stats["wrong words"] += actual != wanted
    assert stats["bad lift spills"] and stats["wrong words"]
    print("toy", dict(stats))


def costs(loss):
    rate = F(".0066899224")
    # Same per-mask recurrence allowance as the translated-start comparison.
    masks = WIDTH+ROWS+69
    for name, debit, visits in (
        ("two primes", 0, 65*ROWS),
        ("full exact", loss, 65*ROWS),
        ("clipped distinct", 0, 3*ROWS),
        ("clipped scalar", 0, 191*ROWS),
        ("core only", 0, WIDTH),
    ):
        squares = 546_863_877+debit
        linear = 761_534_917+2*debit
        remaining = (365-75)*86_400-10_800-2*squares*rate-F(masks+visits, 1000)
        print(name, "squares, linear, visits, seconds", squares, linear, visits,
              floor(remaining-80-F(2*linear, 1000)), floor(remaining-16))


if __name__ == "__main__":
    physical()
    penalty = full_guards()
    compact()
    toy()
    costs(penalty)
