"""A positive rectangle with a determinant correction for the exact prime bitmap."""

from collections import Counter
from decimal import Decimal, localcontext
from fractions import Fraction
from functools import cache
from itertools import islice
from math import gcd, isqrt, prod

from gfn_aligned_supply import prime_count, prime_flags
from gfn_theta_line_circle_auxiliary import compatible_pairs
from gfn_theta_line_circle_cofactor import N, Y, net
from gfn_theta_line_circle_discriminants import candidates, character, primes_through, progression
from gfn_theta_line_circle_unit import successors
from gfn_theta_line_linear import FLOOR, rate


def box(n, order):
    horizontal = isqrt(order**2*n)
    vertical = n//(horizontal+1)
    assert 0 < horizontal < n and 0 < vertical and vertical**2 < n
    assert horizontal*vertical < n < (horizontal+1)*(vertical+1)
    return horizontal, vertical


def opposite(n, u, v, horizontal, vertical):
    """Return the opposite primitive ray if its positive coordinates fit."""
    first = n*pow(v, -1, u) % u
    if first == 0:
        first = u
    lower = max(1, (n-u*vertical+v-1)//v)
    other = first+max(0, (lower-first+u-1)//u)*u
    height = (n-v*other)//u
    if other <= horizontal and height > 0:
        assert other != u and height <= vertical
        assert u*height+v*other == n
        return other, height
    return None


def contribution(n, u, v, horizontal, vertical):
    """Process one verified integer hit. A nonunit veto overrides every toggle."""
    if gcd(u, n) != 1:
        return None
    if gcd(u, v) != 1:
        return 0
    assert v > 0
    partner = opposite(n, u, v, horizontal, vertical)
    return int(partner is None or u < partner[0])


def direct(n, horizontal, vertical):
    ordinates = {v*v: v for v in range(vertical+1)}
    hits = set()
    for u in range(1, horizontal+1):
        residue = (2*u*u) % n
        if residue in ordinates:
            hits.add((u, ordinates[residue]))
    return hits


@cache
def admitted(d):
    odd = d//gcd(2, d)
    return (character(odd) == 1 and
            all(d % p for p in primes_through(d) if character(p) == -1))


def projected(n, order, horizontal, vertical):
    for delta in range(1, 2*order**2+1):
        if not admitted(delta):
            continue
        low = isqrt((delta*n-1)//2)+1
        high = min(horizontal, isqrt((delta*n+vertical*vertical)//2))
        for u in range(low, high+1):
            difference = 2*u*u-delta*n
            v = isqrt(difference)
            if v*v == difference:
                yield u, v


def root_representatives(n, hits):
    """Use congruence classes only in this independent small-case oracle."""
    roots = set()
    for u, v in hits:
        if gcd(u, n) == 1:
            r = v*pow(u, -1, n) % n
            assert (r*r-2) % n == 0
            roots.add(min(r, n-r))
    return roots


def check_box(n, order, roots, prime, proper_power, counts):
    horizontal, vertical = box(n, order)
    all_hits = direct(n, horizontal, vertical)
    hits = set(projected(n, order, horizontal, vertical))
    filtered = {(u, v) for u, v in all_hits if admitted((2*u*u-v*v)//n)}
    assert filtered == hits
    bits = {point: contribution(n, *point, horizontal, vertical) for point in hits}
    veto = None in bits.values()
    unit_roots = root_representatives(n, hits)
    for r in roots:
        on_line = [(u, v) for u, v in hits if (v-r*u) % n == 0 or (v+r*u) % n == 0]
        assert on_line
        if r not in unit_roots:
            counts["nonunit_only"] += 1
            assert veto and all(gcd(u, n) > 1 for u, v in on_line)
    winners = [p for p in hits if bits[p] == 1]
    pairs = 0
    for u, v in hits:
        if gcd(u, n) > 1 or gcd(u, v) > 1:
            continue
        partner = opposite(n, u, v, horizontal, vertical)
        literal = [(x, y) for x in range(1, horizontal+1)
                   if (n-x*v) % u == 0 and 1 <= (y := (n-x*v)//u) <= vertical]
        assert literal == ([] if partner is None else [partner])
        if partner is not None:
            pairs += 1
            assert partner in hits
            if gcd(*partner) > 1:
                counts["nonprimitive_partner"] += 1
                assert veto and gcd(partner[0], n) > 1
    if not veto:
        assert len(winners) == len(roots) and root_representatives(n, winners) == roots
    counts["boxes"] += 1
    counts["filtered"] += len(hits)
    counts["pairs"] += pairs
    counts["zero"] += sum(v == 0 for u, v in hits)
    counts["boundary"] += sum(u == horizontal or v == vertical for u, v in hits)
    counts["nonunit"] += veto
    counts["empty"] += not hits
    if proper_power:
        counts["power"] += 1
        counts["power_false"] += not veto and len(winners) % 2 != prime
        return
    assert (not veto and len(winners) % 2 == 1) == prime
    counts["no_veto"] += len(winners) % 2 != prime
    too_late = any(bits[p] is None and gcd(*p) == 1 for p in hits)
    counts["late_veto"] += (not too_late and len(winners) % 2 == 1) != prime
    counts["no_pair"] += (not veto and sum(gcd(*p) == 1 for p in hits) % 2 == 1) != prime
    counts["smaller"] += prime and not any(v < vertical for _, v in hits)


def finite():
    powers = {a**e for a in range(2, 91) for e in range(2, 14) if a**e <= 8192}
    for start, stop, orders in ((9, 4096, (1, 2, 4)), (4097, 8192, (7, 11))):
        counts = Counter()
        for n in range(start, stop+1, 8):
            prime = all(n % p for p in range(3, isqrt(n)+1, 2))
            roots = {r for r in range(1, (n+1)//2) if (r*r-2) % n == 0}
            for order in orders:
                if order*order < n:
                    check_box(n, order, roots, prime, n in powers, counts)
        print("Range", start, stop, dict(counts))
        assert counts["no_pair"] and counts["smaller"] and counts["power"]
        assert counts["nonunit"] and counts["empty"] and counts["boundary"]
    for n, order in ((2009, 3), (3577, 3)):
        horizontal, vertical = box(n, order)
        bits = [contribution(n, u, v, horizontal, vertical)
                for u, v in projected(n, order, horizontal, vertical)]
        assert None in bits and bits.count(1) % 2 == 1


def grouped():
    totals = Counter()
    for order, wheel, capacity in ((3, (5, 7), 3), (7, (7, 11), 4), (13, (5, 7, 11), 19)):
        modulus = prod(wheel)
        rows, valid = candidates(order, modulus, 13)
        for n in (257, 329, 641, 1009, 2009, 3577, 65537, 131073):
            horizontal, vertical = box(n, order)
            seen = set()
            for d, deltas in rows.items():
                if not deltas:
                    continue
                stream = compatible_pairs(wheel, (), d*n)
                while batch := list(islice(stream, capacity)):
                    allowed = sorted(u for _, u in batch)
                    for delta in deltas:
                        low = isqrt((delta*n-1)//2)+1
                        high = min(horizontal, isqrt((delta*n+vertical**2)//2))
                        totals["queries"] += 1
                        if high < low:
                            totals["empty_interval"] += 1
                            continue
                        for u in successors(low, high, modulus, allowed):
                            totals["returns"] += 1
                            value = 2*u*u-delta*n
                            v = isqrt(value)
                            if v*v == value:
                                assert (u, v) not in seen
                                seen.add((u, v))
            assert seen == {(u, v) for u, v in direct(n, horizontal, vertical)
                            if (2*u*u-v*v)//n in valid}
            bits = [contribution(n, *point, horizontal, vertical) for point in seen]
            prime = all(n % p for p in range(3, isqrt(n)+1, 2))
            assert (None not in bits and bits.count(1) % 2 == 1) == prime
            totals["levels"] += 1
            totals["hits"] += len(seen)
            totals["nonunit_wheel"] += gcd(n, modulus) > 1
    print("Grouped", dict(totals))
    assert totals["nonunit_wheel"] and totals["empty_interval"] and totals["hits"]


def low_progression(d, modulus, maximum, forbidden):
    """Sieve the four short progressions before scanning any rank."""
    if any(d % p == modulus % p == 0 for p in forbidden):
        return []
    retained = []
    for residue, step in ((1, 8), (7, 8), (2, 16), (14, 16)):
        start = d + modulus*((residue-d)*pow(modulus, -1, step) % step)
        if start > maximum:
            continue
        stride = modulus*step
        keep = bytearray([1])*((maximum-start)//stride+1)
        for p in forbidden:
            if modulus % p:
                first = -start*pow(stride, -1, p) % p
                for j in range(first, len(keep), p):
                    keep[j] = 0
        retained.extend(start+j*stride for j, flag in enumerate(keep) if flag)
    return sorted(retained)


def low_checks():
    counts = Counter()
    for modulus, cutoff in ((5, 3), (21, 13), (35, 19), (77, 29), (165, 31)):
        forbidden = [p for p in primes_through(cutoff) if character(p) == -1]
        for end in (1, 8, 15, 16, 17, 16*modulus-1, 16*modulus, 16*modulus+1, 11111):
            for d in range(1, min(modulus, end)+1):
                result = low_progression(d, modulus, end, forbidden)
                assert result == progression(d, modulus, end, forbidden)
                counts["classes"] += 1
                counts["empty"] += not result
                counts["retained"] += len(result)
                counts["last"] += end in result
    assert counts["empty"] and counts["last"]
    print("Low progressions", dict(counts))
    # On a class coprime to the fixed inert primes, none can strike any index.
    modulus = 3*5*11
    assert low_progression(1, modulus, 1+8*modulus*20, [3, 5, 11]) == [
        d for d in range(1, 2+8*modulus*20, modulus)
        if d % 8 in (1, 7) or d % 16 in (2, 14)
    ]


@cache
def auxiliary_bits():
    """Bound log2 of each near-limit prefix using a small odd-only segment."""
    start, end = Y+1, 39_000_000
    size = (end-start)//2+1
    flags = bytearray([1])*size
    small = prime_flags(isqrt(end))
    for p in range(3, len(small), 2):
        if small[p]:
            first = -start*pow(2, -1, p) % p
            flags[first::p] = bytes((size-1-first)//p+1)
    assert flags.count(1) == prime_count(end)-prime_count(Y) == 312_713
    low = high = exact = 1
    shift = 0
    result = {}
    j = -1
    for count in range(1, 293_074):
        j = flags.index(1, j+1)
        p = start+2*j
        low *= p
        high *= p
        cut = max(0, high.bit_length()-96)
        shift += cut
        low >>= cut
        high = -(-high >> cut)
        if count <= 512:
            exact *= p
            assert low << shift <= exact <= high << shift
        if count >= 292_905:
            result[count] = (shift+low.bit_length()-1, shift+high.bit_length())
    assert 7_351_177 <= result[292_905][0] < result[292_905][1] <= 7_355_235
    assert 7_355_411 <= result[293_073][0] < result[293_073][1] <= 7_359_471
    return result


def last_prefix():
    prices = {}
    bits = auxiliary_bits()
    for extra in range(292_905, 293_074, 3):
        count = 2_063_687+extra
        b = (166_096_418-count+9)//3
        m_hi = 48_402_919+bits[extra][1]
        prices[extra] = (b, 2*b-(2*m_hi-count+4))
    choice = max(q for q, (_, slack) in prices.items() if slack >= 128)
    assert choice == 292_986 and bits[choice] == (7_355_253, 7_355_254)
    assert prices[choice] == (54_579_918, 159) and prices[choice+3][1] == 10
    print("Selected Q, binary bracket, (b, slack), next", choice,
          bits[choice], prices[choice], prices[choice+3])
    return choice, prices[choice][0]


def sieve_bounds(choice, best_b):
    # The reciprocal square sum and axial factors are certified separately.
    lower = Fraction(11974, 10000)*(26_000_000*Fraction(69314, 100000)-10020)
    assert lower > 4150**2*2*Fraction(6242, 10000)
    assert Fraction(3, 4)/Fraction(623, 1000) < Fraction(1205, 1000)
    loss_squared = Fraction(9382, 1000)*Fraction(11, 10)**2
    loss_squared *= Fraction(1205, 1000)*Fraction(101, 100)**2
    assert loss_squared < Fraction(15, 4)**2
    assert 4150/Fraction(15, 4) > 1106
    alpha = Fraction(34, 100000)
    assert (Fraction(3, 8)+Fraction(1, 2**100))/1106 < alpha
    assert 30*alpha+Fraction(1, 2**100) < Fraction(1021, 100000)
    mean = Fraction(2, 3)*5017*(1+Fraction(1, 3*N))*(1+Fraction(1, 2**25))/2**14
    assert 5017**2 > 1+3*N and mean < Fraction(205, 1000)
    for extra, order_bits in ((291000, 54_580_581), (291282, 54_580_487), (choice, best_b+1)):
        q_lo, q_hi = auxiliary_bits().get(extra, (25*extra, (101*extra+3)//4))
        m_hi, m_lo = 48_402_919+q_hi, 48_402_916+q_lo
        count = 2_063_687+extra
        assert extra < 2_376_402-2_063_689 and 101*extra < Y-1
        assert 102*2*extra < 2*Y
        assert 9_382*102*101 < 10_000*100**2
        assert m_hi+52_000_000 < 108_000_000-110
        assert 2*(2+224_000_000+m_lo)-3*332_192_835 > -2*218_700_000
        assert 2*(4+224_000_000+m_hi+50+order_bits)-3*332_192_808 < -2*163_900_000
        assert 171_700_000-q_hi-1-218_700_000//2 > 54_900_010
        for offset in (0, 1):
            b = order_bits-offset
            expense = 2*m_hi-count+4
            assert expense <= 2*b-128 and m_hi+53_400_000 < 2*b-1000
            assert expense-m_lo-54_566_300 < -1000
            assert 2*b+1-m_lo < 53_483_308 and 2*b-3-2*53_400_000 > 100
            assert 166_096_404-3*b-2 > m_hi-53_900_000
            assert m_hi//2+count+1000 < b and 54_000_000+1000 < b
            margin = 166_096_418-3*b-count
            assert margin == -12+3*offset
            rank_mean = Fraction(205, 1000) if offset else 1
            returns = Fraction(1021, 100000)*rank_mean*Fraction(2)**margin
            price = Fraction(126, 10**6)+Fraction(40, 2**23)+2*returns+Fraction(1, 2**100)
            assert price < Fraction(14, 100000)
            assert 30*rank_mean*Fraction(2)**margin > price
            print("Q count, b, list margin, price ceiling", extra, b, 2*b-expense,
                  round(float(price), 12))


def model(b):
    assert 2*b+1 < 332_192_808 and b < 166_096_404
    assert 3*112_000_000 > 332_192_836 and 3*N-2 < Y
    assert 332_192_808-26-112_000_000-48_402_919-4 >= 171_700_000
    assert Fraction(14, 100000) < Fraction(1, 2**12)
    gain = Fraction(3, 10) / Fraction(14, 100000) * 2**(2*(54_580_611-b))
    assert gain > 2**1397
    print("Log2 full indexed ceiling below", 2*b+23-12)
    with localcontext() as ctx:
        ctx.prec = 50
        for density in (Decimal(1), Decimal(".99")):
            mass = N*rate(25, density)
            score = net(density, Fraction(0))
            assert score > FLOOR
            print("Density, mass, conditional net", density, round(mass, 12), round(score, 12))


if __name__ == "__main__":
    finite()
    grouped()
    low_checks()
    chosen, bits = last_prefix()
    sieve_bounds(chosen, bits)
    model(bits)
