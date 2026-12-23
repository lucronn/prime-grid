"""Incidence and carry controls for short sums on independently repaired strips."""

from collections import Counter
from decimal import Decimal as D, getcontext
from fractions import Fraction as F
from functools import cache
from itertools import combinations, permutations, product
from math import comb

from quadratic_line_radius_bilateral import address, positive_parity
from quadratic_line_radius_strip_reflect import ALPHA


SLOTS = range(4)
TRIPLES = tuple(combinations(SLOTS, 3))


def determinant(positions, values):
    a, b, c = positions
    x, y, z = values
    return (b-a)*(z-x)-(c-a)*(y-x)


def digit_tables(p, stats):
    allowed = [v for v in range(p) if v not in (1, p-1)]
    tables = []
    all_masks = []
    for a, b in product(range(p), repeat=2):
        raw = [(a+b*i) % p for i in SLOTS]
        struck = {i for i in SLOTS if raw[i] not in allowed}
        all_masks.append(sum(1 << i for i in struck))
        if len(struck) == 4:
            stats["all-hit draws"] += 1
            continue
        assert len(struck) <= 2
        totals = Counter()
        for values in product(*(allowed if i in struck else (raw[i],) for i in SLOTS)):
            stats["digit outcomes"] += 1
            for triple in TRIPLES:
                marks = [values[i] for i in triple]
                totals[triple] += determinant(triple, marks) % p == 0
            if struck:
                assert any((values[i]-values[0]-i*(values[1]-values[0])) % p
                           for i in (2, 3))
        probabilities = {}
        for triple in TRIPLES:
            number = len(struck.intersection(triple))
            chance = F(totals[triple], (p-2)**len(struck))
            if number == 0:
                assert chance == 1
            elif number == 1:
                assert not chance
            else:
                assert chance <= F(1, p-2)
            probabilities[triple] = chance
        tables.append((struck, probabilities))
    assert all_masks.count(15) == 2
    for available in range(16):
        counts = [(available & mask).bit_count() for mask in all_masks]
        mu = F(2*available.bit_count(), p)
        assert F(sum(counts), p*p) == mu
        assert F(sum(x*x for x in counts), p*p)-mu*mu == mu*(1-F(2, p))
        stats["conditional moments"] += 1
    return tables


def digit_controls():
    stats = Counter()
    left, right = (digit_tables(p, stats) for p in (5, 7))
    for (first, u), (second, v) in product(left, right):
        repaired = first | second
        total = F()
        for triple in TRIPLES:
            if not repaired.issuperset(triple):
                continue
            chance = u[triple]*v[triple]
            if chance:
                assert first | second == set(triple) and len(first & second) == 1
                stats["possible triangles"] += 1
            total += chance
        assert total <= F(len(first & second), (5-2)*(7-2))
        stats["digit pairs"] += 1
    assert stats["possible triangles"]
    print("Digit controls", dict(stats))


def sign_controls():
    h = 37
    stats = Counter()
    for triple, times in product(TRIPLES, permutations(SLOTS, 3)):
        if determinant(times, triple):
            assert determinant(times, [1+6*i for i in triple]) % h
            assert not determinant(times, [1, 1, 1]) % h
            stats["low order failures"] += 1
        for signs in product((-1, 1), repeat=3):
            together = across = 0
            for a in range(h):
                values = [s*(2*a+1+6*i) for i, s in zip(triple, signs)]
                together += determinant(times, values) % h == 0
                values[0] = signs[0]*(3+10*triple[0])
                values[1] = signs[1]*(3+10*triple[1])
                across += determinant(times, values) % h == 0
            if len(set(signs)) == 2:
                assert together == 1
                stats["mixed signs"] += 1
            else:
                assert together == h*(determinant(times, triple) == 0)
                stats["aligned signs"] += 1
            assert across == 1
            stats["two arrays"] += 1
    assert stats["low order failures"]
    print("Sign controls", dict(stats))


def carry_controls():
    x, period = 2**13, 7*17*37
    end = x//8-1
    stats = Counter()

    def signed(site):
        return (1+2*site+period) % (2*period)-period

    def label(y):
        return (x-1)**2-x*y*y

    @cache
    def section(index):
        if 0 <= index <= end:
            return positive_parity(1+x*(8*index+5))
        return 0

    choices = {}
    for p in (7, 17):
        legal = [j for j in range(p) if label(1+2*j) % p]
        assert len(legal) == p-2
        factor = period//p
        choices[p] = (legal, factor*pow(factor, -1, p))
    tape = [positive_parity(label(signed(j))) if label(signed(j)) > 0 else 0
            for j in range(period)]
    for a in range(period):
        b = (29*a+3) % period
        actual = wrong = 0
        polynomial = Counter()
        for i in SLOTS:
            raw = (a+b*i) % period
            updated = raw
            for p, (legal, basis) in choices.items():
                if raw % p not in legal:
                    updated += (legal[(a+i) % len(legal)]-raw)*basis
            updated %= period
            assert updated % 37 == raw % 37
            y, z = signed(raw), signed(updated)
            shift = (z-y)//2
            linear = address(y)+(y+1)*shift//2
            assert address(z) == linear+shift*(shift-1)//2
            if label(z) > 0:
                polynomial[address(z)] ^= ALPHA[i]
                stats["positive repairs"] += updated != raw
            if tape[updated]:
                actual ^= ALPHA[i]
            if section(end-linear):
                wrong ^= ALPHA[i]
        folded = 0
        for power, coefficient in polynomial.items():
            if section(end-power):
                folded ^= coefficient
        assert actual == folded
        stats["words"] += 1
        stats["missing carry"] += wrong != actual
    assert stats["positive repairs"] and stats["missing carry"]
    print("Carry controls", dict(stats))


def production():
    getcontext().prec = 45
    n = 2**20
    total = 5*n
    lower, upper = D(".76788"), D(".77061")
    count = 494_573+494_894+494_342+494_856-41_003
    h_bits = 82_292_758-26*count
    assert h_bits == 31_913_546
    small = 5*comb(2*n*n+1, 2)
    duplicated = total+2*comb(total, 2)
    mixed = 8*total**3*n**3
    assert small+duplicated+mixed < 2**131
    assert h_bits-2*n-23 > 100
    intensity = D(".265")
    assert (-intensity).exp() < lower
    singular = 5*intensity/n
    triples = total*(intensity/(n-2))**2/2
    active = 1_198_010
    mean = total*(1-upper)
    variance = total*(1-lower**2)/(2-D(2)/n)
    gap = mean-active
    fewer = (-gap**2/(2*(variance+2*gap/3))).exp()
    edge = (D(2)**-27+D(2)**-100)/lower
    clipping = comb(total, 2)*edge**2/comb(11, 2)
    error = fewer+clipping+singular+triples+D(2)**-99
    assert error < D(".0001")
    assert error+D(".000002774")+D(2)**-100 < D(".000071373")
    assert total*(upper-D(".76937")) > 6500
    print("Mean lower, variance bound, lower tail", mean, variance, fewer)
    print("Edge, singular, triangle, total upper", clipping, singular, triples, error)
    pieces = (active-10)//2
    assert pieces == 599_000 and pieces+3250 == 602_250
    square = D(".0066899224")
    k = 83_048_208
    for doubling in (D(0), D(".001"), square):
        path = (4*k-1)*square+2*k*doubling
        budget = 290*86400-2*path-D(total)/1000
        print("Seconds per word, piece, repaired tap, streamed piece", int(budget/5),
              round(budget/pieces, 6), round(budget/(2*pieces), 6),
              round(budget/(pieces+3250), 6))


if __name__ == "__main__":
    digit_controls()
    sign_controls()
    carry_controls()
    production()
