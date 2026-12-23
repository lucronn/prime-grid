"""Sparse base-B obstructions to a common zero of two rotated checkpoint triples."""

from collections import Counter
from itertools import product

from flint import fmpz_mpoly_ctx, fmpz_poly

from gfn_doubled_order import L
from gfn_shift_four import LOW, HIGH


LO, HI = 16*LOW, 16*HIGH
SIGNS = (-1, 1)


def terms(t):
    """Eliminate the state, leaving the two linear and two cubic coefficients."""
    ctx = fmpz_mpoly_ctx.get(("x", "a", "b", "u", "v"))
    x, a, b, u, v = ctx.gens()
    poly = (1+a*x+b*x**3).resultant(1+u*x**t+v*x**(3*t), 0)
    return [(tuple(map(int, key[1:])), int(value)) for key, value in poly.to_dict().items()]


def weighted(poly, t, word):
    first, last = word//t, word % 4
    h = word//4
    weights = first//2, first, h+last//2, 3*h+last
    items = [(sum(i*w for i, w in zip(key, weights, strict=True)), key[1:], value)
             for key, value in poly]
    common = min(row[0] for row in items)
    assert len({key for _, key, _ in items}) == len(items)
    return common, [(weight-common, key, value) for weight, key, value in items]


def coefficients(poly, t, word):
    """Keys are the powers of delta, U and V after absorbing the first linear phase."""
    _, items = weighted(poly, t, word)
    return {key: value*3**weight for weight, key, value in items}


def mass(row):
    return sum(map(abs, row.values()))


def component(data, pair, order):
    """Fold the delta coefficients by its true dyadic order, including order 1."""
    row = Counter()
    for (k, i, j), value in data.items():
        if (i, j) != pair:
            continue
        wraps, index = divmod(k, max(1, order//2))
        row[index] += -value if order > 1 and wraps % 2 else value
    return row


def possible(x, error):
    """Can |x| be within error of an integer multiple of some B in [LO,HI]?"""
    x = abs(x)
    return (x+error)//LO >= (x-error+HI-1)//HI


def gap_four(poly):
    hard = coefficients(poly, 16, 31)
    height = mass(hard)
    carry = height//(LO-1)
    assert height == 12_739_719_908_856 and carry == 15
    principal = {key: c for key, c in hard.items() if key[1:] == (0, 2)}
    others = {key: c for key, c in hard.items() if key[1:] != (0, 2)}
    assert max(k for k, _, _ in principal) == 16
    # For delta of order >=64, the principal entries occupy distinct cells.
    lower = sum(min(max(0, abs(c)-i*HI, i*LO-abs(c)) for i in range(carry+2))
                for c in principal.values())
    upper = sum(min(max(abs(abs(c)-i*HI), abs(abs(c)-i*LO)) for i in range(carry+2))
                for c in others.values())
    assert lower > upper+carry

    # For smaller delta order, force V or V/U into <delta,-1> first.
    noise = sum(abs(c) for (_, i, j), c in hard.items() if j < 2)
    assert 3**24+noise < LO//2 and 3**24 > noise+carry
    assert component(hard, (0, 3), 1) == {0: 3**24}
    assert carry < mass(component(hard, (3, 0), 1)) == 6561
    assert sum(key[1:] == (3, 0) for key in hard) == 1
    low = min(mass(component(hard, (0, 1), order)) for order in (1, 2, 4, 8, 16, 32))
    other = sum(abs(c) for (_, i, j), c in hard.items() if (i, j) == (1, 0))
    assert low-other > carry and noise < LO//2
    assert height.bit_length()*32 < 39*L
    print("Gap four distance bounds, small-order mass, other", lower, upper, low, other)


def force(row, other, third, error):
    """Find a cell in row that the dominant P row must meet, for any signs."""
    shifts = [{0, *part.values(), *(-c for c in part.values())} for part in (other, third)]
    sums = {x+y for x, y in product(*shifts)}
    for k in sorted(row, key=lambda i: -abs(row[i])):
        if all(not possible(row[k]+offset, error) for offset in sums):
            return k
    raise AssertionError("Missing forced overlap")


def gap_five(data):
    # Divide by V^2. The four large rows are P, A/V, C*U/V and D*U.
    large = {(0, 2), (0, 1), (1, 1), (1, 2)}
    noise = sum(abs(c) for (_, i, j), c in data.items() if (i, j) not in large)
    carry = mass(data)//(LO-1)
    assert mass(data) < LO**2
    for order in (1, 2, 4, 8, 16, 32, 64, 128):
        a, c, d = [component(data, pair, order) for pair in ((0, 1), (1, 1), (1, 2))]
        left = force(a, c, d, noise+carry)
        right = force(c, a, d, noise+carry)
    # Each of the four rows spans <64 slots, so the last test applies to all
    # larger orders. At full order only the forced shifts into P need checking.
    for pair in large:
        positions = [k for k, i, j in data if (i, j) == pair]
        assert max(positions)-min(positions) < 64
    positions = [k for k, i, j in data if (i, j) == (0, 2)]
    assert sorted(positions) == list(range(33))
    tested = 0
    for x, y, s, w in product(positions, positions, SIGNS, SIGNS):
        # V^-1 = s delta^a and U/V = w delta^b.
        a, b = x-left, y-right
        cells = Counter()
        for (k, i, j), value in data.items():
            exponent = k+i*(b-a)+(2-j)*a
            cells[exponent] += value*(s*w)**i*s**(j % 2)
        assert max(cells)-min(cells) < L
        assert any(not possible(value, carry) for value in cells.values())
        tested += 1
    print("Gap five height, carry, noise, forced cells, rejected", mass(data), carry,
          noise, left, right, tested)


def long_run(gap):
    """Compute the ten rows for a zero followed by ones via reciprocal roots."""
    t = 1 << gap
    delta = fmpz_poly([0, 1])
    s, p, d = -1, 0, -3*delta
    for _ in range(gap):
        s, p, d = s*s-2*p, p*p-2*s*d, d*d
    second = s*s-2*p
    third = s*second-p*s+3*d
    fourth = s*third-p*second+d*s
    fifth = s*fourth-p*third+d*second
    z = 3**(t//2)
    c = z**3
    rows = {
        (0, 0): d**3, (1, 0): z*d*d*p, (2, 0): z*z*d*d*s, (3, 0): c*d*d,
        (0, 1): c*(p**3-3*p*s*d+3*d*d), (0, 2): c*c*third, (0, 3): fmpz_poly([c**3]),
        (1, 1): z*c*(second*third-fifth), (1, 2): z*c*c*second,
        (2, 1): z*z*c*(p*p-2*s*d),
    }
    data = {}
    for (i, j), row in rows.items():
        for k, value in enumerate(row.coeffs()):
            if value:
                coefficient, remainder = divmod(int(value), c*c)
                assert not remainder
                data[k, i, j] = coefficient
    return data


def odd_correction(data, gap):
    """Compare the exact normalized determinant to its nine-residue formula."""
    t = 1 << gap
    actual = {key: c % 9 for key, c in data.items() if c % 9}
    # In R/V² use P=delta^t U/V and Q=delta^(3t/2)/V.
    expected = {(0, 0, 2): 1, (t, 1, 1): 2, (3*t//2, 0, 1): 2,
                (2*t, 2, 0): 1, (5*t//2, 1, 0): 2, (3*t, 0, 0): 1}
    expected[2*t+1, 2, 0] = 3
    if gap % 2:
        expected.update({(t+1, 1, 1): 3, (2*t+1, 2, 0): 6, (5*t//2+1, 1, 0): 3})
    assert actual == expected
    # At delta=U=V=1 dropping the correction predicts a false zero modulo nine.
    assert (1+1+1)**2 % 9 == 0 and sum(data.values()) % 9 == 3


def cubic_control():
    """In (Z/9)[z]/(z³-B), a square cannot be three times a unit."""
    checked = nilpotent = 0
    for b in (1, 2, 4, 5, 7, 8):
        for x, y, z in product(range(9), repeat=3):
            square = (x*x+2*b*y*z, 2*x*y+b*z*z, y*y+2*x*z)
            checked += 1
            if all(v % 3 == 0 for v in square):
                nilpotent += 1
                assert sum((v//3)*b**k for k, v in enumerate(square)) % 3 == 0
    print("Cubic ring squares, zero mod three", checked, nilpotent)
    assert nilpotent > 0


def slope_exceptions(t):
    # Six times the absolute value of each possible root valuation.
    slopes = ((0,), (0, 3), (4,), (6,))
    return {word for word in range(4*t) for slope in slopes[word//t]
            if t*slope-6*(word//4) in slopes[word % 4]}


def trial_positions():
    """Apply the proven exclusions to the archived exponent prefix only."""
    from gfn_grid_t4 import top_bits
    from gfn_grid_timing import exponent_head

    head = exponent_head("four")
    assert head == top_bits("four") and head.bit_length() == 3197
    bits = bin(head)[2:]
    unresolved = {gap: slope_exceptions(1 << gap) for gap in range(6, 13)}
    for gap in range(6, 12):
        unresolved[gap].remove((2 << gap)-1)
    counts = Counter()
    for read in range(1, len(bits)-13):
        for gap in range(6, 13):
            if int(bits[read:read+gap+2], 2) in unresolved[gap]:
                counts[1 << gap] += 1
                break
        else:
            counts[8192] += 1
    assert counts.total() == 3183
    print("Trial prefix, required orbit sizes", sorted(counts.items()))


def run():
    assert LO == 833_544_593_152 and HI == 905_348_067_328
    cubic_control()
    for gap in range(4, 13):
        t = 1 << gap
        bound = (11*t)//3+10
        spacing = (24*32+155*t+39*32-1)//(39*32)
        assert bound < 2**14 and bound*spacing < L
        exceptional = slope_exceptions(t)
        expected = {0, 1, 2*t-1, 4*t-1}
        if gap % 2 == 0:
            expected.add((8*t-2)//3)
        assert exceptional == expected
        print("Gap, support bound, spacing, exceptional words", gap, bound, spacing, sorted(expected))
        if gap == 12:
            continue
        data = long_run(gap)
        odd_correction(data, gap)
        count = len(data)
        occupied = sum((((count+1)*abs(c)).bit_length()-1)//39 for c in data.values())
        print("Long-run terms and maximum occupied carries", count, occupied)
        assert count <= bound and 12*occupied < L
        if gap > 8:
            continue
        poly = terms(t)
        assert len(poly) <= bound
        assert weighted(poly, t, 2*t-1)[0] == 3*t
        assert coefficients(poly, t, 2*t-1) == data
        if gap <= 7:
            tied = set()
            for word in range(4*t):
                _, items = weighted(poly, t, word)
                if sum(w == 0 and c % 3 != 0 for w, _, c in items) != 1:
                    tied.add(word)
            assert tied == exceptional
        if gap == 4:
            heights = [mass(coefficients(poly, t, w)) for w in sorted(exceptional)]
            print("Exceptional heights", heights)
            assert max(mass(coefficients(poly, t, w)) for w in exceptional-{31}) < LO
            gap_four(poly)
        if gap == 5:
            uniform = coefficients(poly, t, 0)
            assert uniform == coefficients(poly, t, 127)
            gap_five(uniform)
            gap_five(coefficients(poly, t, 1))

    # Dropping the height constraint destroys the lone-unit obstruction.
    b = 8
    n = b**16+1
    assert (n-b) % 3 == 0 and b+(n-b) == n
    trial_positions()


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    run()
