"""Order-nine weights, binary Sturm reduction and scaled Hecke screens."""

from functools import cache
from math import gcd, isqrt, prod

import quadratic_line_radius_strip_hecke_children as child
import quadratic_line_radius_strip_primitive_hecke as plain
from quadratic_line_radius_strip_primitive_orbits import tables
from structure import primes_through


BOUND = 1701
INPUT = range(1, BOUND+1, 3)
OUTPUT = range(2, BOUND+1, 3)
# Phi_9(z)=z^6+z^3+1, with chi(4)=z modulo 27.
POWERS = (1, 2, 4, 8, 16, 32, 9, 18, 36)
LOG = {sign*pow(4, k, 27) % 27: k for k in range(9) for sign in (1, -1)}


def twist_table():
    table = []
    for k in range(9):
        values = []
        for value in range(64):
            product = 0
            for bit in range(6):
                if value & (1 << bit):
                    product ^= POWERS[(bit+4*k) % 9]
            values.append(product)
        table.append(values)
    return table


def coefficients(limit):
    """Euler product times the weighted pentagonal expansion, then twist by chi^4."""
    size = limit//3
    base = plain.euler_product(size, (1, 4, 8))
    planes = [0]*6
    k = 0
    while 3*k*(3*k-1)//2 <= size:
        for j in ((k, -k) if k else (0,)):
            shift = 3*j*(3*j-1)//2
            weight = POWERS[LOG[(6*j-1) % 27]]
            for bit in range(6):
                if weight & (1 << bit):
                    planes[bit] ^= base << shift
        k += 1
    mask = (1 << (size+1)) - 1
    packed = [(plane & mask).to_bytes(size//8+1, "little") for plane in planes]
    twist = twist_table()
    data = bytearray(limit+1)
    for j, row in enumerate(zip(*packed)):
        a, b, c, d, e, f = row
        for bit in range(8):
            n = 2+24*j+3*bit
            if n > limit:
                break
            value = ((a >> bit) & 1) | (((b >> bit) & 1) << 1)
            value |= (((c >> bit) & 1) << 2) | (((d >> bit) & 1) << 3)
            value |= (((e >> bit) & 1) << 4) | (((f >> bit) & 1) << 5)
            data[n] = twist[LOG[n % 27]][value]
    return data


def hecke(data, n, r):
    value = 0
    for square in child.divisor_squares(gcd(n, r)):
        value ^= data[n*r//square]
    return value


def reduce_row(vector, pivots):
    mask = 0
    while vector:
        bit = vector & -vector
        if bit not in pivots:
            break
        row, coordinates = pivots[bit]
        vector ^= row
        mask ^= coordinates
    return vector, mask


def basis(data):
    indices = []
    pivots = {}
    for n in INPUT:
        row = int.from_bytes(bytes(hecke(data, n, r) for r in OUTPUT), "little")
        remainder, mask = reduce_row(row, pivots)
        if remainder:
            pivots[remainder & -remainder] = (remainder, mask ^ (1 << len(indices)))
            indices.append(n)
    return indices, pivots


def projected(data, pivots):
    selected = sum(pivots)
    rows = {bit: (row & selected, mask) for bit, (row, mask) in pivots.items()}
    positions = sorted({(bit.bit_length()-1)//8 for bit in pivots})
    print("projection rows", len(positions), "largest r", OUTPUT[positions[-1]])

    @cache
    def element(n):
        row = sum(hecke(data, n, OUTPUT[pos]) << (8*pos) for pos in positions)
        remainder, mask = reduce_row(row & selected, rows)
        assert not remainder
        return mask

    return element


def product_table(indices, element):
    table = []
    for n in indices:
        row = []
        for m in indices:
            answer = 0
            for square in child.divisor_squares(gcd(n, m)):
                answer ^= element(n*m//square)
            row.append(answer)
        table.append(row)
    return table


def apply(matrix, vector):
    result = 0
    while vector:
        bit = vector & -vector
        result ^= matrix[bit.bit_length()-1]
        vector ^= bit
    return result


def action(table, value):
    return [apply(row, value) for row in table]


def differences(matrix, limit):
    previous, current = 0, 1
    for k in range(1, limit+1):
        difference = apply(matrix, current)
        yield k, difference
        previous, current = current, difference ^ previous


def primitive_checks(data):
    _, marks = tables(8*BOUND)
    for n in OUTPUT:
        expected = 0
        for u in range(1, isqrt((8*n-1)//3)+1, 2):
            if u % 3 and marks[8*n-3*u*u]:
                expected ^= POWERS[(LOG[u % 27]+4*LOG[n % 27]) % 9]
        assert expected == data[n]


def periods(indices, element, table):
    squares = [row[i] for i, row in enumerate(table)]
    for value in squares:
        power = value
        for _ in range(3):
            power = apply(squares, power)
        assert power == value
    # D_0=0, D_1=t, D_j=t D_{j-1}+D_{j-2}, reduced modulo t^16+t^2.
    left, right = 0, 2
    for _ in range(126):
        left, right = right, (right << 1) ^ left
        if right >> 16:
            right ^= (1 << 16) | (1 << 2)
    assert (left, right) == (0, 2)
    for q, first, period in ((7, 63, 126), (31, 126, 126), (43, 9, 18), (1621, 42, 42)):
        t = element(q)
        values = dict(differences(action(table, t), period+1))
        assert next(k for k, d in values.items() if not d) == first
        assert values[period] == 0 and values[period+1] == t
        print("q, first zero, period, Tq mask", q, first, period, hex(t))
    assert len(indices) == 39


def lift_classes(data, indices, operator, m, n):
    """Recover sign classes of an order-nine discrepancy with zero lower components."""
    value = 0
    for i, index in enumerate(indices):
        if operator & (1 << i):
            value ^= hecke(data, index, m)
    # Undo the chi^4(n) twist at the upper index. For the unique lift,
    # S = value mod Phi_9 and S = 0 mod (X^3+1).
    value = twist_table()[-LOG[n % 27] % 9][value]
    rem = (value & 7) ^ (value >> 3)
    lifted = value ^ rem ^ (rem << 3) ^ (rem << 6)
    return {r for r in range(1, 14) if r % 3 and lifted & (1 << LOG[r])}


def mixed_checks(data, indices, element, table):
    p = 70_309
    assert p in primes_through(p) and p % 1296 == 325 and p % (7*31) == 1
    Dp = dict(differences(action(table, element(p)), 10))[10]
    for q, k in ((7, 6), (31, 3)):
        Dq = dict(differences(action(table, element(q)), k))[k]
        n = 5*q**k
        vector = lift_classes(data, indices, Dq, 5, n)
        assert vector == child.support(8*n, screen=q, modulus=27)
        mixed = apply(action(table, Dp), Dq)
        assert mixed
        for m in range(5, BOUND, 18):
            if m % q == 0:
                continue
            n = m*q**k*p**10
            classes = lift_classes(data, indices, mixed, m, n)
            target = [u for u in classes if (8*n-3*u*u) % 81 == 1]
            if target:
                print("p, q, k, mask, m, target class", p, q, k, hex(mixed), m, target)
                break
        else:
            raise AssertionError("no mixed target witness")


def lower_component_checks(hits):
    limit = max(q for selection in hits for q, k in selection)
    parent = plain.eta(plain.STURM*limit)
    cubic = child.coefficients(max(limit, 22**2)*child.STURM)
    twisted = bytearray(child.MUL[child.CHAR[n % 9]][value] for n, value in enumerate(cubic))
    span, multiply3 = child.algebra(twisted)

    def multiply1(x, y):
        # 1 and T_4 on the untwisted form, with T_4^2=0.
        return (x if y & 1 else 0) ^ (y & 2 if x & 1 else 0)

    def difference(t, k, multiply):
        x, y = 0, 1
        for _ in range(k):
            d = multiply(t, y)
            x, y = y, d ^ x
        return d

    passed = []
    for selection in hits:
        total1, total3 = 1, 1
        for q, k in selection:
            t1 = {0: 0, 47: 1, 17: 2, 62: 3}[plain.vector(parent, q)]
            t3 = span[child.hecke(twisted, q)]
            total1 = multiply1(total1, difference(t1, k, multiply1))
            total3 = multiply3(total3, difference(t3, k, multiply3))
        if not total1 and not total3:
            passed.append(selection)
    return passed


def short_screens(element, table):
    # Charge the full CRT modulus q^(k+1) to specify the exact valuation.
    ceiling = 43**10
    choices = []
    for q in primes_through(4096):
        if q % 3 != 1 or q % 24 == 13:
            continue
        for k, value in differences(action(table, element(q)), 126):
            cost = q**(k+1)
            if cost > ceiling:
                break
            choices.append((cost, q, k, value))
    choices.sort()
    hits = [((q, k),) for _, q, k, value in choices if not value]
    pairs = 0
    for i, (cost, q, k, value) in enumerate(choices):
        if cost*cost > ceiling:
            break
        matrix = action(table, value)
        for other, r, j, right in choices[i+1:]:
            if cost*other > ceiling:
                break
            if q != r:
                pairs += 1
                if not apply(matrix, right):
                    hits.append(((q, k), (r, j)))
    passed = lower_component_checks(hits)
    assert ((43, 9),) in passed
    assert (1+3*334**2) % 43**2 == 0
    print("single choices, pairs, order-nine hits", len(choices), pairs, len(hits))
    print("all components", sorted(passed, key=lambda row: prod(q**(k+1) for q, k in row)))


if __name__ == "__main__":
    data = coefficients(BOUND**2)
    primitive_checks(data)
    indices, pivots = basis(data)
    print("rank", len(indices), "indices", indices)
    element = projected(data, pivots)
    assert all(element(n) == 1 << i for i, n in enumerate(indices))
    products = product_table(indices, element)
    periods(indices, element, products)
    mixed_checks(data, indices, element, products)
    short_screens(element, products)
