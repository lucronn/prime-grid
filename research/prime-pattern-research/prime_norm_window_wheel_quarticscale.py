"""A positive-twist control with a shifted odd stream and exact operation counts."""

from decimal import Decimal
from functools import cache
from random import Random

from prime_norm_window_wheel_quarticcenter import build, evaluate, seven
from prime_norm_window_wheel_quarticnegpack import conjugate, dft, mul, power
from prime_norm_window_wheel_quarticrecheck import widths
from prime_norm_window_wheel_quartictriple import CHARGES, READ, calendar, charges, reserve
from prime_norm_window_wheel_quarticwide import bounds_for, m, q


P = 18446744069335941119
RHO = 14660075463628941689, P-12768359400648170079
GRAPH = build(seven)


def capacity():
    # Using the inferior of the two sign-specific field allocations must also
    # work at the other parity's final exponent for an all-positive comparison.
    lower = 2**128 * 999999925654 // 10**12
    panel = widths()
    assert len(panel) == 159
    worst = max((m.range_test(lower, q.START+length-1, bounds_for(v, q.IDENTITY), 6), v)
                for v, length in panel.items())
    assert worst[0] < 1
    print("sign-swapped uniform capacity load and multiplier", *worst)


def subtract(a, b):
    return (a[0]-b[0]) % P, (a[1]-b[1]) % P


def packed_positive(values, omega, shift=3):
    """Compute the cyclic square of 6N real values. The intended shift is 3."""
    n = len(values)//6
    rows = [[None]*n for _ in range(3)]
    for j in range(3*n):
        rows[j%3][j%n] = values[2*j], values[(2*j+3) % (6*n)]
    spectrum = [dft(row, omega, P) for row in rows]
    out = [[None]*n for _ in rows]
    for k in range(n//2+1):
        u = [row[k] for row in spectrum]
        u2 = evaluate(GRAPH, u, P)
        if k == n//2:
            for j in range(3):
                out[j][k] = u2[j]
            continue
        v = [conjugate(row[-k], P) for row in spectrum]
        diff = [subtract(a, b) for a, b in zip(u, v, strict=True)]
        diff2 = evaluate(GRAPH, diff, P)
        real, imag = power(omega, shift*k, P)
        alpha = mul((1+real, imag), (pow(4, -1, P), 0), P)
        delta = [mul(alpha, z, P) for z in diff2]
        for j in range(3):
            out[j][k] = subtract(u2[j], delta[j])
        if k:
            v2 = evaluate(GRAPH, v, P)
            for j in range(3):
                out[j][-k] = conjugate(subtract(v2[j], delta[j]), P)
    back = [dft(row, conjugate(omega, P), P) for row in out]
    answer = [None]*(6*n)
    for j in range(3*n):
        answer[2*j], answer[(2*j+3) % (6*n)] = back[j%3][j%n]
    return answer


def check_positive():
    rng = Random(20261220433)
    tests = outputs = controls = 0
    for n in (4, 8, 16, 32, 64):
        omega = power(RHO, (1 << 20)//n, P)
        assert power(omega, n//2, P) == (P-1, 0)
        length = 6*n
        for mode in range(4):
            row = [rng.randrange(P) for _ in range(length)]
            if mode == 0:
                row = [0]*length
                row[-1] = 1
            expected = [3*n*sum(a*row[(k-j) % length] for j, a in enumerate(row)) % P
                        for k in range(length)]
            assert packed_positive(row, omega) == expected
            assert packed_positive(row, omega, 1) != expected
            controls += 1
            tests += 1
            outputs += length
    print("positive squares, coefficients, wrong phases caught", tests, outputs, controls)


@cache
def binary(n, mode):
    """Real modular product and addition counts for one direction."""
    if n == 1:
        return 0, 0
    if n == 2:
        return {"plain": (2, 6), "scaled": (0, 6), "cyclic": (0, 4)}[mode]
    even_m, even_a = binary(n//2, mode)
    odd_m, odd_a = binary(n//4, mode)
    rotations = 3*n//2
    if mode == "scaled":
        rotations -= 2
    if mode == "cyclic":
        rotations -= 6 + 2*(n >= 8)
    return (even_m+2*odd_m+rotations, even_a+2*odd_a+3*n+rotations)


def census():
    two, three = {}, {}
    n = 1 << 18
    assert binary(n, "scaled")[0] == 4_369_068
    assert binary(n, "cyclic")[0] == 15*n+4
    print("two-field channel and eight-channel totals, products, adds, halves")
    for mode, name, products, adds, halves in [
        ("plain", "10", 10*n, 33*n, 4*n),
        ("scaled", "10", 10*n, 33*n, 4*n),
        ("scaled", "8", 8*n, 40*n, 0),
        ("scaled", "7", 7*n, 42*n, 0),
        ("cyclic", "10", 10*n+5*(3*n//2-1)-1, 33*n+12*(3*n//2-1)-1, 4*n),
        ("cyclic", "7", 30*(n//2-1)-3+14+7, 153*(n//2-1)-3+90+42, 6),
    ]:
        m, a = binary(n, mode)
        channel = 6*m+12*n+products, 6*a+adds, halves
        two[mode+name] = tuple(8*cost for cost in channel)
        print(mode, name, channel, two[mode+name])
    n *= 2
    print("three-field channel and twelve-channel totals, products, adds")
    for mode in ("plain", "scaled", "cyclic"):
        m, a = binary(n, mode)
        m = 2*m+4*n+2*n
        a = 2*a+3*n
        if mode == "cyclic":
            m += 5*(n//2-1)-1
            a += 12*(n//2-1)-1
        three[mode] = (12*m, 12*a, 0)
        print(mode, (m, a), three[mode])
    return two, three


def sensitivity(two, three):
    # Hold the nominal two-field arithmetic price fixed. Only the cost ratio
    # for this part of the square varies. Price a modular half as one addition.
    base = CHARGES[0]-READ
    plan = reserve()
    floor = Decimal(min(row[1] for row in three.values()))/two["scaled8"][1]
    assert all(row[0] > two["scaled8"][0] for row in three.values())
    print("minimum possible ratio from scaled8", floor, "ms and .8 ns years",
          base*floor*1000, calendar(plan, .8, charges(base*floor))[0])
    limit = (Decimal(two["scaled7"][1]-three["cyclic"][1]) /
             (three["cyclic"][0]-two["scaled7"][0]))
    print("scaled7 / cyclic crossover product in additions", limit)
    for ratio in (1, 2, 3, 4, 5, 8, 12):
        def cheapest(options):
            return min((ratio*m+a+h, name) for name, (m, a, h) in options.items())

        low, first = cheapest(two)
        high, second = cheapest(three)
        ms = base*high/low*1000
        years = calendar(plan, .8, charges(ms/1000))[0]
        print("product cost, two, three, relative saving, ms and years",
              ratio, first, second, f"{1-high/low:.5%}", round(ms, 7), round(years, 2))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    capacity()
    check_positive()
    sensitivity(*census())
