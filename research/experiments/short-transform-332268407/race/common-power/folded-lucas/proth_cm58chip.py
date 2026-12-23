"""Evaluate affine unit masks with at most one quadratic by modular rank tests."""

from itertools import product
from math import gcd, prod
from random import Random
from time import process_time

from flint import arb, ctx


class Split(Exception):
    """The rank test exposed a nontrivial coprime partition of the modulus."""


def rank(rows, n):
    """Common rank modulo every prime of n, splitting only on a separating pivot."""
    a = [list(row) for row in rows]
    if not a:
        return 0
    height = 0
    for col in range(len(a[0])):
        for j in range(height, len(a)):
            value = a[j][col] % n
            if value == 0:
                continue
            g = gcd(n, value)
            if g > 1:
                while True:
                    h = gcd(n, g*g)
                    if h == g:
                        break
                    g = h
                if g == n:
                    continue
                raise Split(g)
            a[j], a[height] = a[height], a[j]
            inv = pow(value, -1, n)
            for i in range(height+1, len(a)):
                step = a[i][col]*inv % n
                a[i] = [(z-step*w) % n for z, w in zip(a[i], a[height])]
            height += 1
            break
    return height


def stationary(n, H, b, c, rows):
    """Parity of the points with Q nonzero on the simultaneous affine equalities."""
    a = [row[:-1] for row in rows]
    right = [-v for v in b]+[row[-1] for row in rows]
    matrix = [list(row)+[v[i] for v in a] for i, row in enumerate(H)]
    matrix.extend(list(row)+[0]*len(a) for row in a)
    extended = [row+[value] for row, value in zip(matrix, right)]
    r = rank(matrix, n)
    if rank(extended, n) != r:
        return 0
    return rank(extended+[right+[c]], n)-r


def evaluate(n, H, b, c, forms, splits):
    try:
        bit = 0
        for choices in product((0, 1), repeat=len(forms)):
            rows = [row for row, choice in zip(forms, choices) if choice]
            bit ^= stationary(n, H, b, c, rows)
        return bit
    except Split as exc:
        g = exc.args[0]
        splits.append(g)
        assert 1 < g < n and n % g == 0 and gcd(g, n//g) == 1
        return evaluate(g, H, b, c, forms, splits)*evaluate(n//g, H, b, c, forms, splits)


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def literal(n, H, b, c, forms):
    result = 0
    for x in product(range(n), repeat=len(b)):
        y = [dot(row, x) for row in H]
        q = dot(y, x)+2*dot(b, x)+c
        q *= prod(dot(row[:-1], x)-row[-1] for row in forms)
        result ^= gcd(q, n) == 1
    return result


def controls():
    rng = Random(2_026_121_793)
    checks = hits = ones = 0
    for d, moduli in ((1, (5, 15, 25, 45, 63, 75, 105, 175)),
                      (2, (5, 9, 15, 21, 25, 35)), (3, (3, 5, 9))):
        for n in moduli:
            for j in range(12):
                def row():
                    return [rng.randrange(-5, 6) for _ in range(d)]
                raw = [row() for _ in range(d)]
                H = [[raw[max(i, k)][min(i, k)] for k in range(d)] for i in range(d)]
                b = row()
                c = rng.randrange(-4, 5)
                forms = [row()+[rng.randrange(-4, 5)] for _ in range(j % 4)]
                if j == 0:
                    H, b, c = [[0]*d for _ in range(d)], [0]*d, 1
                splits = []
                result = evaluate(n, H, b, c, forms, splits)
                assert result == literal(n, H, b, c, forms)
                checks += 1
                hits += bool(splits)
                ones += result
    print("Systems, separated, odd", checks, hits, ones)


def sizes():
    with ctx.workprec(128):
        for d, b in ((256, 64), (4096, 64), (32768, 64), (65536, 32)):
            order = 2*d+1
            bits = (order*(2*b+arb(order).log()/arb(2).log())).ceil().unique_fmpz()
            y = arb(bits)*arb(2).log()
            L = 2*arb.pi()/arb(232).sqrt()
            err = 2400/y+arb(8)/(2**32-1)
            upper = (arb(4)/2**17).exp()*y*L*(arb.const_euler()+err).exp()
            cap = upper/(arb("8.6586269641")*arb("1.4008726"))
            prior = arb("1.78825")/13_880_821
            proba = 1-(1-prior*cap)**12+arb(528)/(2**64-1)
            print("Dimension, height, bits, ceiling percent", d, b, bits, (100*proba).str(11))


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    controls()
    sizes()
    print("Total CPU", process_time()-start)
