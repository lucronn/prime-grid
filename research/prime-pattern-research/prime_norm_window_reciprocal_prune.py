"""Exact local replacements for the width and height scalar transforms."""

from pathlib import Path
from random import Random
import re


WIDTH, HEIGHT = 4096, 4608
N = WIDTH*HEIGHT
LIVE = 9_227_578


def eight(x, w, p, *, padded=False):
    """Four products by constants fixed for each field and direction."""
    quarter = w*w % p
    alpha = (w+w**3)*pow(2, -1, p) % p
    beta = (w-w**3)*pow(2, -1, p) % p
    if padded:
        assert x[4:] == [0]*4
        sums = differences = x[:4]
    else:
        sums = [x[k]+x[k+4] for k in range(4)]
        differences = [x[k]-x[k+4] for k in range(4)]
    a, b, c, d = sums
    ac, bd = a+c, b+d
    da, db = a-c, b-d
    turn = quarter*db
    a, b, c, d = differences
    f, g = (bd, db) if padded else (b+d, b-d)
    y, z, rot = alpha*f, beta*g, quarter*c
    plus, minus = a+rot, a-rot
    left, right = y+z, y-z
    out = (ac+bd, plus+left, da+turn, minus+right,
           ac-bd, plus-left, da-turn, minus-right)
    return [v % p for v in out]


def three(x, z, p):
    a, b, c = x
    delta = (b-c)*z
    return [(a+b+c) % p, (a-c+delta) % p, (a-b-delta) % p]


def twisted(x, u, e, omega, p, *, inverse=False):
    """Nine inputs at b=e+512s. Include both surrounding phases."""
    w = pow(omega, -1, p) if inverse else omega
    z = pow(w, N//3, p)

    def split(index):
        high, low = divmod(index % N, WIDTH)
        return pow(w, low, p)*pow(w, WIDTH*high, p) % p

    # first[t] is reused over i, cross[i,j] is reused over all e.
    first = [split(u*(e+1536*t)) for t in range(3)]
    cross = [[split(512*i*(u+WIDTH*j)) for j in range(3)] for i in range(3)]
    final = [pow(w, WIDTH*e*k, p) for k in range(9)]
    out = [0]*9
    if inverse:
        columns = [three([x[k]*final[k] % p for k in range(j, 9, 3)], z, p)
                   for j in range(3)]
        for i in range(3):
            row = three([columns[j][i]*cross[i][j] % p for j in range(3)], z, p)
            out[i::3] = [row[t]*first[t] % p for t in range(3)]
    else:
        rows = [three([x[i+3*t]*first[t] % p for t in range(3)], z, p)
                for i in range(3)]
        for j in range(3):
            column = three([rows[i][j]*cross[i][j] % p for i in range(3)], z, p)
            out[j::3] = [column[k]*final[j+3*k] % p for k in range(3)]
    return out


def verify(p, omega):
    assert pow(omega, N, p) == 1
    assert all(pow(omega, N//d, p) != 1 for d in (2, 3))
    rng = Random(p)
    cases = 0
    for sign in (1, -1):
        w = pow(omega, sign*(N//8), p)
        matrix = [[pow(w, j*k, p) for j in range(8)] for k in range(8)]
        for padded in (False, True):
            active = 4 if padded else 8
            vectors = [[int(i == j) for i in range(8)] for j in range(active)]
            vectors += [[rng.randrange(p) for _ in range(active)]+[0]*(8-active)
                        for _ in range(20)]
            for x in vectors:
                expected = [sum(a*b for a, b in zip(x, row)) % p for row in matrix]
                assert eight(x, w, p, padded=padded) == expected
                cases += 1

    # Independent dense frequency matrix. Check its transpose with
    # negated exponents as well as the unnormalized round trip.
    pairs = [(u, e) for u in (0, 1, 7, 8, 1023, 4095) for e in (0, 1, 255, 511)]
    pairs += [(rng.randrange(WIDTH), rng.randrange(512)) for _ in range(48)]
    for u, e in pairs:
        x = [rng.randrange(p) for _ in range(9)]
        y = twisted(x, u, e, omega, p)
        assert twisted(y, u, e, omega, p, inverse=True) == [9*a % p for a in x]
        for k in range(9):
            direct = sum(x[s]*pow(omega, (e+512*s)*(u+WIDTH*k), p) for s in range(9))
            assert y[k] == direct % p
        back = twisted(x, u, e, omega, p, inverse=True)
        for s in range(9):
            direct = sum(x[k]*pow(omega, -(e+512*s)*(u+WIDTH*k), p) for k in range(9))
            assert back[s] == direct % p
    print("field, octets, twisted pairs", p, cases, len(pairs))


def counts():
    # Four binary directions over N entries. Every nonzero k in
    # column zero has phase one, including the entire second octet.
    skipped = 0
    for step in (1, 8):
        for d in range(64):
            column = d - d % step
            for k in range(1, 8):
                identity = 8*column*k % WIDTH == 0
                assert identity == (column == 0)
                skipped += identity
    assert skipped == 63
    binary = 4*N//512
    octets = 3*64*binary + 2*N//8
    twisted_rows = 2*N//9
    setup = 2*6*WIDTH
    reference = octets*5 + binary*64*14 + 2*N//8*7 + twisted_rows*36 + N + LIVE
    products = octets*4 + binary*(64*14-skipped) + 2*N//8*7 + twisted_rows*32 + setup + N + LIVE
    additions = octets*26 - N//8*10 + twisted_rows*42
    common = binary*64*14 + 2*N//8*7
    baseline = 3*octets + common + twisted_rows*30
    phase = 3*octets + common - binary*skipped + twisted_rows*15 + 2*setup
    # Octet alpha and beta are compiler literals. The quarter root
    # still comes from the device table in all four branches.
    references = (baseline, phase, baseline-2*octets, phase-2*octets)
    assert reference == 509_398_330 and products == 450_350_394
    assert additions == 1_011_351_552
    assert references == (390_070_272, 317_964_288, 324_009_984, 251_904_000)
    print("phase, exchange, octet products saved", 4*twisted_rows-setup, skipped*binary, octets)
    print("per field products, reduction, add/sub", products, f"{1-products/reference:.6%}", additions)
    print("device table references, baseline/phase/octet only/both", references)


if __name__ == "__main__":
    driver = Path(__file__).with_name("prime_norm_window_reciprocal_scalar.hpp").read_text()
    fields = re.findall(r"target\.emplace_back\(hw, src, (\d+)u, (\d+)u, mode\)", driver)
    assert len(fields) == 3
    for modulus, root in fields:
        verify(int(modulus), int(root))
    counts()
