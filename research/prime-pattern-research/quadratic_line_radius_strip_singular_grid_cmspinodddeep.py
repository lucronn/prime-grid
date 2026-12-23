"""Local isolation of odd-center rows, with no precomputed production powers."""

from collections import Counter

from quadratic_line_radius_strip_singular_grid_cmspinoddneighbor import act, basis, physical, signed
from quadratic_line_radius_strip_singular_grid_cmspinoddrows import direct_rows, dot, maps, projected_row


def valuation(n):
    assert n
    return (n & -n).bit_length()-1


def transform(matrix, vector):
    coords = basis(*(4*n for n in vector))
    out = physical(act(matrix, coords))
    assert all(x % 4 == 0 for x in out)
    return tuple(x//4 for x in out)


def adjoint(matrix, v):
    return tuple(dot(transform(matrix, unit), v)//den
                 for unit, den in zip(((1, 0, 0), (0, 1, 0), (0, 0, 1)), (2, 1, 5)))


def point(y, x, z, k):
    target = 2*y*y-x*x-2*z*z
    w = 1
    for bit in range(2, k):
        if (5*w*w-target) >> (bit+1) & 1:
            w += 1 << bit
    assert (5*w*w-target) % (2 << k) == 0
    return z, x, w


def check_hits(m, row, rival, rotated, y, x, k, conic, stats):
    t, beta, s = rotated
    delta = m*m-beta
    assert 0 < delta < 2*m*m and dot(rotated, rotated) == m**4
    assert beta == dot(row, rival)
    level = valuation(delta)
    if level >= 2*k-1:
        stats["outside bound"] += 1
        return
    classes = {}
    for z, _, w in conic:
        if (2*t*z+5*s*w-delta*x) % (1 << k):
            continue
        stats["hits"] += 1
        stats["high valuation"] += level >= k
        det = 10*(t*w-s*z)
        assert det*det == 10*((m**4-beta**2)*(2*z*z+5*w*w)-(2*t*z+5*s*w)**2)
        expected = 20*delta*((m*m+beta)*y*y-m*m*x*x)
        assert (det*det-expected) % (1 << (level+3)) == 0
        assert level % 2 == 0
        e = level//2
        assert valuation(det) == e+1
        assert (row[1]-rival[1]) % (1 << e) == 0
        sign = (det >> (e+1)) % 4
        residue = z % (1 << max(0, k-e-2))
        assert classes.setdefault(sign, residue) == residue
    stats["pairs"] += 1


def isolate(m, matrix, row, rows, rotated, y, x, stats):
    k = 24
    for z in range(1, 1024, 4):
        v = point(y, x, z, k)
        if any((dot(r, v)-m*m*x) % (1 << k) == 0 for r in rotated):
            stats["extra tries"] += 1
            continue
        coords = adjoint(matrix, v)
        assert transform(matrix, coords) == tuple(m*m*i for i in v)
        inv = pow(signed(m), -1, 1 << k)
        source = tuple(c*inv % (1 << k) for c in coords)
        assert all(i % 4 == 1 for i in source)
        assert (dot(source, source)-2*y*y) % (1 << k) == 0
        hits = [r for r in rows if (dot(r, source)*inv-x) % (1 << k) == 0]
        assert hits == [row]
        stats["isolated"] += 1
        return
    raise AssertionError("No private point among tested coordinates")


def replay(samples):
    stats = Counter()
    for m in samples:
        for y, x, k in ((2, 1, 4), (2, 5, 6), (4, 1, 7), (1 << 20, 117, 8)):
            kind = y//2 % 2
            rows = set(direct_rows(m, kind))
            matrices = {projected_row(a): a for a in maps(m, kind)}
            assert set(matrices) == rows
            conic = [point(y, x, z, k) for z in range(1, 1 << k, 4)]
            for row, matrix in matrices.items():
                coords = []
                for rival in rows-{row}:
                    rotated = transform(matrix, rival)
                    check_hits(m, row, rival, rotated, y, x, k, conic, stats)
                    coords.append(rotated)
                isolate(m, matrix, row, rows, coords, y, x, stats)
    print("Multipliers and counts", samples, dict(stats))
    assert stats["high valuation"] and stats["hits"] > stats["high valuation"]


def budget():
    m_bits, k = 110745324, 166490620
    assert 2*m_bits+1 < 2*k-1 and m_bits+1 < 1 << 27
    assert all((e+1)**8 <= 16**8*2**e for e in range(32))
    assert 34**8 < 2*33**8
    exponent = 27+2+1022+5+5*m_bits//4-k
    assert exponent == -28057909
    print("Log2 upper bound on conditional collision fraction", exponent)


if __name__ == "__main__":
    replay((3, 7, 9, 11))
    replay((13, 21, 27, 49))
    budget()
