"""Central products on 1, lambda, omega, lambda*omega followed by zeta and optional Y."""

from collections import Counter, defaultdict
from functools import cache
from itertools import product
from math import prod
from random import Random

from flint import nmod_mat

from gfn_discovery_smooth_joint import kernel_axis, signed_table
from gfn_discovery_smooth_quadratic import scales
from gfn_discovery_thirteen_binary import BANK, roots
from gfn_discovery_thirteen_dictionary import evaluate, form, units, weights
from gfn_discovery_thirteen_fold import apply, direct, lines, matrix, middles, prepare


SEED = 20261221993
COUNTS = {
    "tensor": (8, 27, 57), "eight": (8, 24, 60), "lambda": (8, 26, 54),
    "separate": (16, 70, 146), "twice": (16, 64, 152), "joint": (16, 60, 156),
    "scaled": (16, 60, 156),
}


def tensor(row):
    if len(row) == 1:
        return list(row)
    half = len(row)//2
    left = tensor(row[:half])
    right = tensor(row[half:])
    return left+right+[x+y for x, y in zip(left, right)]


def eight(row):
    a, b = evaluate(row[:4]), evaluate(row[4:])
    return list(a)+list(b)+[x+y for x, y in zip(a, b)]


def separate(row, unit, inner):
    rotated = [unit*x for x in row[8:]]
    plus = [x+y for x, y in zip(row[:8], rotated)]
    minus = [x-y for x, y in zip(row[:8], rotated)]
    return inner(plus)+inner(minus)


def split_lambda(row, root):
    plus, minus = [], []
    for a, b in zip(row[::2], row[1::2]):
        x = root*b
        plus.append(a+x)
        minus.append(a-b-x)
    return tensor(plus)+tensor(minus)


def joint(row, delta, unit, p, scaled):
    """Unnormalized simultaneous separation at both signs of I and sqrt(5)."""
    branches = [[], [], [], []]
    for i in range(0, 8, 2):
        a, b = row[i:i+2]
        c, d = row[i+8:i+10]
        x, z = a+a-b, c+c-d
        if scaled:
            inv = pow(delta, -1, p)
            x, y, z, t = inv*x, b, (unit*inv % p)*z, unit*d
        else:
            y, z, t = delta*b, unit*z, (unit*delta % p)*d
        even, odd = x+z, x-z
        left, right = y+t, y-t
        for branch, value in zip(branches, (even+left, even-left, odd+right, odd-right)):
            branch.append(value)
    return [v for branch in branches for v in tensor(branch)]


def projection(mode, row, p):
    delta, root, _ = scales(p)
    unit = roots(p)[1]
    if mode == "tensor":
        return tensor(row)
    if mode == "eight":
        return eight(row)
    if mode == "lambda":
        return split_lambda(row, root)
    if mode == "separate":
        return separate(row, unit, tensor)
    if mode == "twice":
        return separate(row, unit, eight)
    assert mode in ("joint", "scaled")
    return joint(row, delta, unit, p, mode == "scaled")


def joint_diagonal(moments, p, scaled):
    """Interpolate the four branches with idempotents, independently of expansion()."""
    delta = scales(p)[0]
    unit = roots(p)[1]
    out = []
    for tau, sigma in product((1, -1), repeat=2):
        root = (sigma*delta-1)*pow(2, -1, p) % p
        other = -1-root
        norm = (5 if scaled else 1)*pow(8*sigma*delta, -1, p) % p
        y = pow(tau*unit, -1, p)
        branch = []
        for j in range(0, 8, 2):
            a = moments[j]+y*moments[j+8]
            b = moments[j+1]+y*moments[j+9]
            branch.append(norm*(b-other*a) % p)
        a, b, c, d = branch
        for u, v in ((a-c, b-d), ((root-1)*c-a, (root-1)*d-b), (c, d)):
            out.extend(((u-v) % p, (-u-2*v) % p, v % p))
    return out


def joint_points(row, p, scaled):
    delta = scales(p)[0]
    unit = roots(p)[1]
    factor = 2*pow(delta, -1, p) if scaled else 2
    out = []
    for tau, sigma in product((1, -1), repeat=2):
        root = (sigma*delta-1)*pow(2, -1, p) % p
        values = []
        for j in range(0, 8, 2):
            a, b = row[j:j+2]
            c, d = row[j+8:j+10]
            values.append(factor*(a+root*b+tau*unit*(c+root*d)) % p)
        a, b, c, d = values
        out.extend(v % p for v in (a, b, a+b, c, d, c+d, a+c, b+d, a+b+c+d))
    return out


def blocks(a, b, c):
    return [list(x)+list(y) for x, y in zip(a, b)]+[list(x)+list(y) for x, y in zip(b, c)]


def octet(row):
    """The zeta-squared term is lambda*zeta - 1."""
    a, b = row[:4], row[4:]
    lb = (b[1], b[0]-b[1], b[3], b[2]-b[3])
    return blocks(form(a), form(b), form([x-y for x, y in zip(lb, a)]))


def functional(row, p):
    if len(row) == 8:
        body = octet(row)
    else:
        body = blocks(octet(row[:8]), octet(row[8:]), octet([-x for x in row[:8]]))
    return nmod_mat([[x % p for x in line] for line in body], p)


@cache
def expansion(mode, p):
    """Precompute the map from the n moments to the diagonal coefficients."""
    n = COUNTS[mode][0]
    columns = [projection(mode, x, p) for x in units(n)]
    rows = nmod_mat([[v % p for v in x] for x in columns], p).transpose()
    squares = nmod_mat([[x*y for x in row for y in row] for row in rows.tolist()], p)
    target = nmod_mat([functional(x, p).entries() for x in units(n)], p)
    # Solve a tall system once, checking every original equation afterwards.
    diagonal = (squares*squares.transpose()).solve(squares*target.transpose())
    assert diagonal.transpose()*squares == target
    if mode == "eight":
        # Independently build all three columns of the outer symmetric form.
        w = nmod_mat([[v % p for v in row] for row in weights()], p)
        out = []
        for x in units(n):
            a, b = x[:4], x[4:]
            lb = [b[1], b[0]-b[1], b[3], b[2]-b[3]]
            moments = ([u-v for u, v in zip(a, b)],
                       [q-u-v for q, u, v in zip(lb, a, b)], b)
            out.append([z for m in moments for z in (w*nmod_mat(4, 1, [s % p for s in m], p)).entries()])
        assert nmod_mat(out, p).transpose() == diagonal
    return rows, diagonal


def parameters(mode, moments, p):
    rows, diagonal = expansion(mode, p)
    values = diagonal*nmod_mat(len(moments), 1, moments, p)
    return rows, [int(x) for x in values.entries()]


def reassemble(mode, moments, p):
    rows, values = parameters(mode, moments, p)
    weighted = nmod_mat([[s*x for x in row] for s, row in zip(values, rows.tolist())], p)
    return rows.transpose()*weighted


def check_maps(rng, totals):
    for p in BANK:
        for mode, (n, _, _) in COUNTS.items():
            for moments in units(n)+[[rng.randrange(p) for _ in range(n)] for _ in range(4)]:
                expected = functional(moments, p)
                assert reassemble(mode, moments, p) == expected
                rows, values = parameters(mode, moments, p)
                x = nmod_mat(n, 1, [rng.randrange(p) for _ in range(n)], p)
                image = rows*x
                received = rows.transpose()*nmod_mat(len(values), 1,
                                                       [s*y for s, y in zip(values, image.entries())], p)
                assert received == expected*x
                if mode in ("joint", "scaled"):
                    scaled = mode == "scaled"
                    assert list(map(int, image.entries())) == joint_points(list(map(int, x.entries())), p, scaled)
                    exact = joint_diagonal(moments, p, scaled)
                    assert exact == values
                    damaged = [4*v % p for v in exact]
                    assert damaged != values
                    wrong = nmod_mat(len(values), 1, [s*y for s, y in zip(damaged, image.entries())], p)
                    assert rows.transpose()*wrong != expected*x
                    totals["wrong normalization"] += 1
                totals["maps"] += 1
                totals["entries"] += n*n


def signed_blocks(group, p, sectors, totals):
    """Replace all trit/quint submatrices in the independently recovered signed kernel."""
    result = []
    for index, degree, old in middles(group, sectors, p, totals):
        _, _, _, descriptors, split = next(entry for entry in sectors.values() if entry[0] == index)
        groups = defaultdict(list)
        for i, ((direction, u, v), bits) in enumerate(descriptors):
            if len(bits) == 3 and any(u) and any(v):
                trit, zeta, lam = bits
                label = (None if split else direction, u, v)
                groups[label].append(((direction, zeta, trit, lam), i))
        values = old.tolist()
        for positions in groups.values():
            indices = [j for _, j in sorted(positions)]
            modes = ("twice", "joint") if split else ("lambda", "eight")
            moments = [int(values[indices[0]][j]) for j in indices]
            target = nmod_mat([[values[i][j] for j in indices] for i in indices], p)
            assert target == functional(moments, p)
            for mode in modes:
                replacement = reassemble(mode, moments, p)
                assert replacement == target
                totals[mode] += 1
            for i, row in zip(indices, replacement.tolist()):
                for j, x in zip(indices, row):
                    values[i][j] = x
        result.append((index, degree, nmod_mat(values, p)))
    return result


def double_negative(p, totals):
    """Check the two negative binary factors on the 2 by 6 by 5 signed ring."""
    lengths = (2, 6, 5)
    for sign in (-1, 1):
        signs = (-1, -1, sign)
        axes = [kernel_axis(q, s, p) for q, s in zip((5, 13, 11), signs)]
        kernel = [prod(values) % p for values in product(*axes)]
        target = nmod_mat(60, 60, [s*kernel[i] % p for s, i in signed_table(lengths, signs)], p)
        columns = list(product(*(range(n) for n in lengths)))
        # Replace X,Y by J and +/-J*omega, where J^2=-1.
        rows = []
        groups = defaultdict(list)
        for arm, bit, tri, quint in product((-1, 1), (0, 1), lines(3, 1), lines(5, 1)):
            if any(tri[0]) and any(quint[0]):
                zeta, lam = quint[1]
                groups[arm].append(((bit, zeta, tri[1][0], lam), len(rows)))
            rows.append([int((i+j) % 2 == bit)*(-1)**((i+j)//2)*arm**j*sign**k
                         *tri[2][j % 3]*quint[2][k] % p for i, j, k in columns])
        basis = nmod_mat(rows, p)
        inv = basis.inv()
        projected = (inv.transpose()*target*inv).tolist()
        for group in groups.values():
            ids = [i for _, i in sorted(group)]
            assert len(ids) == 16
            assert all(not projected[i][j] for i in ids for j in range(60) if j not in ids)
            moments = [int(projected[ids[0]][j]) for j in ids]
            replacement = reassemble("joint", moments, p)
            for i, row in zip(ids, replacement.tolist()):
                for j, value in zip(ids, row):
                    projected[i][j] = value
            totals["double negative cores"] += 1
        assert basis.transpose()*nmod_mat(projected, p)*basis == target


def run():
    rng = Random(SEED)
    totals = Counter()
    check_maps(rng, totals)
    for p in BANK:
        double_negative(p, totals)
    for group in ((7, 11), (11, 31), (5, 31), (13, 11)):
        sectors, basis, links = prepare(group)
        for p in BANK:
            blocks = signed_blocks(group, p, sectors, totals)
            values = [rng.randrange(p) for _ in range(prod(group))]
            row = nmod_mat(len(values), 1, values, p)
            assert apply(row, matrix(basis, p), links, blocks, p) == direct(group, values, p)
            totals["frequencies"] += len(values)
    assert totals["joint"] > 0 and totals["eight"] > 0
    print("Matched functional matrices and signed transforms", dict(totals))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable matrix checks")
    run()
