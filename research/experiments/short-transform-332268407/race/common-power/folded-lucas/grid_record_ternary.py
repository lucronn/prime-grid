"""Compress both branches of the signed sphere into its order-three rotation orbits."""
from hashlib import sha256
from math import isqrt
from time import process_time

from flint import ctx, fmpz
import numpy as np

from grid_record_level7_sphere import trace_power
from grid_record_ternary_center import D, E
from grid_run_theta import odd_pairs
from grid_shift_proof import root
from grid_sphere_tree import viewer
from grid_thirteen_bands import fractions, X
from grid_thirteen_certificate import pair_factor
from mersenne_grid_selection import LAST, WIDTH

M = D//2


def absolute(x, q):
    return min(x % q, -x % q)


def graph(h):
    """A rotation orbit is a vertex. Each of its three terms exchanges x and z."""
    assert h >= 2
    q = 3**h
    step = q//3
    units = range(1, q//2+1)
    roots = {n*n % q: n for n in units if n % 3}
    assert len(roots) == step
    states = [(x, y) for x in roots.values() for y in range(step//2+1)]
    index = {v: i for i, v in enumerate(states)}
    swaps, groups, squares = [], [], []
    inv = pow(2, -1, q)
    for i, (x, y) in enumerate(states):
        square = (8-x*x-3*y*y) % q
        squares.append(square)
        swaps.append(index[roots[square], y])
        orbit = [i]
        for s in (-1, 1):
            a = absolute((s*x+3*y)*inv, q)
            b = absolute((s*x-y)*inv, step)
            orbit.append(index[a, b])
        groups.append(tuple(sorted(orbit)))
    vertices = sorted(set(groups), key=lambda g: (len(set(g)), g))
    assert all(swaps[j] == i for i, j in enumerate(swaps))
    assert all(groups[j] == g and squares[j] == squares[g[0]]
               for g in vertices for j in g)
    ids = {v: i for i, v in enumerate(vertices)}
    edges = np.array([[ids[groups[swaps[j]]] for j in g] for g in vertices])
    values = np.array([squares[g[0]] for g in vertices])
    assert len(vertices) == step + step*(step-3)//6
    assert all(len(set(g)) == 2 for g in vertices[:step])
    assert all(len(set(g)) == 3 for g in vertices[step:])
    # The singular rows reduce to a permutation of their y=0 representatives.
    for i, g in enumerate(vertices[:step]):
        single, = [j for j in g if g.count(j) == 1]
        assert states[single][1] == 0
        other = ids[groups[swaps[single]]]
        assert other < step and (values[other]+values[i]) % q == 8
    s = index[2, 1]
    assert squares[s] == 1
    assert groups[swaps[s]] == groups[index[2, 0]]
    return edges, values, ids[groups[s]]


def gather(edges, source):
    # Propagate the seed through rows. The regular submatrix is symmetric.
    boundary = (isqrt(24*len(edges)+9)-3)//2
    assert boundary + boundary*(boundary-3)//6 == len(edges)
    reg = np.arange(boundary, len(edges))
    inner = np.where(edges[boundary:] < boundary, len(edges), edges[boundary:])
    i, j = np.nonzero(inner < len(edges))
    pairs = sorted(zip(reg[i], inner[i, j], strict=True))
    assert pairs == sorted((v, u) for u, v in pairs)
    a, b, c = np.ascontiguousarray(inner.T)
    # The boundary has no edges back to the interior, and its two equal
    # outgoing edges cancel, leaving an involution.
    perm = np.bitwise_xor.reduce(edges[:boundary], axis=1)
    assert np.array_equal(perm[perm], np.arange(boundary))
    ii, jj = np.nonzero(edges[boundary:] < boundary)
    cols = edges[boundary:][ii, jj]
    assert len(cols) == len(np.unique(cols))
    state = np.zeros(len(edges)+1, np.uint8)
    state[source] = 1
    while True:
        yield state[:-1]
        following = np.empty_like(state)
        following[-1] = 0
        following[:boundary] = state[perm]
        following[cols] ^= state[ii+boundary]
        following[boundary:-1] = state[a] ^ state[b] ^ state[c]
        state = following


def projection(state, values, h, depth):
    """Group by actual N modulo 3^h, including the stationary source correction."""
    q = 3**h
    targets = (pow(4, depth, q)*(8-values[state != 0])) % q
    result = np.bincount(targets, minlength=q).astype(np.uint8) & 1
    if depth:
        result[pow(4, depth+1, q)] ^= 1
    return result


def solve(h, depth):
    edges, values, source = graph(h)
    boundary = 3**(h-1)
    bound = len(edges)-boundary+2
    a, b, c = np.ascontiguousarray(edges.T)
    target = (8-pow(4, -depth, 3**h)) % (3**h)
    f = np.random.default_rng(13).integers(0, 128, len(edges), dtype=np.uint8)
    f |= (values == target).astype(np.uint8) << 7
    samples = np.empty(2*bound, np.uint8)
    for j in range(len(samples)):
        samples[j] = f[source]
        f = f[a] ^ f[b] ^ f[c]
    # Every projected sequence has order <= bound. Form a candidate vector
    # recurrence, then prove it by testing the complete row relation.
    poly = X**0
    for i in range(8):
        extra = fractions((samples >> i) & 1)[0]
        poly = poly*extra//poly.gcd(extra)
    assert poly.degree() <= bound
    scalar = fractions(samples >> 7)[0]
    weights = X.pow_mod(depth, poly)
    relation = np.zeros(len(edges), np.uint8)
    answer = relation.copy()
    path = gather(edges, source)
    for i in range(poly.degree()+1):
        state = next(path)
        if poly[i]:
            relation ^= state
        if weights[i]:
            answer ^= state
    assert not np.any(relation)
    result = projection(answer, values, h, depth)
    scalar_weights = X.pow_mod(depth, scalar)
    check = sum(int(scalar_weights[i])*(int(samples[i]) >> 7) for i in range(scalar.degree())) % 2
    assert result[1] == check ^ int(depth > 0 and target == 4)
    print("h, signed states, vertices, row order, scalar order, odd cells, bit",
          h, boundary*(boundary+1)//2, len(edges), poly.degree(), scalar.degree(),
          int(result.sum()), int(result[1]))
    return result


def certify(n, h, base):
    """A Pocklington witness and an integer factor check decide the selected value."""
    modulus = 3**h
    assert n % modulus == 1 and 1 < n and 4*n < modulus**3
    x = pow(base, (n-1)//3, n)
    return (x*x+x+1) % n == 0 and pair_factor(n, modulus) is None


def scaled():
    rows = {}
    for m in range(14):
        e = 2*m+3
        ts = [t for t in range(1, isqrt(1 << e)+1, 2) if t % 3]
        ns = [(1 << e)-t*t for t in ts]
        hits = [n for n in ns if odd_pairs(n)]
        rows[m] = hits
        if e == 19:
            assert np.array_equal(viewer(e, ts), [bool(fmpz(n).is_prime()) for n in ns])
    checked = 0
    for h in range(2, 7):
        edges, values, source = graph(h)
        path = gather(edges, source)
        q = 3**h
        for m, hits in rows.items():
            predicted = projection(next(path), values, h, m)
            actual = np.zeros(q, np.uint8)
            for n in hits:
                actual[n % q] ^= 1
            assert np.array_equal(predicted, actual)
            checked += q//3
    print("Independent residue checks", checked)
    # The recovery step only reads the odd parent and its three possible refinements.
    m, e = 8, 19
    edges, values, source = graph(6)
    state = next(s for j, s in enumerate(gather(edges, source)) if j == m)
    row = projection(state, values, 6, m)
    children = row[1::243]
    assert children.tolist() == [1, 0, 0]
    q = 3**6
    t = root(e, q)
    if t % 2 == 0:
        t -= q
    assert abs(t) < isqrt(1 << e) < 2*q-abs(t)
    n = (1 << e)-t*t
    witness = next(a for a in range(2, 50) if certify(n, 6, a))
    assert fmpz(n).is_prime() and n == 336799 and witness == 2
    y, x = divmod(LAST-n, WIDTH)
    assert (x, y) == (7255, 16373)
    print("Grid coordinates", (x, y), (WIDTH-1-x, WIDTH-1-y))
    print("Parent, child bits, t, N, witness", 1, children.tolist(), t, n, witness)


def main():
    ctx.threads = 1
    start = process_time()
    assert fmpz(D).is_prime() and E == 2*M+3
    assert (pow(2, E, 9)-trace_power(1, 1, D, 9)**2) % 9 == 7
    scaled()
    previous = np.zeros(3, np.uint8)
    for h in range(2, 7):
        result = solve(h, M)
        assert np.array_equal(result.reshape(3, -1).sum(axis=0) % 2, previous)
        previous = result
    assert result[1::243].tolist() == [0, 0, 1]
    print("Children of N = 1 mod 243", result[1::243].tolist())
    assert sha256(result).hexdigest() == "8446c780b04fec78ac30fadcc157dee48fe69465608c5698dd08472e4e8d7d3a"
    print("SHA-256", sha256(result).hexdigest())
    print("CPU seconds", round(process_time()-start, 3))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()
