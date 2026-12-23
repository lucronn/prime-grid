"""Full near-boundary parity tables by dyadic descent of the uncolored row."""

from math import isqrt

from quadratic_line_radius_strip_singular_grid_nineform import log_table, residue_rows
from quadratic_line_radius_strip_singular_grid_quartet import ordinary_zero
from quadratic_line_radius_strip_singular_grid_step32 import chi, physical
from quadratic_line_radius_strip_singular_grid_transfer_pair import L, trace


def rotate(word, m, width):
    return ((word << m) & ((1 << width)-1)) ^ (word >> (width-m))


def signed_rows(width):
    """Carry c^2 in the group ring, with the odd sign bit in the node."""
    modulus = 4*width
    logs = log_table(width)
    rows = {}
    nodes = {(1, 3, 0): 1}
    edges = {}
    for k in range(1, width):
        children = {}
        out = [0, 0]
        for (x, v, parity), word in nodes.items():
            if not word:
                continue
            if (x, v) not in edges:
                branch = []
                for sign in (1, -1):
                    scale = (1-2*sign*x) % modulus
                    inv = pow(scale, -1, modulus)
                    end = (v+2*sign*x) % modulus
                    branch.append((v*inv % modulus, (4*inv-1) % modulus,
                                   logs[scale], logs[end]))
                edges[x, v] = branch
            for bit, (xx, vv, power, final) in enumerate(edges[x, v]):
                new = parity ^ (bit & k)
                negative = (new+(k+1)//2+k+1) % 2
                out[negative] ^= rotate(word, final, width)
                dest = (xx, vv, new)
                children[dest] = children.get(dest, 0) ^ rotate(word, power, width)
        nodes = children
        rows[k] = tuple(out)
    return rows


def check_small(width, rows):
    if width <= 64:
        other = residue_rows(width, width)
        for k, pair in rows.items():
            assert pair == tuple(physical(other[k], k, sign) for sign in (1, -1))
    if width == 16:
        states = [(2, 3, 1)]
        logs = log_table(width)
        for k in range(1, 15):
            out = [0, 0]
            future = []
            for a, b, c in states:
                for v in (a, -a):
                    w = b+v
                    out[int(chi(w) < 0)] ^= 1 << logs[w % (4*width)]
                    future.append((2*b, 3*c+v, c-v))
            assert rows[k] == tuple(out)
            states = future


def check_descent(width, rows, smaller):
    half = width//2
    failures = []
    wrong = 0
    for c in range(1, half):
        small = smaller[half-c]
        doubled = tuple(v | (v << half) for v in small)
        if doubled != rows[width-c]:
            assert c >= width//4
            failures.append(c)
        if c < width//4:
            off = smaller[half-c-1]
            wrong += tuple(v | (v << half) for v in off) != rows[width-c]
    assert wrong and failures
    print("Width, checked interior, wrong offset failures, first exterior failure",
          width, width//4-1, wrong, failures[0])


def prime(n):
    return n >= 2 and all(n % p for p in range(2, isqrt(n)+1))


def endpoints(k, sign):
    # The seven addresses use w=t*2^(k-1)+epsilon. The common witness
    # routine uses units of 2^(k-3), so the offset index is 4*t.
    hits = []
    for t in range(6):
        for eps in (-1, 1):
            if t == 0 and eps < 0:
                continue
            w = t*pow(2, k-1, 12)+eps
            if w % 3 and chi(w) == sign:
                hits.append(ordinary_zero(k, 4*t, eps))
    assert len(hits) in (3, 4)
    return len(hits), hits.count(False)


def target(width, rows):
    small = 256
    logs = log_table(small)
    heights = []
    selected = []
    odd_total = 0
    for c in range(1, 128):
        k = width-c
        n = 2*k+1
        if not prime(n):
            continue
        heights.append(n)
        pair = rows[small-c]
        odd = sum(v.bit_count() for v in pair)*(width//small)
        w = trace(n, 12*small, 1, 1)
        assert w*w % 16 == 9
        occupied = (pair[int(chi(w) < 0)] >> logs[w % (4*small)]) & 1
        odd_total += odd+1-2*occupied
        for sign, word in zip((1, -1), pair):
            if word & 1:
                count, open_count = endpoints(k, sign)
                selected.append((c, n, sign, prime(n+2), count, open_count))
    assert len(heights) >= 2
    margin = 2*min(heights)-max(heights)+2-2*L
    assert margin > 0
    print("Width, prime heights, exact odd cells, size slack", width, len(heights),
          odd_total, margin)
    print("c, n, chi, prime n+2, endpoints, open", selected)
    print("Signed selections, unique heights, endpoint count, open, empty",
          len(selected), len({row[1] for row in selected}), sum(row[-2] for row in selected),
          sum(row[-1] for row in selected), sum(row[-1] == 0 for row in selected))
    maximum = max(heights)
    k = (maximum-1)//2
    print("Upper proof and replay budget", [2*(2*k+20_000)*(.0066899224+t)/86400
                                            for t in (0, .001)])


if __name__ == "__main__":
    history = signed_rows(8)
    for size in (16, 32, 64, 128, 256, 512):
        current = signed_rows(size)
        check_small(size, current)
        check_descent(size, current, history)
        if size == 256:
            for depth in (29, 30):
                target(1 << depth, current)
        history = current
