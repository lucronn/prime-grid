"""Highest-bit split of the Möbius transfer and its mixed update."""
from collections import Counter
from itertools import product
from math import comb

from quadratic_line_radius_strip_singular_grid_cmcycle import (
    closed_walks, cone, determinant, graph, mobius, mult, shift, target, traces,
)
from quadratic_line_radius_strip_singular_grid_cmfivebranch import START, step
from quadratic_line_radius_strip_singular_grid_cmraysection import rank


def representatives(rows, split):
    """Set the first selector to zero at the minus fixed point."""
    n = len(rows)//2
    choices = 0
    for x in range(n//2):
        first = int(rows[x][0][0] % n == x+n//2)
        for branch, (dest, _) in enumerate(rows[x]):
            selector = first ^ (branch & split)
            choices |= (selector ^ (dest//n)) << (dest % n)
    return choices


def blocks(rows, choices):
    n = len(rows)//2
    p, q, r, s = [], [], [], []
    for x in range(n):
        edges = rows[x+n*((choices >> x) & 1)]
        projected = [(dest % n, exponent) for dest, exponent in edges]
        selected = [(dest % n, exponent % (2*n)) for dest, exponent in edges
                    if (dest//n) ^ ((choices >> (dest % n)) & 1)]
        p.append(projected)
        q.append(selected)
        r.append([(projected[0][0], projected[0][1] % (2*n))])
        s.append([(dest, exponent) for dest, exponent in selected if dest % 2])
    qr = [[(dest, (a+b) % (2*n)) for mid, a in row for dest, b in r[mid]]
          for row in q]
    return p, qr, s


def image_dimension(rows, period):
    """Expand each cyclic group-ring entry into its binary shift matrix."""
    def expanded():
        for edges in rows:
            for bit in range(period):
                out = 0
                for dest, exponent in edges:
                    out ^= 1 << (dest*period+(bit-exponent) % period)
                yield out
    return rank(expanded())


def check_rank(qr):
    n = len(qr)
    aligned = 0
    outputs = set()
    for x in range(n//4):
        block = qr[x::n//4]
        columns = {dest for row in block for dest, _ in row}
        assert len(columns) == 2 and outputs.isdisjoint(columns)
        outputs.update(columns)
        aligned += all(len(row) != 1 for row in block)
    for period in (n//2, 2*n):
        expected = period*n//2 - aligned*n//2
        assert image_dimension(qr, period) == expected
    return aligned


def entry(row, vector, period):
    result = 0
    for dest, exponent in row:
        result ^= shift(vector[dest], exponent % period, period)
    return result


def series(p, qr, s):
    """Return the bracket divided by C_P and every row-weight derivative."""
    n = len(p)
    mixed = [0]*(n+2)
    for i, row in enumerate(s):
        for dest, exponent in row:
            if dest == i:
                mixed[1] ^= 1 << exponent
    derivatives = []
    for i in range(n):
        vector = [0]*n
        vector[i] = 1
        derivative = [0]
        for k in range(n+1):
            derivative.append(entry(p[i][:1], vector, 2*n))
            if k < n:
                mixed[k+2] ^= entry(qr[i], vector, 2*n)
                vector = [entry(row, vector, 2*n) for row in p]
        derivatives.append(derivative)
    return mixed, derivatives


def first_failure(mixed, derivatives, odd_only=False):
    n = len(derivatives)
    vectors = [0]*(n+1)
    for degree in range(1, n+2):
        if odd_only and degree % 2 == 0:
            continue
        for i, column in enumerate(derivatives+[mixed]):
            vectors[i] = (vectors[i] << (2*n)) | column[degree]
        dimension = rank(vectors[:-1])
        if rank(vectors) > dimension:
            return degree, dimension
    return None, dimension


def lifted_det(p):
    """Pad by isolated states so determinant uses the full group width."""
    return determinant(p+[[] for _ in p])


def correction(det, mixed):
    n = (len(det)-1)//2
    out = [0]*len(det)
    mask = (1 << (2*n))-1
    for i, value in enumerate(det[:n+1]):
        folded = (value & mask) ^ (value >> (2*n))
        if folded:
            for j in range(1, n+2-i):
                term = mult(folded, mixed[j], 2*n)
                out[i+j] ^= term | (term << (2*n))
    return out


def history_gauge(rows, length):
    """Use the shortest cyclic lag or an unconditional older plus."""
    n = len(rows)//2
    h = n.bit_length()-1
    lag = (h+1) % length if length else h+1
    if length:
        lag = min(lag, length-lag)
    states = [0]
    for _ in range(h):
        states = [rows[x][branch][0] for x in states for branch in (0, 1)]
    assert len(set(x % n for x in states)) == n
    choices = 0
    for history, state in enumerate(states):
        older = (history >> (lag-1)) & 1 if lag else 0
        if lag > h:
            older = 1
        lift = rows[0][older][0]
        for k in reversed(range(h)):
            lift = rows[lift][(history >> k) & 1][0]
        assert lift % n == state % n
        choices |= (lift//n) << (state % n)
    return choices


def marked_step(length, lag):
    index = (lag*((length+1)//2)) % length
    return min(index, length-index)


def marked_palindromes(length, lag):
    """Integer signed trees, with the low-width unit eigenvalue correction."""
    width = 1 << lag
    modulus = 4*width
    address = {target(pow(5, i, modulus), length, modulus): i for i in range(width)}
    distance = marked_step(length, lag)
    radius = length//2
    mark = wrong = signed = 0
    for word in product((1, -1), repeat=radius+1):
        center = word[0]
        node = START if center == -1 else (1, 3, 5)
        for j, sign in enumerate(word[1:], 1):
            if j == radius and center == -1:
                signed_output = step(node, -sign)[2]
            node = step(node, sign)
        u, v, x = node
        label = (4*u-3*v-x)**2//(4 if center == -1 else 20)
        bit = 1 << address[label % modulus]
        if center == -1:
            assert label == (signed_output if radius else 1)**2
            if word[distance] == -1:
                signed ^= bit
        if word[distance] == -1:
            mark ^= bit
        if word[(distance+1) % len(word)] == -1:
            wrong ^= bit
    assert mark & (((1 << (2*width))-1)//3) == signed
    return mark, wrong


def check_single_trace(h, stats):
    lag = h+1
    width = 1 << lag
    rows = mobius(lag)
    length_max = 2*lag+7
    cone_traces = closed_walks(graph(lag), length_max)
    base, _, _ = blocks(rows, history_gauge(rows, 0))
    padded = base+[[] for _ in base]
    approximate = closed_walks(padded, length_max)
    for length in range(1, 2*lag+1):
        p, _, _ = blocks(rows, history_gauge(rows, length))
        assert closed_walks(p+[[] for _ in p], length)[length] == cone_traces[length]
        stats["short"] += 1
    for length in range(1, length_max+1, 2):
        mark, wrong = marked_palindromes(length, lag)
        error = cone_traces[length] ^ approximate[length]
        assert error == mark ^ (mark << width)
        stats["odd"] += 1
        stats["slots"] += 2*width
        stats["dropped"] += error.bit_count()
        stats["shifted"] += 2*(mark ^ wrong).bit_count()


def read_signs(r, bits):
    """Read the latest sign first, descending one projective bit per step."""
    while bits >= 2:
        sign = 1 if r % 4 == 3 else -1
        yield sign
        if bits == 2:
            break
        s = cone(r, 1 << (bits+2))
        numerator = sign*((4*r-s-1)//8)
        denominator = (4*r-3*s+1)//4
        bits -= 1
        r = numerator*pow(denominator, -1, 1 << bits) % (1 << bits)


def check_pair(lag):
    length = 2*lag+51
    radius = length//2
    first, second = sorted(marked_step(length, k) for k in (lag, lag-1))
    bits = second-first+2
    assert bits == 28
    labels = []
    for gap in (lag, lag+1):
        plus = marked_step(length, gap)
        node = START
        word = []
        for j in range(1, radius+1):
            sign = 1 if j == plus else -1
            word.append(sign)
            node = step(node, -sign if j == radius else sign)
            if j == second:
                u, _, x = node
                r = u*pow(x, -1, 1 << bits) % (1 << bits)
                assert list(read_signs(r, bits)) == word[first-1:][::-1]
        labels.append(node[2])
    assert (labels[1]-labels[0]) % (1 << (lag+2)) == 1 << (lag+1)


def exact_collision():
    for radius in range(3, 12):
        length = 2*radius+1
        lag = radius
        distance = marked_step(length, lag)
        known = {}
        for word in product((1, -1), repeat=radius):
            node = START
            for sign in word:
                node = step(node, sign)
            label = node[2]
            if label in known and known[label][distance-1] != word[distance-1]:
                return length, lag, distance, label, known[label], word
            known[label] = word
    return None


def check_level(h, controls):
    n = 1 << h
    rows = mobius(h+1)
    full = determinant(rows)
    assert full == determinant(graph(h+1))
    actual = closed_walks(rows, h+1)
    for length in range(1, h+2):
        p, _, _ = blocks(rows, history_gauge(rows, length))
        assert traces(lifted_det(p), length, 4*n)[length] == actual[length]

    if n <= 8:
        counts = Counter(check_rank(blocks(rows, gauge)[1]) for gauge in range(1 << n))
        groups = n//4
        assert counts == {b: comb(groups, b)*4**b*12**(groups-b)
                          for b in range(groups+1)}
        print("N, aligned block histogram", n, dict(sorted(counts.items())))
    gauges = {"zero": 0, "aligned": representatives(rows, 0),
              "split": representatives(rows, 1)}
    for name, choices in gauges.items():
        p, qr, s = blocks(rows, choices)
        aligned = check_rank(qr)
        mixed, derivatives = series(p, qr, s)
        det = lifted_det(p)
        bracket = correction(det, mixed)
        assert [x ^ y for x, y in zip(det, bracket)] == full
        if name == "zero":
            reference = mixed
            first, dim = first_failure(mixed, derivatives)
            assert first is None or first > (h+2)//2
            print("N, first failure and rank, odd-only", n, (first, dim),
                  first_failure(mixed, derivatives, True))
        else:
            assert not mixed[1] and aligned == (n//4 if name == "aligned" else 0)
            predicted = reference.copy()
            for i, derivative in enumerate(derivatives):
                if (choices >> i) & 1:
                    predicted = [x ^ y for x, y in zip(predicted, derivative)]
            assert predicted == mixed

        trace_only = correction(det, mixed[:2]+[0]*n)
        reduced = lifted_det([[(y, w % (2*n)) for y, w in row] for row in p])
        for label, error in (
            ("drop S", trace_only),
            ("drop QR", [x ^ y for x, y in zip(bracket, trace_only)]),
            ("drop carries", [x ^ y for x, y in zip(reduced, det)]),
        ):
            for degree, value in enumerate(error):
                if value:
                    controls.setdefault(label, (n, name, degree, (value & -value).bit_length()-1))
                    break
    print("N, gauge-degree-address bits, matched power traces",
          n, len(gauges)*len(full)*4*n, h+1)


if __name__ == "__main__":
    controls = {}
    for h in (2, 3, 4, 5):
        check_level(h, controls)
    print("First missing term errors (N, gauge, degree, address)", controls)
    stats = Counter()
    for h in (2, 3, 4, 5, 6):
        check_single_trace(h, stats)
        check_pair(h+1)
    print("Trace controls", dict(stats), "adjacent pairs", 10)
    print("First exact label collision", exact_collision())
