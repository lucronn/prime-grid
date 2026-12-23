"""Check the one-inclusion simulation of adaptive sign questions."""

from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import comb, gcd


def constants():
    half_bits = 83048410
    a = 7500000
    c = 4*a-192
    z = (half_bits-2*a-64)*a//(2*(a+6))
    assert z == 34024145 and z >= 4*a
    assert F(72, 100)*5 < 4
    # For h>=1 bound |t_q| by 6^h/q, the addition by 20^h/q.
    assert 6+20 < 64 and 5*F(4, 2**84) < 1

    def band(b):
        return 2 + F(c, 2) - b*(1-F(6, a)) + max(0, 2*b+3-half_bits)

    assert max(band(2*a), band(2*z-1)) <= -82
    assert 2*z < 2**(82-54)
    error = F(141, 100)/(a*F(69314, 100000))+F(3, 2**42)+F(1, 2**60)
    control = (F(6, 5)+F(1, 2**54))*F(1782*a, 1000*z)/(1-error)
    assert control < F(47137127, 10**8)
    bound = control + F(23, 1024)
    assert bound < F(49383221, 10**8)
    assert (bound+F(5, 1000))/(1-F(12, 10**8)) < F(499, 1000)
    cases = [(0, 108690, 29998463), (8, 65000, 29900023), (15, 48300, 29994323)]
    for j, d, expected in cases:
        assert 23*(1+(12+j)*d) == expected <= c
        assert (3*1024)*2**j < 2**(12+j)
    print("bands", float(band(2*a)), float(band(2*z-1)))
    print("simulation", float(control), "with sign errors", float(bound))


def graph_edges(words, width):
    return [(x, x ^ (1 << i)) for x in sorted(words) for i in range(width)
            if not (x >> i) & 1 and x ^ (1 << i) in words]


@lru_cache(None)
def orientation(words, width, d):
    """Assign edges to endpoint copies by an augmenting path."""
    edges = graph_edges(words, width)
    owners = {}

    def place(edge, seen):
        for vertex in edge:
            for k in range(d):
                copy = vertex, k
                if copy in seen:
                    continue
                seen.add(copy)
                if copy not in owners or place(owners[copy], seen):
                    owners[copy] = edge
                    return True
        return False

    for edge in edges:
        assert place(edge, set())
    used = Counter(v for (v, k) in owners)
    assert len(owners) == len(edges) and max(used.values(), default=0) <= d
    return frozenset((v, (lo ^ hi).bit_length()-1) for (v, k), (lo, hi) in owners.items())


def all_families(stats):
    width = 3
    for support in range(1, 2**(2**width)):
        words = frozenset(x for x in range(2**width) if (support >> x) & 1)
        d = max(mask.bit_count() for mask in range(2**width)
                if len({x & mask for x in words}) == 2**mask.bit_count())
        oriented = orientation(words, width, d)
        assert len(oriented) == len(graph_edges(words, width)) <= d*len(words)
        stats["families"] += 1
        stats["edges"] += len(oriented)
    for degree in range(3):
        xs = tuple(product((-1, 0, 1), repeat=degree+1))
        for columns in ((-2, -1, 0, 1, 2, 3), (0, 0, 1, 2, -1, 2)):
            for strict in (False, True):
                traces = set()
                for x in xs:
                    scores = [sum(c * y**j for j, c in enumerate(x)) for y in columns]
                    traces.add(sum((s > 0 if strict else s >= 0) << i
                                   for i, s in enumerate(scores)))
                d = degree+1
                oriented = orientation(frozenset(traces), len(columns), d)
                assert len(traces) <= sum(comb(len(columns), i) for i in range(d+1))
                assert all(sum((t, j) in oriented for j in range(len(columns))) <= d
                           for t in traces)
                stats["polynomial traces"] += len(traces)


def sign(x, y, prefix, gate):
    history = int("1"+prefix, 2)
    if gate == 0:
        return int(x > ((3*y+history) % 7))
    return int((x-3) * ((history+y) % 3-1) > 0)


def eligible(x, y):
    return gcd(127+480*(x+7*y), 77) == 1


def correct_path(x, y):
    path = ""
    for depth in range(3):
        bit = sign(x, y, path, 0) ^ sign(x, y, path, 1)
        if (x, y, depth) == (0, 0, 1):
            bit ^= 1
        path += str(bit)
    return path


def trace(x, columns, history, gate):
    return sum(sign(x, y, history, gate) << i for i, y in enumerate(columns))


def predict(xs, columns, history, gate, training_trace, hidden):
    words = frozenset(trace(x, columns, history, gate) for x in xs)
    d = 2-gate
    tails = orientation(words, len(columns), d)
    lower = (1 << hidden)-1
    padded = (training_trace & lower) | ((training_trace & ~lower) << 1)
    other = padded | (1 << hidden)
    assert padded in words or other in words
    if padded not in words:
        return 1
    if other not in words:
        return 0
    assert ((padded, hidden) in tails) != ((other, hidden) in tails)
    return int((padded, hidden) in tails)


def rectangle(xs, ys, history, stats, outputs):
    if len(history) == 3:
        for pair in product(xs, ys):
            assert pair not in outputs
            outputs[pair] = history
        stats["leaves"] += 1
        return
    h = 4
    # Check each full list and each possible held-out index.
    for gate in range(2):
        for columns in product(ys, repeat=h):
            words = frozenset(trace(x, columns, history, gate) for x in xs)
            tails = orientation(words, h, 2-gate)
            for t in words:
                assert sum((t, j) in tails for j in range(h)) <= 2-gate
                stats["held out"] += h
    # Fix one public choice to check the adaptive rectangle recursion.
    samples = (ys[0], ys[-1], ys[len(ys)//2])
    hidden = len(history)
    groups = {}
    for x in xs:
        messages = tuple(trace(x, samples, history, gate) for gate in range(2))
        groups.setdefault(messages, []).append(x)
    for gate in range(2):
        assert len({messages[gate] for messages in groups}) <= sum(
            comb(h-1, j) for j in range(3-gate))
    for messages, block in groups.items():
        responses = {}
        for y in ys:
            columns = samples[:hidden]+(y,)+samples[hidden:]
            bits = [predict(xs, columns, history, gate, msg, hidden)
                    for gate, msg in enumerate(messages)]
            for x in block:
                for gate in range(2):
                    actual = trace(x, columns, history, gate)
                    words = frozenset(trace(t, columns, history, gate) for t in xs)
                    tails = orientation(words, h, 2-gate)
                    mistake = bits[gate] != sign(x, y, history, gate)
                    assert mistake == ((actual, hidden) in tails)
                    stats["wrong index"] += mistake != ((actual, (hidden+1) % h) in tails)
                if not eligible(x, y) or not correct_path(x, y).startswith(history):
                    stats["off promise"] += 1
            responses.setdefault(bits[0] ^ bits[1], []).append(y)
        for bit, cols in responses.items():
            rectangle(tuple(block), tuple(cols), history+str(bit), stats, outputs)


def adaptive(stats):
    xs, ys = tuple(range(7)), tuple(range(6))
    outputs = {}
    rectangle(xs, ys, "", stats, outputs)
    assert len(outputs) == len(xs)*len(ys)
    for (x, y), simulated in outputs.items():
        if not eligible(x, y):
            stats["rejected"] += 1
            continue
        truth = correct_path(x, y)
        if simulated == truth:
            stats["same"] += 1
            continue
        depth = next(i for i in range(3) if simulated[i] != truth[i])
        prefix = truth[:depth]
        decoded = sign(x, y, prefix, 0) ^ sign(x, y, prefix, 1)
        if decoded != int(truth[depth]):
            assert (x, y, depth) == (0, 0, 1)
            stats["model divergence"] += 1
        else:
            assert decoded != int(simulated[depth])
            stats["simulation divergence"] += 1
    assert stats["wrong index"] and stats["off promise"]
    assert stats["model divergence"] and stats["simulation divergence"]


if __name__ == "__main__":
    constants()
    stats = Counter()
    all_families(stats)
    adaptive(stats)
    print(dict(stats))
