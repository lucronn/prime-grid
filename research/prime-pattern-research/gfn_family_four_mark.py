"""Propagate a single factor (4m)^N through the fourth-power screen's right axis."""
from array import array
from contextlib import redirect_stdout
from hashlib import sha256
from itertools import chain
from pathlib import Path
from tempfile import TemporaryDirectory
from time import process_time

import gfn_discovery_sieve_joint as joint
from gfn_discovery_grid_reference import RADIX
from gfn_family_four_even import axes
from gfn_family_four_twist import HIGH, N


def recipes(table, primes):
    with redirect_stdout(None):
        graph = joint.graph((list(table), list(table.values())), primes, False)
        _, products, pairs = joint.select(graph, 1, primes)
    assert all(a*b == v for v, (a, b) in zip(table, pairs, strict=True))
    return products, pairs


def propagate(products, pairs, primes):
    """In y = a*b leave the transformed a plain and mark the raw b."""
    factors = {a*b: (a, b) for a, b in products}
    plain = {a for a, b in pairs}
    marked = {b for a, b in pairs}
    through = {}
    # Every consumer exceeds its arguments. Establish both sets of demands
    # before deciding whether a shared node needs a second copy.
    for v in sorted(factors, reverse=True):
        a, b = factors[v]
        if v in plain:
            plain.update((a, b))
        else:
            assert v in marked
            if (b in marked and a not in marked) or (a in plain and b not in plain):
                a, b = b, a
            through[v] = a, b
            marked.add(a)
            plain.add(b)
    plain.update(primes)
    assert len(factors) == len(products) == 808
    assert (len(marked), len(plain), len(marked & plain), len(through)) == (539, 385, 34, 505)
    return plain, marked, through


def build(folder):
    """Emit the archived graph layout with one extra implicit node before products."""
    if not __debug__:
        raise RuntimeError("Enable the graph checks")
    start = process_time()
    x, y = axes()
    assert len(x) == len(y) == 2675 and 20*(min(x)*min(y))**4 > HIGH
    left, right = [sorted({p for row in table.values() for p in row}) for table in (x, y)]
    seeds = left + sorted(set(right)-set(left))
    assert set(left) <= set(right) and max(seeds)**8 < RADIX
    twist_slot = len(seeds)+len(left)
    operations, terminals, transforms = [], [], []

    # Triple (u,v,k) represents (u/v)^(4N) times the kth power of the twist.
    labels = [(p, 1, 0) for p in seeds] + [(1, p, 0) for p in left] + [(1, 1, 1)]

    def multiply(i, j):
        a, b, c = labels[i]
        d, e, f = labels[j]
        return a*d, b*e, c+f

    def emit(i, j, expected):
        assert multiply(i, j) == expected
        operations.append((i, j))
        labels.append(expected)
        return len(labels)-1

    def finish(pairs, raw, converted):
        first = sorted({a for a, b in pairs})
        index = {v: len(transforms)+i for i, v in enumerate(first)}
        transforms.extend(converted[v] for v in first)
        terminals.extend((index[a], raw[b]) for a, b in pairs)

    products, pairs = recipes(x, left)
    inverse = {p: len(seeds)+i for i, p in enumerate(left)}
    for a, b in products:
        inverse[a*b] = emit(inverse[a], inverse[b], (1, a*b, 0))
    finish(pairs, inverse, inverse)
    assert len(operations) == 830
    left_count = len(transforms)

    products, pairs = recipes(y, right)
    plain, marked, through = propagate(products, pairs, right)
    forward = {p: i for i, p in enumerate(seeds)}
    scaled = {}
    for p in seeds:
        if p in marked:
            scaled[p] = emit(forward[p], twist_slot, (p, 1, 1))
    assert len(scaled) == 22
    for a, b in products:
        v = a*b
        if v in plain:
            forward[v] = emit(forward[a], forward[b], (v, 1, 0))
            if v in marked:
                scaled[v] = emit(forward[v], twist_slot, (v, 1, 1))
        else:
            first, second = through[v]
            scaled[v] = emit(scaled[first], forward[second], (v, 1, 1))
    assert forward.keys() == plain and scaled.keys() == marked
    finish(pairs, scaled, forward)

    expected = [(1, v, 0) for v in x] + [(v, 1, 1) for v in y]
    assert all(multiply(transforms[i], j) == label
               for (i, j), label in zip(terminals, expected, strict=True))
    shape = dict(count=len(x), seeds=len(seeds), left=len(left), steps=len(operations),
                 transforms=len(transforms), left_transforms=left_count, twist_slot=twist_slot,
                 two_slot=seeds.index(2), five_slot=seeds.index(5))
    assert tuple(shape.values()) == (2675, 82, 77, 1672, 699, 358, 159, 0, 1)
    body = array("I", chain(seeds, x, y, *operations, *terminals, transforms)).tobytes()
    digest = sha256(body).hexdigest()
    assert len(body) == 80700
    assert digest == "c8ce4f692b40965ca898221d9168c254bc11d8d42fb39cf4610426286c819c24"
    print("Graph shape", shape)
    print("Marked bytes, SHA256, CPU seconds", len(body), digest, process_time()-start)
    header = "".join(f"constexpr U {name} = {value};\n" for name, value in shape.items())
    (folder/"twist_shape.hpp").write_text(header)
    return body, list(x), list(y)


def verify(body, x, y):
    """Read the packed stream and compare every terminal against direct integer powers."""
    words = array("I")
    words.frombytes(body)
    read = iter(words)
    seeds = [next(read) for _ in range(82)]
    assert [next(read) for _ in range(len(x)+len(y))] == x+y
    products = [(next(read), next(read)) for _ in range(1672)]
    ends = [(next(read), next(read)) for _ in range(5350)]
    converted = list(read)
    assert len(converted) == 699
    # Shallow prime and synthetic 5C controls at 74, 83 and 85 bits.
    for t, m in ((10, 1), (2**50-13, 5), (2**59-1, 5), (2**61-7, 5)):
        q = (t << 24)+1
        nodes = [pow(p, 4*N, q) for p in seeds] + [pow(p, -4*N, q) for p in seeds[:77]]
        nodes.append(pow(4*m, N, q))
        for i, j in products:
            nodes.append(nodes[i]*nodes[j] % q)
        observed = [nodes[converted[i]]*nodes[j] % q for i, j in ends]
        assert observed[:len(x)] == [pow(v, -4*N, q) for v in x]
        assert observed[len(x):] == [pow(4*m*v**4, N, q) for v in y]
        print("Verified q, multiplier and terminal powers", q, m, len(observed))


if __name__ == "__main__":
    with TemporaryDirectory() as tmp:
        verify(*build(Path(tmp)))
