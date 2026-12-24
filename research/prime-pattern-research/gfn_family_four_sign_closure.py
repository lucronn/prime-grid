"""Optimize a signed screening inventory and certify its product bill by min-cut."""

from argparse import ArgumentParser
from hashlib import sha256
from math import ceil
from pathlib import Path
from subprocess import check_call, check_output
from tempfile import TemporaryDirectory
from time import perf_counter

import numpy as np

import gfn_family_four_sign_generators as gen


DENOM = 64
FORCE = 2_000_000_000
GOALS = (3_438_353, 3_473_085, 3_507_821)
# An inversion costs at most 85 squares and 83 products. The three
# root products cancel the −3 adjustment for batched inversion.
FIXED = 18*85+21*83


def size(graph):
    return len(graph.bases)+len(graph.products)


class LadderPrices:
    """Word-product costs, including the three batch steps per rational basis."""

    rational_product = 21

    def split(self, p):
        return 813

    def rational(self, p):
        return 459

    def bill(self, left, right, tags):
        overlap = len(set(left.bases) & set(right.bases))
        products = gen.charge(left, right, len(tags))-21*overlap
        squares = 44*len(left.bases)+22*(len(right.bases)-overlap)+85
        return products, 18*squares+21*(products-squares)


def arcs_for(graph, start, basis, combine):
    """Cost of each node and the dependencies of all stored products."""
    offset = start+len(graph.bases)
    arcs = [(i, 1, basis(p)*DENOM) for i, p in enumerate(graph.bases, start)]
    for node, (left, right) in enumerate(graph.products, offset):
        arcs.append((node, 1, combine*DENOM))
        for term in (left, right):
            parent = start+abs(term)-1
            assert start <= parent < node
            arcs.append((node, parent, FORCE))
    return arcs


def incidence(directions, rational, scales, tags, tag_ids, count, prices):
    first, second = 2, 2+size(directions)
    third = second+size(rational)
    assert rational.bases[0] == 2
    charges = arcs_for(directions, first, prices.split, 42)
    ordinary = arcs_for(rational, second, prices.rational, prices.rational_product)
    charges.append((0, second, FORCE))
    # The norm product and three batch steps cost 84 when the quadratic
    # graph supplies both powers. Charge the difference only if absent.
    generators = {p: i for i, p in enumerate(directions.bases, first)}
    for i, p in enumerate(rational.bases, second):
        if p in generators:
            ordinary[i-second] = (i, 1, 84*DENOM)
            extra = prices.rational(p)-84
            assert extra >= 0
            charges.append((i, generators[p], extra*DENOM))
    costs = np.array(charges+ordinary, dtype="<u4")
    key = dict(zip(scales, rational.outputs, strict=True))
    links = []
    for node, tag in enumerate(tags, third):
        links.extend(((node, 1, 42*DENOM), (node, second+key[tag//2]-1, FORCE)))
    fixed = np.vstack((costs, np.asarray(links, dtype="<u4")))
    assert int(fixed[fixed[:, 1] == 1, 2].sum()) < FORCE

    selected = count > 0
    left = np.abs(np.asarray(directions.outputs, dtype=np.int32))+first-1
    right = np.full(int(tag_ids.max())+1, -1, dtype=np.int32)
    right[tags] = np.arange(third, third+len(tags))
    return fixed, left, right, selected, third


def optimize(data, folder, *, goals=GOALS, retention=gen.margin.RETENTION, prices=None, probes=()):
    if prices is None:
        prices = LadderPrices()
    a, b, index, s, weight, count, largest, words, live = data
    tag_ids = 2*s+(a[index] % 2 == 0)
    tags = np.flatnonzero(np.bincount(tag_ids[count > 0])).tolist()
    scales = sorted({tag//2 for tag in tags})
    directions = gen.Graph(words)
    rational = gen.Graph([gen.factors(r, largest) for r in scales])
    fixed, left, right, active, third = incidence(directions, rational, scales, tags, tag_ids, count, prices)
    nodes = third+len(tags)
    x = left[index[active]]
    y = right[tag_ids[active]]
    rates = count[active]
    assert x.min() >= 2 and y.min() >= third
    degree = np.bincount(x, weights=rates).astype(np.int64)
    sources = np.flatnonzero(degree)
    rewards = np.zeros((len(sources)+len(x), 3), dtype="<u4")
    rewards[:len(sources), 1] = sources
    rewards[len(sources):, 0] = x
    rewards[len(sources):, 1] = y
    mass = np.r_[degree[sources], rates]
    total = int(rates.sum())
    print("Nodes, arcs, live edges, live signs", nodes, len(fixed)+len(rewards), len(x), total)
    bounds = [0]*len(goals)
    binary, graph, out = (folder/name for name in ("closure", "graph.bin", "side.bin"))

    def solve(tick):
        before = perf_counter()
        assert 0 < tick and tick*int(mass.max()) < FORCE
        rewards[:, 2] = tick*mass
        with graph.open("wb") as stream:
            fixed.tofile(stream)
            rewards.tofile(stream)
        flow, cut, n, edges = map(int, check_output([binary, graph, out]).split())
        assert n == nodes and edges == len(fixed)+len(rewards) and cut == flow < FORCE
        side = np.fromfile(out, dtype=np.uint8)
        assert len(side) == n and side.max() == side[0] == 1 and not side[1]
        side = side.astype(bool)
        crossed = side[fixed[:, 0]] & ~side[fixed[:, 1]]
        price = int(fixed[crossed, 2].sum())
        assert price % DENOM == 0 and side[2+size(directions)]
        covered = int(rates[side[x] & side[y]].sum())
        assert cut == price+tick*(total-covered)
        units = FIXED+price//DENOM
        for j, goal in enumerate(goals):
            # Every tariff in this graph is a multiple of three.
            numerator = cut-tick*(total-goal)
            lower = FIXED+3*((numerator+3*DENOM-1)//(3*DENOM))
            bounds[j] = max(bounds[j], lower)
        print("Tick, signs, bill, flow, lower bounds, seconds", tick, covered, units, flow,
              *bounds, round(perf_counter()-before, 4), flush=True)
        return covered, units, side

    # A zero-coverage and a full-coverage feasible point start the chord.
    # The latter may pay for a few direction nodes without surviving edges.
    low = 0, FIXED+prices.rational(2), None
    high = total, prices.bill(directions, rational, tags)[1], None
    l_tick, h_tick = 0, 4096
    while h_tick-l_tick > 1:
        slope = (high[1]-low[1])*DENOM/(high[0]-low[0])
        tick = max(l_tick+1, min(h_tick-1, round(slope)))
        current = solve(tick)
        assert low[0] <= current[0] <= high[0]
        if current[0] < goals[-1]:
            low, l_tick = current, tick
        else:
            high, h_tick = current, tick
    assert high[2] is not None and low[2] is not None
    for tick in probes:
        solve(tick)
    print("Certified bracket", l_tick, h_tick, *bounds, high[1])
    side = high[2]
    seen = np.zeros(len(words), dtype=bool)
    used = side[x] & side[y]
    seen[index[active][used]] = True
    assert (seen <= side[left]).all()
    rows = np.flatnonzero(seen)
    keep = np.zeros(len(count), dtype=bool)
    keep[active] = used
    stock = tuple(int(count[keep & (weight == k)].sum()) for k in range(3))
    assert sum(stock) == high[0]
    projected = tuple(int(n*retention) for n in stock)
    assert sum(projected) >= ceil(gen.F(1_545_853*101, 100))
    chosen = np.asarray(tags)[side[third:]].tolist()
    scales = sorted({tag//2 for tag in chosen})
    left = gen.Graph([words[i] for i in rows])
    right = gen.Graph([gen.factors(t, largest) for t in scales])
    products, units = prices.bill(left, right, chosen)
    assert units == high[1]
    print("Signed stock, projected, digest of geometry mask", stock, projected, sha256(keep.tobytes()).hexdigest())
    print("D, S, tags, split bases/products, rational bases/products, shared primes", len(rows),
          len(scales), len(chosen), len(left.bases), len(left.products), len(right.bases),
          len(right.products), len(set(left.bases) & set(right.bases)))
    return gen.panel(products, a, b, index, s, rows, scales, chosen, left, right, live)


def build(folder):
    binary = folder/"closure"
    source = Path(__file__).with_suffix(".cpp")
    check_call(["clang++", "-std=c++17", "-O3", "-Wall", "-Wextra", source, "-o", binary])
    check_call([binary, "--test"])


def selected_panel(path):
    with TemporaryDirectory() as work:
        folder = Path(work)
        build(folder)
        return optimize(gen.inventory(path), folder)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic checks")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--live", type=Path, help="Optional verified 38-bit boolean array")
    gen.replay(selected_panel(cli.parse_args().live), reuse=True)
