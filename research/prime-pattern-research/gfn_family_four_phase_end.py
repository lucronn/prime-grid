"""Exact edge prices for the last five inverse layers under geometric rescaling."""

from argparse import ArgumentParser
from collections import Counter
from contextlib import redirect_stdout
from functools import cache
from itertools import product
from pathlib import Path
from random import Random

import numpy as np

from gfn_discovery_phase_common import minimum, registers
from gfn_discovery_phase_floor import minplus, mismatch
from gfn_family_four_carry_gaps import FIXED, VARIABLE
import gfn_family_four_rootshift_native as native
from gfn_family_four_rootshift_native import RADICES
from gfn_discovery_rotated_wings import weights


BITS = (0, 1)
FIXTURES = ("balanced", "low", "high", "public")


def shift(x, step):
    """Add a root exponent while retaining the boundary coset."""
    return 32*(x//32)+(x+step) % 32


def mode(labels):
    return max(labels, key=labels.count)


def incoming(u, v, t, anchor):
    return [anchor, shift(anchor, 16), shift(u, 8*t), shift(v, 24*t)]


def outgoing(x, y, j, odd):
    return [x, shift(y, -2*j), odd*j, odd*(j+16)]


def options(labels):
    return {z for z in labels if labels.count(z) == 4-mismatch(labels)}


def check_pairing(pairs, costs, c, anchor):
    """Exhaust the relevant optimal X assignments, including all modal ties."""
    if c != 1 or anchor == 0:
        return
    winners = np.argwhere(costs == costs.min())
    assert len(winners) == 128 and costs.min() == 19
    seen = Counter()
    for i, j in winners:
        x = [*pairs[i].tolist(), *pairs[j].tolist()]
        groups = []
        for t in BITS:
            states = []
            for b in BITS:
                row = incoming(x[b], x[b+2], t, anchor)
                states.append({(v == row[2], v == row[3]) for v in options(row)})
            groups.append(list(product(*states)))
        # At layer one, the forward upper lane permutes offsets by XOR 4.
        for flip in BITS:
            if all(any(all(site[b][0] == site[b ^ flip][1] for b in BITS)
                       for site in choices) for choices in groups):
                seen[flip] += 1
                # At layer two each d must have the same product count on both lanes.
                compatible = True
                for d in BITS:
                    counts = []
                    for a in BITS:
                        k = 1+2*a+4*d
                        row = [x[2*a], shift(x[2*a+1], -4*k), 2*k, 2*(k+8)]
                        counts.append({(y != row[0])+(y != row[1]) for y in options(row)})
                    if not counts[0] & counts[1]:
                        compatible = False
                assert not compatible
    print("Even c=1 optima, matched layer one inverse/forward, matched layer two",
          len(winners), seen[0], seen[1], 0)
    assert seen == {0: 64, 1: 32}


def even(anchor):
    """Fix all layer-three phases to zero. Both outgoing edges then cost zero."""
    labels = range(0, anchor+32, 2)
    best = []
    for c in BITS:
        price = {}
        choice = {}
        for a in BITS:
            for u, v, d in product(labels, labels, BITS):
                j = 1+2*a+4*d
                targets = [u, shift(v, -4*j), 2*c*j, 2*c*(j+8)]
                price[a, u, v, d] = mismatch(targets)
                choice[a, u, v, d] = mode(targets)

        def objective(x):
            return sum(mismatch(incoming(x[b], x[b+2], t, anchor)) for b, t in product(BITS, repeat=2)) + sum(
                price[a, x[2*a], x[2*a+1], d] for a, d in product(BITS, repeat=2))

        # Meet across the two b sites. Each (a,c) has two consecutive X entries.
        pairs = np.array(list(product(labels, repeat=2)), dtype=np.int16)
        boundary = np.array([[sum(mismatch(incoming(u, v, t, anchor)) for t in BITS)
                              for v in labels] for u in labels], dtype=np.int16)
        costs = sum(boundary[pairs[:, None, b]//2, pairs[None, :, b]//2] for b in BITS)
        for a in BITS:
            side = np.array([sum(price[a, u, v, d] for d in BITS) for u, v in pairs])
            costs += side if a else side[:, None]
        check_pairing(pairs, costs, c, anchor)
        i, j = np.unravel_index(costs.argmin(), costs.shape)
        x = [*pairs[i].tolist(), *pairs[j].tolist()]
        y = [choice[a, x[2*a], x[2*a+1], d] for a, d in product(BITS, repeat=2)]
        assert objective(x) == costs.min()
        best.append((objective(x), x, y))
    return sum(k for k, _, _ in best), {(a, c): (x[2*a:2*a+2], y[2*a:2*a+2])
                                      for c, (_, x, y) in enumerate(best) for a in BITS}


def lift(x, y, a, optimum):
    """Select the omitted exponent bit on each of four labels in this cell."""
    for bits in product(BITS, repeat=4):
        u, v = [[shift(row[i], 16*bits[2*j+i]) for i in BITS] for j, row in enumerate((x, y))]
        lost = sum(u[b] != shift(v[d], 4*b*(1+2*a+4*d)) for b, d in product(BITS, repeat=2))
        if lost == optimum:
            return u, v
    raise AssertionError("lift failed")


def odd(anchor):
    """Two disjoint cosets of even powers. Project away the high bit of each exponent."""
    labels = [anchor+i for i in range(0, 16, 2)]+list(range(1, 16, 2))
    pairs = np.array(list(product(range(16), repeat=2)), dtype=np.int16)
    x, y = pairs[:, None, :], pairs[None, :, :]

    def table(function):
        full = labels+[shift(z, 16) for z in labels]
        values = np.array([[function(u, v) for v in full] for u in full], dtype=np.int16)
        assert np.array_equal(values, np.tile(values[:16, :16], (2, 2)))
        return values[:16, :16]

    first = table(lambda u, v: sum(mismatch(incoming(u, v, t, anchor)) for t in BITS))
    across = sum(first[x[:, :, b], y[:, :, b]] for b in BITS)
    left, right = np.asarray(labels)[x], np.asarray(labels)[y]
    sides = []
    for a in BITS:
        final = 0
        hits = 0
        for d in BITS:
            angle = 1+2*a+4*d
            end = table(lambda u, v: sum(mismatch(outgoing(u, v, angle+8*e, 1)) for e in BITS))
            final += end[x[:, :, d], y[:, :, d]]
            for b in BITS:
                diff = left[:, :, b]-right[:, :, d]-4*b*angle
                hit = (left[:, :, b]//32 == right[:, :, d]//32) & (diff % 16 == 0)
                hits += hit.astype(np.int16)
        center = 4-np.minimum(3, hits)
        path = minplus(center, final)
        sides.append((center, final, path, minplus(path, center.T)))
    p, q = (side[-1] for side in sides)
    costs = minplus(across, q)+minplus(p, across)
    i, j = np.unravel_index(costs.argmin(), costs.shape)
    k = np.argmin(across[i, :]+q[:, j])
    h = np.argmin(p[i, :]+across[:, j])
    cells = {}
    for a, (u, v) in enumerate(((i, h), (k, j))):
        center, final, path, _ = sides[a]
        t = np.argmin(path[u, :]+center[v, :])
        s = np.argmin(center[u, :]+final[:, t])
        for c, (xi, yi) in enumerate(((u, s), (v, t))):
            unpacked = [[labels[m] for m in pairs[index]] for index in (xi, yi)]
            cells[a, c] = lift(*unpacked, a, center[xi, yi])
    return int(costs.min()), cells


def witness(anchor):
    phases = [[0]*16 for _ in range(5)]
    lower = []
    for parity, solver in enumerate((even, odd)):
        price, cells = solver(anchor)
        lower.append(price)
        for (a, c), (xs, ys) in cells.items():
            for bit in BITS:
                phases[1][8*a+4*bit+2*c+parity] = xs[bit]
                phases[2][8*a+4*bit+2*c+parity] = ys[bit]
        for b, c, t in product(BITS, repeat=3):
            u, v = (cells[a, c][0][b] for a in BITS)
            phases[0][8*t+4*b+2*c+parity] = mode(incoming(u, v, t, anchor))
        for a, d, e in product(BITS, repeat=3):
            u, v = (cells[a, c][1][d] for c in BITS)
            j = 1+2*a+4*d+8*e
            phases[3][8*a+4*d+2*e+parity] = mode(outgoing(u, v, j, parity))
    return lower, phases


def paired():
    """32 denotes the external scale. All other entries are exponents of the 64th root."""
    return [
        [32]*16,
        [0, 1, 32, 11, 4, 5, 32, 15, 0, 3, 32, 17, 12, 15, 32, 29],
        [0, 1, 32, 11]*2+[0, 3, 32, 17]*2,
        [0, 1, 0, 25, 0, 1, 0, 1, 0, 3, 0, 27, 0, 3, 0, 3],
        [0]*16,
    ]


# An independent search permitting a separate exchange at each singleton site.
FLEXIBLE = [
    [0, 36, 36, 36, 32, 32, 48, 32, 32, 32, 32, 32, 32, 32, 48, 32],
    [0, 36, 36, 36, 32, 56, 40, 56, 0, 36, 36, 36, 32, 32, 48, 32],
    [0, 1, 36, 3, 0, 36, 10, 36, 0, 3, 36, 9, 0, 36, 14, 36],
    [0, 1, 0, 1, 0, 5, 0, 13, 0, 3, 0, 3, 0, 7, 0, 15],
    [0]*16,
]


def normalize(masks):
    return [[(i, j, max(a, b), min(a, b)) for i, j, a, b in row] for row in masks]


def network(phases, anchor):
    # Store each ratio as (power of the 64th root, power of the external coefficient).
    tags = [anchor]*32
    total = [0, 0]
    layers = []
    masks = []
    for level, row in enumerate(phases):
        stride = 16 >> level
        layer, calls = [], []
        for k, z in enumerate(row):
            group, r = divmod(k, stride)
            x = 2*group*stride+r
            y = x+stride
            exponent = stride*(1+2*int(f"{group:0{level}b}"[::-1], 2))
            factors = [(z % 32+e-tags[t] % 32, z//32-tags[t]//32)
                       for t, e in ((x, 0), (y, exponent))]
            flags = [int(a % 32 != 0 or b != 0) for a, b in factors]
            total[x % 2] += flags[0]
            total[y % 2] += flags[1]
            tags[x] = tags[y] = z
            layer.append((x, y, *factors))
            calls.append((x, y, *flags))
        layers.append(layer)
        masks.append(calls)
    assert tags == [0]*32
    return layers, masks, total


def apply(layers, q, root, coefficient, tests, inverse):
    # The forward input factor is 1/tag, while the inverse output factor is tag.
    external = coefficient if inverse else pow(coefficient, -1, q)
    data = tests.copy()
    for layer in reversed(layers) if inverse else layers:
        for i, j, left, right in layer:
            def weight(pair):
                a, b = pair
                v = pow(root, a, q)*pow(external, b, q) % q
                return pow(v, -1, q) if inverse else v

            a, b = weight(left), weight(right)
            x, y = data[:, i].copy(), data[:, j].copy()
            if inverse:
                data[:, i], data[:, j] = (x+y)*a % q, (x-y)*b % q
            else:
                data[:, i], data[:, j] = (x*a+y*b) % q, (x*a-y*b) % q
    return data


@cache
def checks(q):
    rng = Random(20261223520+q)
    root = pow(next(t for t in range(2, 128) if pow(t, q//2, q) == q-1), (q-1)//64, q)
    assert pow(root, 32, q) == q-1 and 2*q*q < 1 << 63
    points = [pow(root, 1+2*int(f"{j:05b}"[::-1], 2), q) for j in range(32)]
    tests = np.vstack([np.eye(32, dtype=np.int64),
                       [[rng.randrange(-q+1, q) for _ in range(32)] for _ in range(2)]])
    # The direct polynomial calculation uses Python integers throughout.
    ordinary = tests.astype(object)
    images = []
    for inverse in (False, True):
        matrix = np.array([[pow(w, -k if inverse else k, q) for w in points]
                           for k in range(32)], dtype=object)
        images.append(np.asarray(ordinary @ (matrix.T if inverse else matrix) % q, dtype=np.int64))
    return root, tests, images


def arithmetic(plans):
    stats = Counter()
    common = network(paired(), 32)[0]
    free = network(FLEXIBLE, 32)[0]
    for fixture in FIXTURES:
        for q in (*VARIABLE, *FIXED):
            root, tests, expected = checks(q)
            base, step = weights(q, RADICES[fixture])
            for degree in range(8):
                w = base*pow(step, degree, q) % q
                u = pow(base*w, -1, q)
                anchor = 32 if q in VARIABLE else 0
                for inverse, coefficient in enumerate((w, u)):
                    assert (pow(coefficient, 64, q) != 1) == bool(anchor)
                    assert anchor or coefficient == 1
                    stats["external" if anchor else "ordinary"] += 1
                    reference = expected[inverse]*coefficient % q
                    for layers in (plans[anchor], common, free):
                        result = apply(layers, q, root, coefficient, tests, inverse)
                        assert np.array_equal(result, reference)
                        stats["inverse" if inverse else "forward"] += result.size
                    if anchor:
                        assert np.any(result != expected[inverse])
                        stats["scale faults"] += 1
                    assert np.any(result != (-reference) % q)
                    assert np.any(result != reference[:, ::-1])
                    stats["sign and order faults"] += 2
    print("Independent evaluation", dict(stats))


def solutions():
    plans = {}
    for anchor in (0, 32):
        price, tags = witness(anchor)
        layers, _, total = network(tags, anchor)
        assert price == total == [31+int(bool(anchor)), 46]
        if not anchor:
            assert price == [minimum(p) for p in BITS]
        print("Anchor and exact parity prices", anchor, *price)
        plans[anchor] = layers
    _, masks, total = network(paired(), 32)
    rows = list(registers(masks, False))
    assert rows == list(registers(masks, True))[::-1]
    counts = [sum(site.bit_count() for site in row) for row in rows]
    assert sum(total) == 80 and sum(counts) == 40
    print("Paired masks", *("".join(map(str, row)) for row in rows), "cost", counts)
    arithmetic(plans)
    _, flexible, total = network(FLEXIBLE, 32)
    assert total == [32, 46]
    sites = normalize(flexible)
    forward = list(registers(sites, False))
    assert forward == list(registers(sites, True))[::-1]
    assert [sum(m.bit_count() for m in row) for row in forward] == [10, 8, 8, 8, 5]
    print("Free swaps, normalized masks", *("".join(map(str, row)) for row in forward))
    return masks, flexible


def treatments(masks, inverse):
    """Optimistic h, 2h, 3h radii. A skipped input requires its predecessor to have no skip."""
    all_states = np.arange(1 << 16)
    scores = np.full(len(all_states), -1000, dtype=np.int16)
    scores[0] = 0
    bits = np.array([x.bit_count() for x in range(1 << 16)], dtype=np.int16)
    if inverse:
        # Layer 4 outputs and carry exits all need treatment. Count skips on 3,2,1.
        edges = [3, 2, 1]
    else:
        edges = range(5)
    for level in edges:
        prior = [0]*32
        paid = [0]*32
        eligible = np.zeros_like(all_states)
        for k, (i, j, a, b) in enumerate(masks[level]):
            paid[i], paid[j] = a, b
            if inverse:
                prior[i] = prior[j] = 1 << k
        if not inverse and level:
            for k, (i, j, _, _) in enumerate(masks[level-1]):
                prior[i] = prior[j] = 1 << k
        receivers = masks[level-1] if inverse else masks[level]
        for k, (i, j, _, _) in enumerate(receivers):
            for wire in (i, j):
                if not paid[wire]:
                    eligible |= (((all_states & prior[wire]) == 0).astype(np.int64) << k)
        # Take the best previous plan allowing each set, then any of its subsets.
        best = np.full_like(scores, -1000)
        np.maximum.at(best, eligible, scores)
        for k in range(16):
            grouped = best.reshape(-1, 2, 1 << k)
            np.maximum(grouped[:, 0], grouped[:, 1], out=grouped[:, 0])
        scores = best+bits
    skips = int(scores.max())
    return 160-skips


def limits():
    """Relax the mask and keep only the counts of skips at adjacent levels."""
    from gfn_discovery_parity_check import output_limit
    from gfn_skip_layers import layers

    q = VARIABLE[0]
    h = q//2
    assert 4*h >= 1 << 31 and output_limit(q) < 2*h
    assert layers(q, True)[-5]+h >= 1 << 31
    inverse = max(a+b+c for a, b, c in product(range(17), repeat=3)
                  if b <= 32-2*a and c <= 32-2*b)
    assert inverse == 36
    paths = list(range(17))
    for step in range(1, 5):
        paths = [count+max(paths[:17-(count+1)//2]) for count in range(17)]
        if step == 3:
            relaxed = 16+max(paths)
    forward = max(paths)
    assert forward == 57
    print("Maximum skips by count alone, inverse, forward, relaxed entry", inverse, forward, relaxed)
    return 160-inverse, 160-forward, 160-relaxed


def schedule(path, prices):
    """Price the published control while allowing any real-valued uniform role discounts."""
    with redirect_stdout(None):
        code, timing, hashes, dispatch = native.cost.native(path)
        kernels, signature = native.modules(path, hashes)
        assert signature == native.SIGNATURE["control"]
        points, *_ = native.measure(path, "control")
    data = {}
    for role in ("pipeline1", "pipeline3"):
        key = kernels[role][0]
        routes, _, _ = native.kernel_paths(code[key], "control")
        data[role] = {k: native.tally(route, timing[key]) for k, route in routes.items()}
    assert data["pipeline1"] == data["pipeline3"]
    assert dispatch[1] == 78
    weights = data["pipeline1"]
    epochs, counts, _ = native.blocks(path)
    assert counts["F"] == counts["I"]+counts["T"] == 45056
    denominators = [[max(pair[i][j] for pair in points) for i in (0, 1)] for j in (0, 1)]
    for metric in (0, 1):
        charges = {k: w[metric] for k, w in weights.items()}
        def maximum(epoch, inverse=0, forward=0):
            cut = {"F": forward, "I": inverse, "T": inverse}
            return max(sum(n*(charges[key]-cut.get(key, 0)) for key, n in job) for job in epoch)
        raw = [maximum(ep) for ep in epochs]
        leading = sum(maximum(ep, 1) < value for ep, value in zip(epochs, raw, strict=True))
        assert leading == 140
        print("Visits" if metric == 0 else "Spacing", "interval denominators", *denominators[metric])
        for title, (inv, fwd) in prices.items():
            scale = 1 if metric == 0 else 123/48
            aggregate = 45056*(inv+fwd)*scale
            peak = 40*sum(value-maximum(ep, inv*scale, fwd*scale)
                          for ep, value in zip(epochs, raw, strict=True))
            fractions = [100*gain*(native.cost.LENGTH-1)/base for gain, base in
                         zip((aggregate, peak), denominators[metric], strict=True)]
            print(" ", title, "saved %", *(round(x, 6) for x in fractions))


def unit_prices():
    fixed, flexible = solutions()
    backward, forward, loose = limits()
    floor = {}
    for label, masks in (("fixed", fixed), ("swaps", flexible)):
        products = sum(a+b for row in masks for _, _, a, b in row)//2
        f, i = treatments(masks, False), treatments(masks, True)
        print(label, "products per lane, forward and inverse treatments per pair", products, f, i)
        assert i >= backward and f >= forward
        floor[label] = (176-products-i, 160-products-f)
    return {"inverse products only": (27, 0), "all products only": (27, 27),
            **floor, "any mask": (176-39-backward, 160-39-forward),
            "any mask, compact entry": (176-39-backward, 160-39-loose)}


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("enable the mathematical checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--control", type=Path, help="Compiled balanced_control for schedule replay")
    args = parser.parse_args()
    prices = unit_prices()
    print("Inverse and forward discounts in arithmetic units", prices)
    if args.control:
        schedule(args.control, prices)
