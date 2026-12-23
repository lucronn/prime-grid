"""Shared ternary sphere rotations, folded histograms and an exact long jump."""

from math import isqrt
from random import Random
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz, nmod_poly

from grid_sphere_threeproof import K, S, lift
from grid_sphere_traceodd import apply


def fold(value, modulus):
    return min(value % modulus, -value % modulus)


def rotations(x, t, y):
    """Choose t ≡ 2x mod 3. The active coordinate is always in slot two."""
    return (
        (x - 4 * t, 2 * x + t, 3 * y),
        (x - 4 * y, 2 * x + y, 3 * t),
        (x + 4 * y, 2 * x - y, 3 * t),
    )


def graph(depth):
    """The unit signs are normalized together. The third sign is free."""
    modulus = 3**depth

    def normalized(x, t, y):
        assert (t - 2 * x) % 3 == 0 and x % 3 != 0 and y % 3 == 0
        if x % 3 == 2:
            x, t = -x, -t
        return x % modulus, t % modulus, fold(y, modulus)

    points = [normalized(5, 1, 3)]
    positions = {points[0]: 0}
    edges = []
    for point in points:
        children = []
        for triple in rotations(*point):
            child = normalized(*triple)
            if child not in positions:
                positions[child] = len(points)
                points.append(child)
            children.append(positions[child])
        edges.append(children)
    masks = [1 << fold(t, modulus) for _, t, _ in points]
    return masks, np.array(edges, dtype=np.intp)


def binary_relation(bits):
    """Fit a forward-shift polynomial, keeping any zero eigenvalue at the start."""
    current = previous = 1
    history = length = 0
    gap = 1
    for i, bit in enumerate(bits):
        history = (history << 1) | bit
        if (current & history).bit_count() % 2:
            old = current
            current ^= previous << gap
            if 2 * length <= i:
                previous, length, gap = old, i + 1 - length, 0
        gap += 1
    return nmod_poly([int(b) for b in f"{current:0{length + 1}b}"], 2)


def packed(poly):
    return int("".join(str(b) for b in reversed(poly.coeffs())), 2) if poly else 0


def incoming(edges):
    """List predecessors with multiplicity. Last index is the zero sentinel."""
    flat = edges.ravel()
    counts = np.bincount(flat, minlength=len(edges))
    slots = np.arange(len(flat)) - np.repeat(counts.cumsum() - counts, counts)
    order = flat.argsort(kind="stable")
    reverse = np.full((max(counts), len(edges)), len(edges), np.intp)
    reverse[slots, flat[order]] = order // edges.shape[1]
    return reverse


def iterate(edges, terms):
    reverse = incoming(edges)
    initial = np.zeros(len(edges) + 1, dtype=np.uint8)
    initial[0] = 1
    states = []
    for _ in range(terms):
        states.append(int.from_bytes(np.packbits(initial, bitorder="little"), "little"))
        nxt = np.empty_like(initial)
        nxt[:-1] = initial[reverse[0]]
        for row in reverse[1:]:
            nxt[:-1] ^= initial[row]
        nxt[-1] = 0
        initial = nxt
    return states


def exact_relation(states, width):
    """A proposal must cancel on the full vector before any extrapolation."""
    rng = Random(52)
    poly = nmod_poly([1], 2)
    for _ in range(12):
        mask = rng.getrandbits(width)
        candidate = binary_relation((v & mask).bit_count() % 2 for v in states)
        poly *= candidate // poly.gcd(candidate)
        if poly.degree() > len(states) // 2:
            raise ArithmeticError("Increase the number of samples")
        if apply(packed(poly), states) == 0:
            return poly
    raise ArithmeticError("Unverified recurrence")


def jump(k, relation, states, masks):
    weights = pow(nmod_poly([0, 1], 2), k - 1, relation)
    return apply(apply(packed(weights), states), masks)


def solve(depth, terms):
    start = process_time()
    masks, edges = graph(depth)
    states = iterate(edges, terms)
    generated = process_time()
    relation = exact_relation(states, len(masks))
    derived = process_time()
    residue, modulus = map(int, lift(depth))
    target = fold(residue, modulus)
    indicator = sum(1 << i for i, mask in enumerate(masks) if mask == 1 << target)
    scalar = binary_relation((v & indicator).bit_count() % 2 for v in states)
    assert not relation % scalar
    assert len(states) >= 2 * relation.degree()
    histogram = jump(K, relation, states, masks)
    assert histogram.bit_count() % 2 == 1
    print(
        "Depth, states, vector degree, special degree, target, odd classes, special bit",
        depth,
        len(masks),
        relation.degree(),
        scalar.degree(),
        target,
        histogram.bit_count(),
        (histogram >> target) & 1,
    )
    print("Histogram", hex(histogram))
    print(
        "Graph and samples, verify, readout and scalar CPU",
        generated - start,
        derived - generated,
        process_time() - derived,
    )
    return histogram


def sweep(k):
    """Enumerate one tree level with no trial branches or sign corrections."""
    if not 1 <= k <= 18:
        raise ValueError("Use a reduced tree through level 18")
    x, t, y = (np.array([v], dtype=np.int64) for v in (5, 1, 3))
    for _ in range(1, k):
        branches = rotations(x, t, y)
        x, t, y = (np.concatenate(parts) for parts in zip(*branches, strict=True))
    return x, t, y


def direct(k):
    """Independent positive lattice count without any ternary lifting."""
    bound = 5 * 9**k
    actual = set()
    for t in range(1, isqrt(bound // 2) + 1, 2):
        if t % 3 == 0:
            continue
        n = bound - 2 * t * t
        for y in range(1, isqrt(n // 2) + 1, 2):
            x = isqrt(n - 2 * y * y)
            if x * x + 2 * y * y == n:
                actual.add((x, t, y))
    return actual


def verify():
    controls = [graph(j) for j in range(1, 7)]
    reads = [iterate(rows, 8) for _, rows in controls]
    checks = triples = 0
    for k in range(1, 9):
        expected = direct(k)
        x, t, y = sweep(k)
        assert len(expected) == 3 ** (k - 1) == len(x)
        assert expected == set(zip(abs(x), abs(t), abs(y), strict=True))
        triples += len(x)
        for depth, (masks, _) in enumerate(controls, 1):
            q = 3**depth
            truth = 0
            for _, label, _ in expected:
                truth ^= 1 << fold(label, q)
            assert apply(reads[depth - 1][k - 1], masks) == truth
            checks += 3 ** (depth - 1)
    print("Integer triples and folded bits", triples, checks)


def compare():
    """Time the whole parity row, then separately time all direct prime decisions."""
    for k in (9, 11, 13):
        m = 5 * 9**k
        start = process_time()
        _x, t, _y = sweep(k)
        bits = np.bincount(np.abs(t), minlength=isqrt(m // 2) + 1) & 1
        sweep_time = process_time() - start
        assert len(t) == 3 ** (k - 1)
        labels = [v for v in range(1, len(bits), 2) if v % 3 and v % 5]
        start = process_time()
        primes = [bool(fmpz(m - 2 * v * v).is_prime()) for v in labels]
        prime_time = process_time() - start
        assert all(bits[v] for v, flag in zip(labels, primes, strict=True) if flag)
        assert not bits[::5].any()
        marked = int(bits.sum())
        start = process_time()
        survivors = [int(v) for v in np.flatnonzero(bits)]
        confirmed = [v for v in survivors if fmpz(m - 2 * v * v).is_prime()]
        combined = sweep_time + process_time() - start
        assert confirmed == [v for v, flag in zip(labels, primes, strict=True) if flag]
        print(
            "Level, labels, marks, primes, sweep / screen plus confirmation / FLINT CPU",
            k,
            len(labels),
            marked,
            sum(primes),
            sweep_time,
            combined,
            prime_time,
        )
        # Read one Hensel class from the entire row and compare against
        # testing just its members, including the sieve for multiples of five.
        for depth in (2, 5, 8):
            r, q = map(int, lift(depth))
            indices = [v for v in labels if (v % q == r or -v % q == r)]
            start = process_time()
            flags = [bool(fmpz(m - 2 * v * v).is_prime()) for v in indices]
            elapsed = process_time() - start
            odd = int(sum(bits[v] for v in indices) % 2)
            start = process_time()
            confirmed = [
                v for v in indices if bits[v] and fmpz(m - 2 * v * v).is_prime()
            ]
            combined = sweep_time + process_time() - start
            assert confirmed == [
                v for v, flag in zip(indices, flags, strict=True) if flag
            ]
            print(
                "Hensel depth, labels, primes, parity, direct / full sweep with checks CPU",
                depth,
                len(indices),
                sum(flags),
                odd,
                elapsed,
                combined,
            )


def controls():
    verify()
    compare()
    previous = 0
    for depth, terms in enumerate((6, 12, 48, 520, 4850, 44500), 1):
        hist = solve(depth, terms)
        if depth > 1:
            projected = 0
            for r in range(1, 3**depth // 2 + 1):
                if hist >> r & 1:
                    projected ^= 1 << fold(r, 3 ** (depth - 1))
            assert projected == previous
        previous = hist
    assert (S - 3) * arb(3).log() > 166096400 * arb(2).log()


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 128
    started = process_time()
    controls()
    print("Total Python CPU", process_time() - started)
