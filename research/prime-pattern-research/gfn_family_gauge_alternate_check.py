"""Direct squares, changed sign tables and the one-row transpose for the d14 flip."""

from collections import Counter
from random import Random

from flint import nmod_poly
import numpy as np

from gfn_family_gauge import K, LIMIT, PRIMES, R, center, errors, leaf
from gfn_family_gauge_alternate import choices, propagate, select, terminal_caps
from gfn_family_gauge_witness import product, root


def square_block(data, q, sub, swaps, ancestors):
    """Evaluate the five final levels, distinguishing a physical slot from its original root."""
    def visit(x, d, slot, original):
        w = root(q, d, original)
        if d == 17:
            return leaf(x, w, q)
        exchange = (d == 13 and ancestors[original]) or (d == 14 and swaps[original])
        if exchange:
            w = q - w
        inv = pow(w, -1, q)
        half = len(x) // 2
        children = []
        for side in (0, 1):
            sign = 1 - 2 * side
            y = [center(b + sign * inv * a if slot & 2 else a + sign * w * b, q)
                 for a, b in zip(x[:half], x[half:], strict=True)]
            children.append(visit(y, d + 1, 2 * slot + side, 2 * original + (side ^ int(exchange))))
        if d == 13:
            return w, children
        out = [None] * len(x)
        for i, (a, b) in enumerate(zip(*children, strict=True)):
            plain = a + b - (q if d in (15, 16) else 0)
            delta = a - b
            assert max(abs(plain), abs(delta)) < LIMIT
            if d == 16:
                direction = 0
                weight = pow(w, 3 if slot & 4 else -5, q)
            else:
                direction = (slot & 1) ^ int(d == 14 and bool(i & 16))
                weight = w if direction else inv
            if d != 15:
                plain -= q * (plain // K)
            weighted = product(q, weight, delta, rounded=d == 15)
            assert max(abs(plain), abs(weighted)) < LIMIT
            out[i + direction * half] = plain
            out[i + (1 - direction) * half] = weighted
        return out

    t, children = visit(data, 13, sub, sub)
    return t, children


def join(q, sub, t, children, fault=None):
    inv = pow(t, -1, q)
    g = t if sub & 1 else inv
    extra = inv * inv % q
    out = [None] * 256
    for i in range(128):
        # Missing the odd-row output exchange at d14 interchanges these two rows.
        slot = i ^ 64 if fault == "flip" and i & 16 else i
        left, right = children[0][slot], children[1][slot]
        plain = left + right - q
        delta = left - right
        assert max(abs(plain), abs(delta)) < LIMIT
        cross = 8 <= i < 16 and fault != "crossing"
        weighted = product(q, inv if cross else g, delta, rounded=True)
        if cross and not (sub & 1):
            plain = product(q, extra, plain, rounded=True)
        for side, word in enumerate((plain, weighted)):
            raw = i + 128 * (side ^ (sub & 1))
            j = (raw - (0 if fault == "reader" else 2 * (raw & 8))) % 256
            assert out[j] is None
            out[j] = word % q
    return out


def verify():
    rng = Random(202612232325)
    trials, damage = Counter(), Counter()
    for q in PRIMES:
        err = errors(q)
        result, bound, source, swaps, ancestors = select(choices(q, err, terminal_caps(q, err), 2), 2)
        assert result["failed"] == 0
        propagate(q, err, bound, source, 2)
        samples = {0, 1, 2, 3, 8191, rng.randrange(8192)}
        samples.update(int(i) for i in np.flatnonzero(ancestors))
        samples.update(int(i // 2) for i in np.flatnonzero(swaps))
        for sub in sorted(samples):
            c = pow(root(q, 13, sub), 2, q)
            gain = 32 * pow(R, -1, q) * (pow(c, -1, q) if sub & 2 else 1) % q
            edge = [-LIMIT, -q, -(q // 2), -1, 0, 1, q // 2, q, LIMIT - 1]
            for kind, data in (("dense", [rng.randrange(-q, q + 1) for _ in range(256)]),
                               ("edge", [rng.choice(edge) for _ in range(256)])):
                t, children = square_block(data, q, sub, swaps, ancestors)
                full = nmod_poly(data, q) ** 2
                target = [int((full[i] + c * full[256 + i]) * gain) for i in range(256)]
                assert join(q, sub, t, children) == target
                for fault in ("flip", "crossing", "reader"):
                    damage[fault] += join(q, sub, t, children, fault) != target
                trials[kind] += 1
    assert all(hits == trials.total() for hits in damage.values())
    print("Direct squares, coefficients, faults", trials, 256 * trials.total(), damage)


def transpose():
    memory = {}
    for lane in range(256):
        sub, col = divmod(lane, 16)
        for j in range(16):
            row = j ^ (8 * (sub & 1))
            word = 4 * (68 * sub + 17 * (row >> 2) + col) + (row & 3)
            assert word not in memory
            memory[word] = 256 * sub + 16 * ((row - (col >> 3)) % 16) + col
    loads = set()
    for warp in range(8):
        for i in range(16):
            banks = set()
            for lane in range(32 * warp, 32 * warp + 32):
                logical = lane ^ 40 if bool(lane & 8) != bool(lane & 32) else lane
                src = (logical + 2 * (logical & 8)) & 255
                word = 4 * (68 * i + 17 * (src >> 6) + (src & 15)) + ((src >> 4) & 3)
                assert memory[word] == 256 * i + logical
                banks.add(word % 32)
                loads.add(word)
            assert len(banks) == 32
    assert len(loads) == len(memory) == 4096
    print("Distinct words, full-bank reads", len(loads), 8 * 16)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable verification assertions")
    transpose()
    verify()
