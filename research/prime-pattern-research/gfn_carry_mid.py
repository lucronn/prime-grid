"""Propagate signed forward magnitudes along the physical middle trees."""

from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

import numpy as np

import gfn_carry_center as columns
import gfn_carry_center_back as back
import gfn_half_fold_check as half
from gfn_five_sources import _replace
from gfn_skip_front_map import COMPILER, LAYOUT
from gfn_skip_layers import FIELDS, K, ORDER, R, layers
from gfn_skip_middle_cut import root


def residuals(q):
    """Build encoded magnitudes in bit-reversed order, then orient each split."""
    w = root(q, ORDER)
    n = ORDER//2
    powers = np.ones(n, dtype=np.int64)
    for depth in range(18):
        span = 1 << depth
        factor = pow(w, n//(2*span), q)
        powers[span:2*span] = powers[:span]*factor % q
    rem = powers*R % q
    errors = np.minimum(rem, q-rem)
    for depth in range(9, 18):
        span = 1 << depth
        part = errors[span:2*span]
        # Only the magnitude matters. An encoded sign change gives the same error.
        part.reshape(-1, 4)[:, 2:] = part[::-1].reshape(-1, 4)[:, 2:].copy()
    return errors


def terminal(q, bound):
    """Finish the signed octet, its division, and the original inverse."""
    x = half.folded_bound(bound, q)
    raw = max(half.raw_bounds(q, x, 0xff))
    z = (q*(R//2)+x*(q//2))//R
    assert max(8*x*x, x*x+7*x*z)+q*(R//2) < 1 << 63
    if q >= FIELDS[5]:
        prefix = K//2+2*abs(q-K)
        joined = (q*(R//2)+prefix*(q//2))//R
        assert max(prefix+raw, 2*joined) < R//2
        join = 3*prefix
    else:
        join = raw+half.folded_bound(raw, q)
    assert join < R//2 and max(q-K, 2*(K-q)) < q//4
    inverse = layers(q, True)
    assert max(inverse) < R//2
    assert 4*((q*(R//2)+inverse[-1]*(q//2))//R) <= 3*q
    return x, raw, join, max(inverse)


def paths(q, errors, initial, *, reset=True):
    """Share all mask prefixes. Record each failed depth and number of bad nodes."""
    states = {0: (initial, [initial], [])}
    for depth in range(9, 18):
        span = 1 << depth
        e = errors[span:2*span]
        if depth == 17:
            e = e.max()
        children = {}
        for mask, (parent, peaks, failures) in states.items():
            if depth in (9, 17) or (reset and depth == 13):
                bound = peaks[-1]
            else:
                bound = parent.repeat(2)
            product = bound*e
            rounded = (q*(R//2)+product)//R
            if depth%2:
                biased = q+max(q-K, 2*(K-q))+(product+R-1)//R
                centered = K//2+2*abs(q-K)+rounded
                options = [(mask, biased), (mask | (1 << ((depth-9)//2)), centered)]
            else:
                options = [(mask, bound+rounded)]
            for key, values in options:
                peak = int(values.max())
                bad = failures
                if peak >= R//2:
                    bad = failures+[(depth, peak, int(np.count_nonzero(values >= R//2)))]
                children[key] = values, peaks+[peak], bad
        states = children
    return {mask: (peaks, failures) for mask, (_, peaks, failures) in states.items()}


def ranges():
    variants = ("uniform biased", "physical biased", "physical centered")
    rows = {key: {} for key in variants}
    for q in FIELDS:
        errors = residuals(q)
        entries = (layers(q, False)[9], columns.walk(q, 0)[8], columns.walk(q, 15)[8])
        for key, initial in zip(variants, entries, strict=True):
            rows[key][q] = (paths(q, errors, initial), paths(q, errors, initial, reset=False))
    for key, records in rows.items():
        for index, label in enumerate(("reset", "connected")):
            valid = set(range(32))
            for q, pair in records.items():
                for mask, (peaks, failures) in pair[index].items():
                    if failures:
                        valid.discard(mask)
                        if mask == 31:
                            print("Full failures", key, label, q//ORDER, failures)
                    else:
                        terminal(q, peaks[-1])
            most = max(mask.bit_count() for mask in valid)
            best = sorted(mask for mask in valid if mask.bit_count() == most)
            print(key, label, "passed", len(valid), "best", best)
            if index and key.startswith("physical"):
                assert len(valid) == 32
                full = [pair[index][31][0] for pair in records.values()]
                print("Depths 8..17", *map(max, zip(*full, strict=True)))
                checks = [terminal(q, peaks[-1]) for q, peaks in zip(FIELDS, full, strict=True)]
                print("Octet, raw, join, inverse", *map(max, zip(*checks, strict=True)))
    return {q: pair[1][31][0] for q, pair in rows["physical centered"].items()}


def overflow(q, depth, group, limit):
    """Find true overflows in a relaxed two-layer box, with exact root products."""
    def product(index, y):
        span = 1 << (index.bit_length()-1)
        if index & 2:
            w, t = encode(3*span-1-index)
            w, t = -w, -t
        else:
            w, t = encode(index)
        return w*y-q*((t*y+R//2)//R)

    def encode(index):
        exponent = int(f"{index:018b}"[::-1], 2)
        return half.encode(pow(generator, exponent, q), q)

    generator = root(q, ORDER)
    child = (2 << depth)+group
    sign = 1-2*(child & 1)
    plain = -3*K//2-1
    v = plain+2*q
    ys = np.arange(limit-4095, limit+1, dtype=np.int64)
    ys = np.concatenate([ys, -ys])
    outputs = v+sign*product(child//2, ys)
    i = int(outputs.argmax())
    delta = np.arange(4096, dtype=np.int64)
    tail = product(child, outputs[i]-delta)
    j = int(np.abs(tail).argmax())
    result = int(outputs[i]+abs(tail[j]))
    assert result >= R//2 and abs(plain-j) <= limit and j < K//2
    print("Local overflow", depth, group, limit, "inputs", plain, plain-j, int(ys[i]),
          "first pair", int(outputs[i]), int(outputs[i])-j, "term", int(tail[j]), "peak", result)


def install(layout):
    """Apply the centered product to the two middle groups and final split."""
    needle = "else if constexpr ((Base==2 || Base==32) && !skip_forward)"
    assert layout.count(needle) == 2
    layout = layout.replace(needle, "else if constexpr (!skip_forward)", 1)
    for i in range(8):
        line = f"        split(x[{i}],x[{i+8}],w,q,table->first[0].quotient,false,false);"
        fold = f"        x[{i}] = half_fold(x[{i}],table->first[0].quotient);\n"
        layout = _replace(layout, line, fold+line.replace("false,false", "false,true"))
    return layout


def sources(point):
    data = back.sources(point)
    data[LAYOUT] = install(data[LAYOUT])
    return data


def host(point, caps):
    data = back.sources(point)
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        for key, source in data.items():
            (folder/key).write_text(source)
        data[LAYOUT] = install(data[LAYOUT])
        trial = _replace(data[LAYOUT], "namespace pair_transform {", "namespace centered {")
        (folder/"centered.cuh").write_text(trial)
        rows = ["{"+str(q)+",{"+",".join(map(str, peaks))+"}}" for q, peaks in caps.items()]
        (folder/"bounds.h").write_text(",\n".join(rows))
        binary = folder/"forward"
        run([*COMPILER, "-I", folder, Path(__file__).with_suffix(".cpp"), "-o", binary],
            check=True, timeout=25)
        run([binary], check=True, timeout=15)
    print(point, columns.bank.moved.fingerprint(data))


if __name__ == "__main__":
    caps = ranges()
    q = FIELDS[0]
    overflow(q, 9, 129, layers(q, False)[9])
    overflow(q, 13, 6177, caps[q][4])
    for point in ("one", "four"):
        host(point, caps)
