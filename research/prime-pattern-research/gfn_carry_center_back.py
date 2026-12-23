"""Exact root error envelopes through four inverse column depths."""

from dataclasses import replace
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

import gfn_carry_center as forward
from gfn_skip_bank_critical import PACKED_MIDDLE, packed
from gfn_skip_compact_sets import dictionary, labels
from gfn_skip_direct_critical import compare
from gfn_skip_front_map import COMPILER
from gfn_skip_layers import FIELDS, K, R, layers
from gfn_skip_weave_critical import aggregate


def joins(level):
    half = 8 >> level
    for group in range(1 << level):
        for offset in range(half):
            i = 2*half*group+offset
            yield group, i, i+half


def envelope(q, base, incoming, *, uniform=False):
    """Input and output bounds are on arguments to products, after the join."""
    bank = dictionary(q)
    plain = K//2+2*abs(q-K)
    peaks = [0]*4
    exits = [0, 0]
    for start in range(base):
        roots = [bank[index] for index in labels(base, start, True)]
        words = [None]*16
        for depth in reversed(range(4)):
            for group, i, j in joins(depth):
                if depth==3:
                    bound = incoming
                else:
                    assert words[i][0] != words[j][0]
                    bound = words[i][1]+words[j][1]
                peaks[depth] = max(peaks[depth], bound)
                w, t = roots[(1 << depth)+group]
                e = q//2 if uniform else abs(R*w-q*t)
                assert e <= q//2
                weighted = (q*(R//2)+bound*e)//R
                unweighted = bound if depth%2==0 else plain
                swap = bool(group&1)
                words[i], words[j] = (False,unweighted), (True,weighted)
                if swap:
                    words[i], words[j] = words[j], words[i]
        for kind, bound in words:
            exits[kind] = max(exits[kind], bound)
    return peaks[::-1], exits


def ranges():
    rows = []
    for uniform in (True, False):
        routes = []
        for q in FIELDS:
            start = layers(q, True)[8]
            upper, seam = envelope(q, 32, start, uniform=uniform)
            lower, final = envelope(q, 2, sum(seam), uniform=uniform)
            route = upper+lower+[sum(final)]
            routes.append(route)
            if uniform:
                continue
            assert max(route) < R//2 and min(2*seam[0], 2*final[0]) >= R//2
            assert 4*((sum(final)*(q//2)+q*(R//2))//R) <= 3*q
            rows.append((q, start, *seam, *final, layers(q, True)[12]))
        assert sum(max(row) >= R//2 for row in routes) == 2*uniform
        print("Uniform" if uniform else "Physical", *map(max, zip(*routes, strict=True)))
    return rows


def twiddle(depth, group):
    if depth == 0:
        return "header.b"
    slot = (1 << depth)+group
    return f"root{slot//2}.{'ab'[slot%2]}"


def fused_run():
    """Keep each weighted output as its delta and root until the consuming sum."""
    body = []
    words = [None]*16
    for depth in reversed(range(4)):
        first = (1 << depth)//2
        for plane in range(first, 2*first):
            body.append(f"const RootTwin root{plane} = row[{32*plane}];")
        for group, i, j in joins(depth):
            suffix = f"{depth}_{i}"
            total, plain, delta = "sum"+suffix, "plain"+suffix, "delta"+suffix
            left_minus_right = depth < 2 or group&1
            if depth == 3:
                body.append(f"const U {total} = U(x.r{i})+U(x.r{j});")
                a, b = (i, j) if left_minus_right else (j, i)
                difference = f"U(x.r{a})-U(x.r{b})"
            else:
                p, root = words[i]
                w, other = words[j]
                assert (root is None) != (other is None)
                if root is not None:
                    p, w, other = w, p, root
                    left_minus_right = not left_minus_right
                body.append(f"const U {total} = add_weighted({p},{w},{other},nq);")
                difference = f"{p}+{p}-{total}" if left_minus_right else f"{total}-{p}-{p}"
            body.append(f"const S {delta} = S({difference});")
            value = f"U(half_fold(S({total}),nq))" if depth%2 else total
            body.append(f"const U {plain} = {value};")
            p_index, w_index = (j, i) if group&1 else (i, j)
            words[p_index] = (plain, None)
            words[w_index] = (delta, twiddle(depth, group))
    for i, (name, root) in enumerate(words):
        value = f"oriented::times({name},{root},q)" if root else f"S({name})"
        body.append(f"x.r{i} = {value};")
    return "".join("        "+line+"\n" for line in body)


def install(layout):
    step = layout.index("PAIR_INLINE ColumnWords stripe_run(")
    prefix = "    if constexpr (Inverse) {\n"
    first = layout.index(prefix, step)+len(prefix)
    last = layout.index("    } else {\n", first)
    old, new = layout[first:last], fused_run()
    assert old.count("cross_inverse<") == 4 and new.count("add_weighted(") == 24
    assert old.count(" = row[") == new.count(" = row[") == 7
    return layout[:first]+new+layout[last:]


def sources(point):
    data = forward.sources(point)
    key = forward.bank.front.LAYOUT
    data[key] = install(data[key])
    return data


def host(point, caps):
    data = sources(point)
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        for key, source in data.items():
            (folder/key).write_text(source)
        lines = ["{"+",".join(map(str, row))+"}" for row in caps]
        (folder/"bounds.h").write_text(",\n".join(lines))
        binary = folder/"inverse"
        run([*COMPILER, "-I", folder, Path(__file__).with_suffix(".cpp"), "-o", binary],
            check=True, timeout=25)
        run([binary], check=True, timeout=10)
    print(point, forward.bank.moved.fingerprint(data))


def placement():
    work = packed()
    print("Sites per direction, carry sites, path, % aggregate, path, paired min/max, wins/losses")
    for sites in (8, 16, 24, 32):
        # The held inverse is part of forward setup. The first run precedes the barrier.
        cost = 16*sites
        for carry in (0, 8):
            trial = replace(work,
                            start=(work.start[0], work.start[1]-cost),
                            inverse=[v-cost for v in work.inverse],
                            forward=[v-cost for v in work.forward],
                            before_wait=tuple(v-cost//2 for v in work.before_wait),
                            read=tuple(v-cost//2 for v in work.read),
                            carry=[[v-16*carry for v in work.carry[0]]]*32)
            assert aggregate(work)-aggregate(trial) == 2*45_056*sites+65_536*carry
            assert compare((sites, carry), work, trial, PACKED_MIDDLE, PACKED_MIDDLE) == (352, 0)


if __name__ == "__main__":
    caps = ranges()
    placement()
    for point in ("one", "four"):
        host(point, caps)
