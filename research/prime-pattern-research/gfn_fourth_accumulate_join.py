"""Use a single shortened child for the six ordinary fields of the running-dot square."""
from collections import Counter
from argparse import ArgumentParser
from pathlib import Path
from random import Random
from textwrap import indent

import gfn_fourth_accumulate as running
import gfn_fourth_anchor_bound as ref
from gfn_discovery_rotated_carry import FIXED, LIMIT, ORDER, R, VARIABLE, root
from gfn_discovery_rotated_joint import FINISH, JOIN, START
from gfn_discovery_rotated_mad import WIDE
from gfn_fourth_anchor import DOTS, anchor as anchored
from gfn_five_sources import _replace
from gfn_fourth_accumulate_check import advance, finish, physical
from gfn_skip_layers import rounded


def join_loop(explicit):
    reduce_word = "scan_finish" if explicit else "oriented::finish"
    return f"""    #pragma unroll
    for (int i=0; i<8; ++i) {{
        const S u = {reduce_word}(a[i],q);
        const S v = {reduce_word}(scan_term(b[i],q),q);
        x[i] = u+v;
        x[i+8] = u-v;
    }}
"""


def variant(public, anchor, explicit):
    """Preserve the corrected branch and replace only T's chained second dot and join."""
    data = running.variant(public, anchor, explicit)
    ordinary = DOTS[len(START):]+join_loop(explicit)
    data[rounded.LAYOUT] = _replace(data[rounded.LAYOUT], indent(JOIN+FINISH, "    "),
                                    indent(ordinary, "    "))
    return data


def shared(public, *, centered=False, anchor=False):
    """Share raw products, using the simplified join wherever the children are recombined."""
    loop = join_loop(False)
    if anchor:
        assert not centered
        data = anchored(public)
        previous = """    #pragma unroll
    for (int i=0; i<8; ++i) {
        x[i] = oriented::finish(a[i]+b[i],q);
        x[i+8] = oriented::finish(a[i]-b[i],q);
    }
"""
        header = _replace(data[rounded.LAYOUT], indent(previous, "    "), indent(loop, "    "))
        data[rounded.LAYOUT] = _replace(header, DOTS, WIDE+DOTS)
        return data
    data = public.copy()
    if centered:
        loop = _replace(loop, "oriented::finish(scan_term(b[i],q),q)",
                        "half_fold(oriented::finish(b[i],q),-q)")
    replacement = ("" if centered else WIDE)+DOTS+loop
    data[rounded.LAYOUT] = _replace(data[rounded.LAYOUT], START+JOIN+FINISH, replacement)
    return data


def trials(public):
    yield "forward_join", variant(public, 0, False)
    yield "shared_join", shared(public)
    yield "centered_join", shared(public, centered=True)
    yield "anchor_join", shared(public, anchor=True)


def stage(folder):
    from gfn_discovery_match_t4 import manifest

    control = running.linked(running.panels()["public"],False)
    for name, files in trials(control):
        assert [key for key in files if files[key] != control[key]] == [rounded.LAYOUT]
        dest = folder/name
        dest.mkdir(parents=True)
        for key, text in files.items():
            (dest/key).write_text(text)
        print("Source", name, manifest(files))


def envelope(q):
    """Bound every raw partial sum, shortening, signed finish numerator and join."""
    ref.bounds(q, False)  # Includes the final fold, inverse root and carry contract.
    dot = max(ref.dot_bounds(q))
    delta = abs(R-4*q)
    high = (dot+R-1)//R
    assert high < LIMIT and delta < LIMIT
    # With z = h*R + low, z' = h*(R-4q) + low differs from z by -4qh.
    shortened = R-1+high*delta
    numerator = max(dot, shortened)+LIMIT*q
    assert numerator < 1 << 63
    plain = (dot+LIMIT*q)//R
    small = (shortened+LIMIT*q)//R
    assert plain+small < LIMIT
    return dot, shortened, numerator, plain, small, plain+small


def ordinary(dots, w, q):
    positive, negative = dots
    plain, weighted = [], []
    for a, b in zip(positive, negative, strict=True):
        u = finish(a, q)
        v = finish(advance(b, q), q)
        assert (R*u-a) % q == (R*v-b) % q == 0
        assert abs(u)+abs(v) < LIMIT
        plain.append(u+v)
        weighted.append(u-v)
    return ref.joined(plain, weighted, w, q)


def check():
    rng = Random(2026122324)
    stats = Counter()
    bounds = [envelope(q) for q in FIXED+VARIABLE]
    print("Raw, shortened, numerator, plain, small, join", *map(max, zip(*bounds, strict=True)))
    for q in FIXED:
        # Dropping the shortening allows overflow even on legal input intervals.
        cap = max(ref.dot_bounds(q))
        z = cap-(cap-LIMIT*q) % R
        assert 0 < z <= cap and 2*finish(z, q) >= LIMIT
        assert abs(finish(z, q))+abs(finish(advance(z, q), q)) < LIMIT
        stats["unshortened overflows"] += 1
        h = q//2
        omega = root(q, ORDER)
        for exponent in (1, 3, 17, ORDER-1):
            w = pow(omega, exponent, q)
            # Forgetting the high word of the negative child loses its unit term.
            unit = ([0]*8, [R]+[0]*7)
            assert ref.matches(unit, ordinary(unit, w, q), w, q)
            assert not ref.matches(unit, ordinary(([0]*8, [0]*8), w, q), w, q)
            stats["rejected lost high words"] += 1
            for dots in ref.vectors(q, rng):
                assert ref.matches(dots, ordinary(dots, w, q), w, q)
                stats["raw pairs"] += 1
            for n in range(32):
                if n < 4:
                    rows = [[h*(-1)**(i*(n//2)+j*(n%2)) for i in range(8)] for j in range(2)]
                else:
                    rows = [[rng.randint(-h, h) for i in range(8)] for j in range(2)]
                dots = [physical(row, w, q, sign) for row, sign in zip(rows, (1,-1), strict=True)]
                result = ordinary(dots, w, q)
                assert ref.matches(dots, result, w, q)
                wide = ref.ordinary(dots, w, q, narrow=False)
                assert ref.matches(dots, wide, w, q)
                stats["physical pairs"] += 1
                stats["altered representatives"] += result != wide
    print(dict(stats))
    assert stats["unshortened overflows"] == 6 and stats["rejected lost high words"] == 24
    assert stats["raw pairs"] == 144 and stats["physical pairs"] == 768


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable the join checks")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--stage", type=Path)
    args = cli.parse_args()
    check()
    if args.stage:
        stage(args.stage)
