"""Certify the signed inverse middle tree and compare the generated joins."""

from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

import numpy as np

import gfn_carry_center_back as columns
from gfn_aligned_octet_transform import HOST_CHECK
from gfn_five_sources import _replace
from gfn_skip_front_map import COMPILER, LAYOUT
from gfn_skip_layers import FIELDS, K, R, layers
from gfn_twinned_roots import AUDIT


LIMIT = R//2
ORDER = 1 << 19


def errors(q):
    """Bit-reversed roots, retaining both direct and reciprocal errors."""
    seed = next(s for s in range(2, 128) if pow(s, q//2, q) == q-1)
    root = pow(seed, (q-1)//ORDER, q)
    assert pow(root, ORDER//2, q) == q-1
    powers = np.ones(1 << 17, dtype=np.int64)
    for depth in range(17):
        width = 1 << depth
        factor = pow(root, ORDER//(4*width), q)
        powers[width:2*width] = powers[:width]*factor % q
    residues = powers*R % q
    residuals = np.minimum(residues, q-residues)
    actual, either = {}, {}
    for depth in range(9, 17):
        width = 1 << depth
        group = residuals[width:2*width]
        actual[depth] = group.copy()
        actual[depth][::2] = group[::-2]
        either[depth] = np.maximum(group, group[::-1])
        assert actual[depth].max() <= q//2
    return actual, either


def check(q, schedule, residuals, reset):
    """Join sibling nodes or replace their caps by independent maxima at a seam."""
    bound = q+2*((q+3)//4)
    peaks = [bound]
    for depth in range(16, 8, -1):
        product = bound*residuals[depth]
        bias = 0
        if depth%2:
            plain = bound
            weighted = (LIMIT*q+product)//R
        elif schedule & (1 << ((16-depth)//2)):
            plain = np.full_like(product, K//2+2*abs(q-K))
            weighted = (LIMIT*q+product)//R
        else:
            plain = np.full_like(product, max(q-K, 2*(K-q)))
            weighted = (product+R-1)//R
            bias = q
        if depth in reset:
            bound = int(plain.max()+weighted.max())+bias
            peaks.append(bound)
        else:
            bound = np.maximum(plain[::2]+weighted[1::2], plain[1::2]+weighted[::2])+bias
            peaks.append(int(bound.max()))
    return peaks


def follow(q, incoming):
    """Check centered internal columns and biased ordinary exits at the same seam."""
    upper, seam = columns.envelope(q, 32, incoming)
    lower, final = columns.envelope(q, 2, sum(seam))
    centered = upper+lower+[sum(final)]
    assert max(centered) < LIMIT
    assert 4*((LIMIT*q+sum(final)*(q//2))//R) <= 3*q
    ordinary = [incoming]
    pad = max(q-K, 2*(K-q))
    for depth in range(8, 0, -1):
        product = ordinary[-1]*(q//2)
        if depth%2:
            ordinary.append(ordinary[-1]+(LIMIT*q+product)//R)
        else:
            ordinary.append(q+pad+(product+R-1)//R)
    assert max(ordinary) < LIMIT and ordinary[-1] < 2*q
    return centered, ordinary


def ranges():
    records = []
    loose_failures = []
    uniform_failures = []
    for q in FIELDS:
        actual, either = errors(q)
        uniform = {d: np.full_like(values, q//2) for d, values in actual.items()}
        assert check(q, 0, uniform, (9,)) == layers(q, True)[:9]
        for roots, failures, reset in ((uniform, uniform_failures, (9,)),
                                       (actual, loose_failures, (9, 13))):
            peak = max(check(q, 15, roots, reset))
            if peak >= LIMIT:
                failures.append((q, peak))
        # Either orientation is an upper bound for the physical tree.
        schedules = [check(q, mask, either, (9,)) for mask in range(16)]
        assert max(map(max, schedules)) < LIMIT
        centered, ordinary = follow(q, max(row[-1] for row in schedules))
        physical = check(q, 15, actual, (9,))
        tight = check(q, 15, actual, ())
        assert tight[-1] <= layers(q, True)[8]
        assert all(x <= y <= z for x, y, z in zip(tight, physical, schedules[15], strict=True))
        records.append((physical, schedules[15], tight, centered, ordinary))
    assert len(uniform_failures) == 2 and len(loose_failures) == 1
    print("Half-modulus and lost-sibling failures", uniform_failures, loose_failures)
    names = ("Physical", "Either", "Tight", "Centered columns", "Ordinary columns")
    for label, rows in zip(names, zip(*records, strict=True), strict=True):
        print(label, *map(max, zip(*rows, strict=True)))


def install(layout):
    """Use the centered stripe joins with the middle's existing sparse root loads."""
    body = columns.fused_run()
    header = "        const S nq = w->first[0].quotient;\n"
    for depth in range(3, -1, -1):
        header += f"        const auto roots{depth} = layer_roots<true,Base,{depth}>(w,start);\n"
        for group in range(1 << depth):
            old = columns.twiddle(depth, group)
            assert body.count(old) == 8 >> depth
            body = body.replace(old, f"roots{depth}.group[{group}]")
    for i in range(1, 8):
        body = _replace(body, f"        const RootTwin root{i} = row[{32*i}];\n", "")
    for _, i, j in columns.joins(3):
        total = f"const U sum3_{i} = U(x.r{i})+U(x.r{j})"
        body = _replace(body, total+";", total+"-(Base==8192 ? U(q) : 0u);")
    assert body.count("add_weighted(") == 24 and body.count("==8192") == 8
    assert "const S d = oriented::rounded_high(x,4);" in layout
    assert "column_run<Inverse,4,Base>(words,q,table,start);" in layout
    assert "reorder<16,256>(x,scratch,lane,inverse_mask(sub),0);" in layout
    marker = "    static_assert(Levels==1 || Levels==4);\n"
    branch = "    if constexpr (Levels==4 && Inverse && (Base==512 || Base==8192)) {\n"
    return _replace(layout, marker, marker+branch+header+body+"        return x;\n    }\n")


def sources(point):
    data = columns.sources(point)
    data[LAYOUT] = install(data[LAYOUT])
    return data


def host(point):
    data = columns.sources(point)
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        for key, source in data.items():
            (folder/key).write_text(source)
        data[LAYOUT] = install(data[LAYOUT])
        trial = _replace(data[LAYOUT], "namespace pair_transform {", "namespace centered {")
        (folder/"centered.cuh").write_text(trial)
        # The natural-order oracle walks consecutive powers, unlike errors() above.
        prefix = HOST_CHECK[:HOST_CHECK.index("template<int Base, int Levels>")]
        first = AUDIT.index("template<int Base, int Depth, bool Inverse>")
        last = AUDIT.index("template<int Base, int Depth=0>")
        (folder/"oracle.h").write_text(prefix+AUDIT[first:last])
        exe = folder/"middle"
        run([*COMPILER, "-I", folder, Path(__file__).with_suffix(".cpp"), "-o", exe],
            check=True, timeout=25)
        run([exe], check=True, timeout=10)
    print(point, columns.forward.bank.moved.fingerprint(data))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable range and generated-source assertions")
    ranges()
    for name in ("one", "four"):
        host(name)
