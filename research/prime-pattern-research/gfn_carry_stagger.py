"""Check a staggered reduction schedule over the final five forward levels."""

from argparse import ArgumentParser
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

import gfn_carry_join_oracle as oracle
import gfn_carry_mid as middle
import gfn_carry_mid_ptx as transform
from gfn_five_sources import _replace
from gfn_skip_front_map import COMPILER, LAYOUT
from gfn_skip_layers import FIELDS, K, R
from gfn_skip_scale_native import fingerprint, stage


def install(layout):
    """Fold the four depth-14 pairs supplying plain inputs to depth 15."""
    layout = _replace(layout, "int Depth, int Group>\nPAIR_INLINE void column_pair(",
                      "int Depth, int Group, int Offset=0>\nPAIR_INLINE void column_pair(")
    original = "constexpr bool skip_forward = Base==1 || (Depth&1);"
    assert layout.count(original) == 2
    layout = layout.replace(original, """constexpr bool skip_forward = Base==8192
        ? (Depth==2 || (Depth==1 && Offset/2!=Group))
        : (Base==1 || (Depth&1));""", 1)
    for group in range(2):
        for offset in range(4):
            i = 8*group+offset
            site = f"column_pair<Inverse,Base,1,{group}>(x.r{i},x.r{i+4},"
            layout = _replace(layout, site, site.replace(">", f",{offset}>"))
    for i in range(8):
        layout = _replace(layout, f"        x[{i}] = half_fold(x[{i}],table->first[0].quotient);\n", "")
    return layout


def sources(arm, point):
    data = transform.sources("both", point)
    if arm in ("stagger", "combined"):
        data[LAYOUT] = install(data[LAYOUT])
    if arm in ("bias", "combined"):
        import gfn_carry_stagger_bias as bias
        data[LAYOUT] = bias.install(data[LAYOUT])
    return data


def bounds(q):
    errors = middle.residuals(q)
    plain = K//2+2*abs(q-K)
    cap = middle.columns.walk(q, 15)[8]
    peaks = [cap]
    for depth in range(9, 18):
        span = 1 << depth
        incoming = cap if depth == 9 else cap.repeat(2)
        weighted = (q*(R//2)+incoming*errors[span:2*span])//R
        if depth == 14:
            folded = plain+weighted
        if depth == 15:
            # The other input sees the same parent root without its plain fold.
            damaged = incoming+weighted
            cap = folded.repeat(2)+weighted
        elif depth in (9, 11, 13, 16):
            cap = plain+weighted
        else:
            cap = incoming+weighted
        peaks.append(int(cap.max()))
    assert max(peaks) < R//2 and damaged.max() >= R//2
    raw = max(middle.half.raw_bounds(q, plain, 0xff))
    assert max(raw+plain, 3*plain, 2*((q*(R//2)+plain*(q//2))//R)) < R//2
    assert max(q-K, 2*(K-q)) < q//4
    return peaks


def host(point, arm):
    caps = {q: bounds(q) for q in FIELDS}
    print("Maxima 8 to 17", *map(max, zip(*caps.values(), strict=True)))
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        control = sources("both", point)
        trial = sources(arm, point)
        for name, content in control.items():
            (folder/name).write_text(content)
        header = _replace(trial[LAYOUT], "namespace pair_transform {", "namespace centered {")
        (folder/"centered.cuh").write_text(header)
        rows = ["{"+str(q)+",{"+",".join(map(str, peaks))+"}}" for q, peaks in caps.items()]
        (folder/"bounds.h").write_text(",\n".join(rows))
        binary = folder/"check"
        run([*COMPILER, "-DSTAGGERED_FOLDS", "-I", folder,
             Path(middle.__file__).with_suffix(".cpp"), "-o", binary], check=True, timeout=30)
        run([binary], check=True, timeout=30)
        print(point, arm, fingerprint(trial))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable range and generated-source checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("task", choices=("host", "chain", "stage"))
    parser.add_argument("--point", choices=("one", "four"), required=True)
    parser.add_argument("--arm", choices=("stagger", "combined"), default="stagger")
    parser.add_argument("--root", type=Path)
    args = parser.parse_args()
    if args.task == "stage":
        if args.root is None:
            parser.error("supply an empty build directory with --root")
        arms = ["both", "stagger"]
        if args.arm == "combined":
            arms.extend(("bias", "combined"))
        for arm in arms:
            path = args.root/f"{arm}_{args.point}"
            path.mkdir(parents=True)
            stage(path, sources(arm, args.point))
    elif args.task == "host":
        host(args.point, args.arm)
    else:
        oracle.run(args.point, args.arm, chain=True, data=sources(args.arm, args.point))
