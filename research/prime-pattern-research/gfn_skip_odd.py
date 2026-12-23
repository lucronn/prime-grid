"""Keep odd octet rows at half scale and compensate in the last inverse column."""

from argparse import ArgumentParser
from fractions import Fraction as F
from functools import partial
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

import gfn_skip_middle_cut as middle
import gfn_skip_root_check as checks
import gfn_skip_root_geometric as geometric
import gfn_skip_root_lift as lift
import gfn_skip_wings as wings
from gfn_five_sources import _replace
from gfn_skip_layers import FIELDS, N, R, layers, rounded


PINS = {
    "one": "fb85b08479bf602b37884f539d52a3791ad20caa52a1fdb65f65e5b751c7fac5",
    "four": "3420ed078a8c11a562cb33623786be0d8c57b3bcc2a7ce77b03a01c7b07961f3",
}
ORIGINAL_CAPS = lift.root_caps
ARMS = ("odd", "packed", "sparse", "tight", "spaced")
SPARSE = ("sparse", "spaced")


def caps():
    """Both choices of sign give the same magnitudes."""
    even = ORIGINAL_CAPS()
    odd = ([], [])
    for q, a in zip(FIELDS, lift.FACTORS, strict=True):
        w = middle.root(q, 4)
        last = layers(q, True)[-1]
        for group, factor in zip(odd, (2*a, 2*a*w), strict=True):
            group.append((q*(R//2)+last*abs(lift.center(R*factor, q)))//R)
    return *even, *odd


def certify():
    middle.ranges()
    # Every coefficient shares its index and its sum/difference arm across
    # all fields. Also check a looser headroom bound allowing any combination.
    modes = caps()
    for row in modes:
        ratio = sum(F(t, q) for t, q in zip(row, FIELDS, strict=True))
        assert ratio < F(714, 100)
        print("sum of caps/q, dot", float(ratio), lift.dot(row, lift.WEIGHTS))
    union = list(map(max, *modes))
    assert all(t <= hi for t, hi in zip(union, lift.WIDE, strict=True))
    top = lift.dot(union, lift.WEIGHTS)
    error, total = lift.bound(lift.D, lift.WIDE)
    bias = error+F(top*abs(lift.D-lift.BASE), lift.D*lift.BASE)
    assert top < 8*lift.BASE and bias+lift.GUARD < 1
    assert total < F(2, lift.TABLE)
    print("Union cap dot, bias, argument error", top, float(bias), float(total))
    # External indexing only adds multiples of 16 to the lane's low bit.
    for pitch in (32, 4096):
        for lane in range(512):
            for r in range(16):
                h = lane//16 % 2
                first = (lane//32 % 8)*2+lane//256+16*h
                offset = lane % 16 + (first+32*(r ^ (5*h)))*pitch
                assert offset % 2 == lane % 2
    assert N % 16 == 0


def transform(s, arm):
    s = wings.replace_count(s, "single_capacity-44", "single_capacity-48", 2)
    s = _replace(s, "RootTwin scaled[2];", "RootTwin scaled[4];")
    s = _replace(s, "    for (int h=0; h<2; ++h) {", """    const U twice = (2*a)%q;
    const U twice_aw = (2*aw)%q;
    for (int h=0; h<2; ++h) {
        bank->scaled[2+h] = {oriented::encode(twice,q), oriented::encode(h ? q-twice_aw : twice_aw,q)};""")
    if arm in ("tight", "spaced"):
        s = _replace(s, "        return {{table->first[head+start-1]}};",
                     """        if constexpr (Inverse) return {};
        return {{table->first[head+start-1]}};""")
    else:
        s = _replace(s, "table->first[head+start-1]", "table->first[head+((start-1)&1)]")
    s = wings.replace_count(s, "column_run<true,1,1>(x,q,table,first-1)",
                            "column_run<true,1,1>(x,q,table,first-1+2*(lane&1))", 2)
    for k in range(1, 8, 2):
        row, = [line for line in s.splitlines() if line.startswith(f"    v[{k}] = finish(")]
        assert row.count("2*x") == 4
        new = row.replace("2*x", "x").replace("finish(", "oriented::finish(")
        s = _replace(s, row, new.removesuffix(");")+",q);")
    if arm == "odd":
        return s
    # Restore the original byte offset of the 20 wing records.
    length = 18 if arm in SPARSE else 4
    s = _replace(s, "    RootTwin wings[20];\n    RootTwin scaled[4];",
                 f"    RootTwin scaled[{length}];\n    RootTwin wings[20];")
    if arm in SPARSE:
        s = wings.replace_count(s, "single_capacity-48", "single_capacity-76", 2)
        s = _replace(s, "bank->scaled[2+h]", "bank->scaled[16*h+1]")
        s = _replace(s, "bank->scaled[h]", "bank->scaled[16*h]")
        s = wings.replace_count(s, "first-1+2*(lane&1)", "1+(lane&17)", 2)
    return s


def sources(arm, point):
    if arm not in ARMS:
        raise ValueError(arm)
    data = wings.sources("wings", point)
    assert lift.native.fingerprint(data) == PINS[point]
    data[rounded.LAYOUT] = transform(data[rounded.LAYOUT], arm)
    return data


def host(*args, arm, **kwargs):
    original = wings.host(*args, **kwargs)
    index = "1+16*(lane/256)+(lane&1)" if arm in SPARSE else "1+lane/256+2*(lane&1)"
    return _replace(original, "scalar_run<true,1,1>(x[lane].data(),q,w,1+lane/256)",
                    f"scalar_run<true,1,1>(x[lane].data(),q,w,{index})")


def full_square(folder, arm):
    end = geometric.CHECK.index("        // Corrupt")
    control = geometric.CHECK[:end]+"""        // Suppress the late factor on both half-warps.
        for (int h=0; h<2; ++h) w->scaled[2+h] = w->scaled[h];
        replay(original.data(),w);
        int changed = 0;
        for (int i=0; i<size; ++i) {
            const W clean = W(oriented::I(S(data[i]))+q)%q;
            const W damaged = W(oriented::I(S(original[i]))+q)%q;
            assert(((1+(i&1))*damaged)%q==clean);
            changed += damaged!=clean;
        }
        assert(changed>0 && changed<=size/2);
        std::cout << "q, checked, changed " << q << " " << size << " " << changed << std::endl;
    }
}
"""
    if arm in SPARSE:
        control = _replace(control, "w->scaled[2+h] = w->scaled[h]", "w->scaled[16*h+1] = w->scaled[16*h]")
    with patch.multiple(geometric, CHECK=control, padded_host=partial(host, arm=arm),
                        sources=lambda _, p: sources(arm, p)):
        geometric.geometric(folder)


def stage(root, arm):
    for point in PINS:
        folder = root/(arm+"_"+point)
        folder.mkdir(parents=True)
        data = sources(arm, point)
        lift.kernel.stage(folder, data)
        print(folder.name, lift.native.fingerprint(data))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable arithmetic checks")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("task", choices=("bounds", "geometric", "connected", "guard", "stage"))
    cli.add_argument("--dir", type=Path)
    cli.add_argument("--arm", choices=ARMS, default="odd")
    args = cli.parse_args()
    if args.task == "bounds":
        certify()
    elif args.task == "stage":
        if not args.dir:
            cli.error("--dir required for staging")
        stage(args.dir, args.arm)
    else:
        with TemporaryDirectory() as tmp:
            if args.task == "geometric":
                full_square(Path(tmp), args.arm)
            else:
                with (patch.object(checks, "sources", sources),
                      patch.object(checks.layers, "padded_host", partial(host, arm=args.arm)),
                      patch.object(lift, "root_caps", caps)):
                    checks.exercise(Path(tmp), args.task, args.arm)
