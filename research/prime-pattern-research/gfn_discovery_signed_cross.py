"""Recombine complete column and middle kernels at the common skipped root layout."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from hashlib import sha256
from itertools import product
from pathlib import Path
import re
from subprocess import run
from tempfile import TemporaryDirectory

from gfn_discovery_centered_native import BINARIES, mix
from gfn_discovery_direct_paths import roles
from gfn_discovery_parity_work import percent, slice_work, trial_costs
import gfn_discovery_signed_branch as branch
from gfn_discovery_torus_native import verify_digest
from gfn_skip_counts import opcode


MODES = tuple(m for m in branch.ALL_MODES if m!="weighted")


def parts(folder, case, mode):
    pinned = BINARIES if mode=="skipped" else branch.IMAGES
    native = verify_digest(folder, pinned[case, mode])
    code, timing = branch.native.inspect(folder, expected_digest=native)
    table, _ = trial_costs(folder, code, timing)
    # Include scheduling fields and padding in each identity comparison.
    names = {}
    for chunk in (folder/"assembly.txt").read_text().split("Function : ")[1:]:
        name = chunk.split()[0]
        words = re.findall(r"/\* 0x([0-9a-f]{16}) \*/", chunk)
        names[name] = sha256("".join(words).encode()).digest()
    assert names.keys()==code.keys()
    middle, = [k for k in code if "middle" in k]
    columns = tuple(names[k] for k in sorted(code) if k!=middle and "compare" not in k)
    loads = {}
    for name, body in code.items():
        if "pipeline" in name:
            for key, path in roles(body, False).items():
                if key in ("F","I"):
                    reads = mix([body[i] for i in path])[-1]
                    assert loads.setdefault(key, reads)==reads
        if "columns" in name:
            loads["endI" if "ILb1" in name else "endF"] = mix(body[:body.index("EXIT")+1])[-1]
    expanded = []
    for i, line in enumerate(code[middle]):
        expanded.append(line)
        if opcode(line)=="BRA":
            first = int(line.split()[-1],16)//16
            expanded.extend(code[middle][first:i+1])
        if line=="EXIT":
            break
    assert len(expanded)==table["middle"][0]
    loads["middle"] = mix(expanded)[-1]
    return table, loads, columns, names[middle]


def candidates(builds):
    def gains(col, mid, n):
        return tuple(v for kind in ("sum","peak") for v in percent(
            slice_work(builds["skipped"][0],n,kind),
            slice_work(builds[col][0],n,kind,middle=builds[mid][0]["middle"])))

    control = builds["middle"][1]
    for col, mid in product(MODES, repeat=2):
        results = [gains(col,mid,n) for n in (1537,1584)]
        if any(min(row)<=0 for row in results):
            continue
        loads = dict(builds[col][1], middle=builds[mid][1]["middle"])
        if any(loads[k]>control[k] for k in loads):
            continue
        if all(row[1]>base[1] or row[4]>base[4]
               for row, base in zip(results, (gains("middle","middle",n) for n in (1537,1584)),
                                    strict=True)):
            yield (col,mid), (results, loads)


def audit(root):
    with redirect_stdout(None):
        branch.stage_cases(root, False, MODES, branch.variant)
        tables = [{m: parts(root/(d+"_"+m)/"parity", d, m) for m in MODES} for d in branch.CASES]
    winners = dict(candidates(tables[0]))
    assert winners==dict(candidates(tables[1]))
    distinct = {}
    for key in winners:
        col, mid = key
        identity = tuple((t[col][2],t[mid][3]) for t in tables)
        distinct.setdefault(identity, []).append(key)
    print("Combinations, qualified, distinct compiled combinations",len(MODES)**2,len(winners),len(distinct))
    for group in distinct.values():
        results, loads = winners[group[0]]
        assert all(winners[k]==(results, loads) for k in group)
        print("Equivalent kernels", group, "savings at 1584", results[1], "load bytes", loads)


def physical(folder, col, mid, *, middle_variant=branch.variant):
    """Run a mixed pair against full-length geometric-series coefficients."""
    from gfn_discovery_ordinary import plan as second
    from gfn_discovery_parity_check import N, R, output_limit
    from gfn_discovery_parity_kernel import plan, rounded, sources
    from gfn_discovery_parity_transform import host_source
    from gfn_five_sources import _replace
    from gfn_pair_connected import COMPILER

    data = sources()
    left = branch.variant(data, col)
    right = middle_variant(data, mid)
    for key in (rounded.LAYOUT, rounded.ARITHMETIC, "gfn_dither_ntt.h"):
        (folder/key).write_text(left[key])
    header = right[rounded.LAYOUT].replace("namespace pair_transform", "namespace inner")
    (folder/"inner.cuh").write_text(header)
    records = []
    for p in (plan(),second()):
        for q, denominator, target, scale in p.fields:
            expected = target*pow(denominator,-1,q)%q
            assert (scale*scale*(N//8)-expected*R)%q==0
            records.append((q, scale, expected, output_limit(q)))
    source = _replace(host_source(records), "void replay(U* data, const Bank* w)",
                      "void replay(U* data, const Bank* w, const inner::Bank* inner_bank)")
    source = _replace(source, "        detail::make_roots(w,q);", """
        detail::make_roots(w,q);
        std::vector<inner::Bank> inner_bank(1);
        inner::detail::make_roots(inner_bank.data(),q);
        static_assert(sizeof(*w)==sizeof(inner::Bank));
        assert(std::memcmp(inner_bank.data(),w,sizeof(*w))==0);""")
    source = _replace(source, "replay(data.data(),w);", "replay(data.data(),w,inner_bank.data());")
    source = _replace(source, "replay(original.data(),w);", """
        inner_bank[0].tail[deep+7] = inner_bank[0].tail[deep+6];
        replay(original.data(),w,inner_bank.data());""")
    start = source.index("    columns<false>(data,w);")
    stop = source.index("    columns<true>(data,w);",start)
    middle = source[start:stop].replace("detail::", "inner::detail::").replace(",q,w,", ",q,inner_bank,")
    assert middle.count(",q,inner_bank,")==6
    source = '#include <cstring>\n#include "inner.cuh"\n'+source[:start]+middle+source[stop:]
    path = folder/"cross.cpp"
    path.write_text(source)
    binary = folder/"cross"
    run([*COMPILER, "-I", folder, "-I", rounded.ROOT, path, "-o", binary], check=True, timeout=60)
    run([binary], check=True, timeout=90)
    print("Physical coefficients validated", col, mid, N*len(records))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable all kernel checks")
    cli = ArgumentParser(description=__doc__)
    cmd = cli.add_mutually_exclusive_group(required=True)
    cmd.add_argument("--archive", type=Path)
    cmd.add_argument("--physical", nargs=2, choices=MODES, metavar=("COLUMN","MIDDLE"))
    args = cli.parse_args()
    if args.archive:
        audit(args.archive)
    else:
        with TemporaryDirectory() as directory:
            physical(Path(directory),*args.physical)
