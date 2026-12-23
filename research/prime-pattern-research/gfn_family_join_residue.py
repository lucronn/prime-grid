"""Build physical prime-test variants sharing a reduction across a terminal join."""

from argparse import ArgumentParser
from itertools import combinations
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

from gfn_family_dot_offset import FINISH
from gfn_family_four_linear import selective, variant as linear_carry
from gfn_family_middle_pairs import layout as root_layout
from gfn_five_sources import _replace
from gfn_fourth_link import linked, panels
from gfn_fourth_port import rounded


JOIN = """struct Reduced {
    S sum, difference;
};

PAIR_INLINE Reduced reduce_join(oriented::I p, oriented::I total, S q) {
    using oriented::I;
    const U k = 2u-U(q);
    const S cs = S(U(total)*k);
    const S cd = S(U(p)*(k+k)-U(cs));
    const S high = S((2*p)>>32);
    const S sum = S((total+I(cs)*(-q))>>32);
    const S opposite = S((total+I(cd)*q)>>32);
    return {sum,high-opposite};
}

"""

OLD = """        const I sum = other[i];
        const I difference = 2*positive[i]-sum;
        x[i] = fold(oriented::finish(sum,q),-q);
        x[i+8] = floor_times(oriented::finish(difference,q),inverse,q);"""

FOURTH = """    #pragma unroll
    for (int i=0; i<8; ++i) a[i] = 2*a[i]-b[i];
    #pragma unroll
    for (int i=0; i<8; ++i) {
        x[i] = oriented::finish(b[i],q);
        x[i+8] = oriented::finish(a[i],q);
    }"""


def joint_formula(mode):
    if mode == "share":
        return JOIN
    assert mode in ("funnel", "narrow")
    body = _replace(JOIN, "    const S high = S((2*p)>>32);", """#if defined(__CUDA_ARCH__)
    const S high = S(__funnelshift_l(U(p),U(p>>32),1));
#else
    const S high = S((2*p)>>32);
#endif""")
    if mode == "narrow":
        body = _replace(body, "    return {sum,high-opposite};", """#if defined(__CUDA_ARCH__)
    S left, right;
    asm("mov.b32 %0, %1;" : "=r"(left) : "r"(sum));
    asm("mov.b32 %0, %1;" : "=r"(right) : "r"(opposite));
    return {left,high-right};
#else
    return {sum,high-opposite};
#endif""")
    return body


def change(header, mode, fourth):
    if mode == "original":
        return header
    marker = "PAIR_INLINE void terminal("
    if mode == "chain":
        old = FOURTH if fourth else OLD
        body = _replace(header, old, old.replace("oriented::finish(", "dot_finish("))
        return _replace(body, marker, FINISH+marker)
    body = _replace(header, marker, joint_formula(mode)+marker)
    if fourth:
        return _replace(body, FOURTH, """    #pragma unroll
    for (int i=0; i<8; ++i) {
        const auto pair = reduce_join(a[i],b[i],q);
        x[i] = pair.sum;
        x[i+8] = pair.difference;
    }""")
    return _replace(body, OLD, """        const auto pair = reduce_join(positive[i],other[i],q);
        x[i] = fold(pair.sum,-q);
        x[i+8] = floor_times(pair.difference,inverse,q);""")


def pair_roots(header, fourth):
    if fourth:
        # Reserve the last 48 single-root slots for the two rotation tables.
        for marker in ("Root first[single_capacity-48]", "unit_slot < single_capacity-48"):
            header = _replace(header, marker, marker.replace("-48", ""))
    header = root_layout(header, "starts")
    if fourth:
        header = _replace(header, "Root padding_slots[74]", "Root padding_slots[26]")
    return header


def variant(files, mode, fourth, paired=False):
    header = change(files[rounded.LAYOUT], mode, fourth)
    if paired:
        header = pair_roots(header, fourth)
    return files | {rounded.LAYOUT: header}


def restore(files):
    """Keep just t across the terminal. Decode the inverse value from t."""
    header = files[rounded.LAYOUT]
    marker = "template<int Count>\nstruct LayerRoots {"
    helper = """PAIR_INLINE Root recover_inverse(S t, S q) {
#if defined(__CUDA_ARCH__)
    asm("mov.b32 %0, %0;" : "+r"(t));
#endif
    return {oriented::rounded_high(t,q),t};
}

"""
    header = _replace(header, marker, helper+marker)
    slot = "                    if constexpr (Inverse) {\n                        return {{mirror.b,"
    extra = """                    if constexpr (Inverse && Base>=512) {
                        const S q = table->first[0].value;
                        return {{mirror.b, recover_inverse(shared.a.quotient,q),
                                 recover_inverse(reflected.b.quotient,q), normal.a,
                                 mirror.a, recover_inverse(shared.b.quotient,q),
                                 recover_inverse(reflected.a.quotient,q), normal.b}};
                    }
"""
    return files | {rounded.LAYOUT: _replace(header, slot, extra+slot)}


BALANCED = 596_303_557_241


def combined(files, restored=False):
    if restored:
        middle = restore(variant(files, "share", True, True))
    else:
        middle = variant(files, "chain", True)
    return linear_carry(middle, "projection")


def confirm(restored=False):
    radices = panels() | {"balanced": 4*BALANCED**4}
    for name in ("public", "low", "high", "balanced"):
        files = linked(radices[name], False)
        if restored:
            yield name+"_restored", combined(files, True)
            continue
        if name != "public":
            yield name, files
        yield name+"_combined", combined(files)


def connected(variants=None):
    """Two dense squares per combination at the previously struck test input."""
    from gfn_family_four_connected import FACTOR, N, checkpoint, proof_prefix, tables
    from gfn_fourth_link import port_data, record
    from gfn_fourth_port import staged_columns

    radix = 4*BALANCED**4
    assert pow(radix, N, FACTOR) == FACTOR-1
    bits = proof_prefix(BALANCED)
    constants = tables(radix)
    if variants is None:
        variants = {"chained finish": combined, "restored roots": lambda data: combined(data, True)}
    for name, build in variants.items():
        print("Checking", name)
        host_files = build(port_data(radix, False))
        host_files.update(constants)
        host_files["replay.hpp"] = staged_columns(host_files[rounded.LAYOUT])
        with TemporaryDirectory() as tmp:
            work = Path(tmp)
            for key, body in host_files.items():
                (work/key).write_text(body)
            checkpoint.device_check(work)
            checkpoint.host(work, True)
        with TemporaryDirectory() as tmp:
            launch = Path(tmp)
            for key, body in build(linked(radix, False)).items():
                (launch/key).write_text(body)
            record(launch, bits[1:])


def followup():
    for name in ("base", "public"):
        files = linked(panels()[name], False)
        fourth = name == "public"
        for mode in ("funnel", "narrow"):
            for paired in (False, True):
                label = name+"_"+mode+("_pair" if paired else "")
                yield label, variant(files, mode, fourth, paired)
        for mode in ("share", "funnel"):
            yield name+"_"+mode+"_restore", restore(variant(files, mode, fourth, True))
        if fourth:
            for count in range(1, 4):
                for lengths in combinations((2, 5, 6, 8), count):
                    if lengths != (5,):
                        yield "public_direct_"+"".join(map(str, lengths)), selective(files, lengths)


def trials():
    for name in ("base", "public"):
        files = linked(panels()[name], False)
        fourth = name == "public"
        yield name, files
        for mode in ("chain", "share"):
            for paired in (False, True):
                label = name+"_"+mode+("_pair" if paired else "")
                yield label, variant(files, mode, fourth, paired)
        if fourth:
            for mode in ("recovery", "linear"):
                yield name+"_"+mode, linear_carry(files, mode)


def stage(root, create, inputs):
    names = []
    for name, files in inputs:
        folder = root/name
        if create:
            folder.mkdir(parents=True)
        for key, value in files.items():
            path = folder/key
            if create:
                path.write_text(value)
            assert path.read_text() == value, path
        names.append(name)
    assert set(names) == {p.name for p in root.iterdir() if p.is_dir()}
    return names


def host(root):
    from gfn_discovery_parity_grid import PRIMES
    from gfn_family_middle_pairs import variant as generate, CONTROL
    from gfn_discovery_parity_kernel import sources

    root.mkdir(parents=True, exist_ok=True)
    files = generate(sources(), CONTROL)
    old = files.pop(rounded.LAYOUT)
    for name, body in files.items():
        (root/name).write_text(body)
    for name, mode in (("prior", "original"), ("trial", "share")):
        header = change(old, mode, False)
        (root/(name+".cuh")).write_text(header.replace("namespace pair_transform", "namespace "+name))
    fields = ",".join(map(str, PRIMES))
    assert len(set(PRIMES)) == 64
    (root/"fields.hpp").write_text(f"constexpr int32_t fields[] = {{{fields}}};\n")
    exe = root/"replay"
    run(["clang++", "-std=c++20", "-O2", "-Wall", "-Wextra", "-Werror",
         "-fsanitize=undefined", "-fno-sanitize-recover=all", "-I", root,
         "gfn_family_join_residue.cpp", "-o", exe], check=True, timeout=35)
    run([exe], check=True, timeout=60)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic checks")
    cli = ArgumentParser(description=__doc__)
    builders = {"stage": trials, "followup": followup, "confirm": confirm,
                "restored": lambda: confirm(True)}
    cli.add_argument("action", choices=("host", "connected", *builders))
    cli.add_argument("folder", type=Path, nargs="?")
    args = cli.parse_args()
    if args.action == "connected":
        connected()
    elif args.folder is None:
        cli.error("A generated-source folder is required")
    elif args.action == "host":
        host(args.folder.resolve())
    else:
        print(stage(args.folder, True, builders[args.action]()))
