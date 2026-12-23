"""Propagate a common sign to each terminal square and check the native cost."""

from argparse import ArgumentParser
from collections import Counter
from contextlib import redirect_stdout
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

import gfn_discovery_parity_native as native
from gfn_discovery_terminal_native import CASES, stage_cases


MODES = ("skipped", "shift", "product")
INVERSE = ("exact", "rounded")
FOLLOWUP = ("shared", "cached", "shared_cached")
LOADS = ("vector", "middle", "middle_vector")
ALL_MODES = MODES+INVERSE+FOLLOWUP+LOADS+("weighted",)
# Normalized images from NVCC 13.0.88. The anonymous namespace identifier
# varies with the driver, so use the parity reader's symbol normalization.
IMAGES = {
    ("484", "shift"): "5205d3b3c61ae32258d4c336a04dacfbb24fb7b63cf0433f704fa515a5297557",
    ("538", "shift"): "3d559d734993a5195ac847070062a798a8d2287cec750bf93824db03bbf365b7",
    ("484", "product"): "8486fb8f878f2469c76bc190b0d1a55d8f0fc53ef4e0b9198a7d857c3fccd913",
    ("538", "product"): "8803230532057a1bce10a4719aa9d4605e7c2ede0554065e54e9627b7416a095",
    ("484", "weighted"): "10ed3b702178ef15e1332f4748d499bd718b1ba20e0795310dc6ecc2b1d41760",
    ("538", "weighted"): "d531d364e1b2da0bbd937eb9c9e074e9fefbdce8787fd99be86280631eb3cf56",
    ("484", "exact"): "511968d3963403fe2f168ceb35543ad6923be44a6801a89c33d5e79c7c09159c",
    ("538", "exact"): "f11c1eb4da79b454a43e4be89fac475dac5e4ca994a5e80c7a7c8d149c0a3296",
    ("484", "rounded"): "45c99b305e868b5a1a3352c12dc293245600fa4ccbd749a254ccd202d12d6da5",
    ("538", "rounded"): "ee42e1c49908dc4705edaa0361ed12295298155884b70497b8c136c2bbb7fd61",
    ("484", "shared"): "77f498435ef44c11ed1d3223ca4af6458ae49151b54195243fde3a8747be87dc",
    ("538", "shared"): "1d6d2a47019270988aa2d467a356b07dbf89bae0e98f15d893aa533622067d60",
    ("484", "cached"): "175dd2678a1c9ff49d328e98451f1967132b57c5d380875f51124f8e30b5f873",
    ("538", "cached"): "969c68de9701d906b4d561b13719997bac2ca2f57e14a1fc8a3eeb2d196b06e8",
    ("484", "shared_cached"): "eb9b6233703fc9683425104b51afd890f99746aeb56c7f258bf124cbb87b6022",
    ("538", "shared_cached"): "cbe5467939d90cc4b7fe00b929b8dcb1a986eb986ef0b117e61ad96af54b36f4",
    ("484", "vector"): "5445bec7447f0d14823b98f9f3010ce0ef3aaa757e1f39246eed6acf6ca60837",
    ("538", "vector"): "f7a74ba6601c58d5b8b076b62dc82ad346cb31b419f48ac197ebd64c3eda0fef",
    ("484", "middle"): "f7750f0e025a20085188e0bcba0f00384676d98000b34af4ad77b8a6fe4076c5",
    ("538", "middle"): "22b1426986ff9d28896150557256ba29373d59f0e0df047e423202121d08d9ab",
    ("484", "middle_vector"): "4556bf897075f54cf35a19bcddf1d6b9635ea1c0d481657e54622353436dad13",
    ("538", "middle_vector"): "3bc4eee02c3687d894f20c75b54b9eddc5bd84f680f673b89e953c7a9c02c403",
}

VECTOR = """
#if defined(__CUDA_ARCH__)
            if constexpr (Depth==1) {
                RootTwin both;
                const auto address = &table->twins[plane+i];
                asm("ld.global.v4.s32 {%0, %1, %2, %3}, [%4];"
                    : "=r"(both.a.value), "=r"(both.a.quotient),
                      "=r"(both.b.value), "=r"(both.b.quotient) : "l"(address));
                return {{both.a,both.b}};
            }
#endif
"""
SIGNED = """
    // An odd q with 2^19 dividing q-1 satisfies c*q = c modulo 2^32.
    const S c = q>>1;
    const oriented::I bias = oriented::I(c)<<32;
    const S j = (input>>30)+c;
    const S h = S((oriented::I(other)*root.quotient+bias)>>32);
    const U z = U(j)*U(q)-U(input);
    const U partial = U(other)*U(root.value)+z;
    const U difference = U(h)*U(q)-partial;
#if defined(__CUDA_ARCH__)
    const U reflected = __funnelshift_l(U(nq),z,1)+difference;
#else
    const U reflected = z+z+1u+difference;
#endif
    a = S(reverse ? difference : reflected);
    b = S(reverse ? reflected : difference);"""


def variant(data, mode):
    from gfn_discovery_centered_pair import variant as centered
    from gfn_discovery_parity_kernel import rounded
    from gfn_five_sources import _replace

    result = centered(data, "skipped")
    if mode == "skipped":
        return result
    header = result[rounded.LAYOUT]
    if mode == "weighted":
        from gfn_discovery_weighted_subset import layout

        result[rounded.LAYOUT] = layout(header)
        return result
    assert mode in ALL_MODES
    body = SIGNED
    if mode == "product":
        body = _replace(body, "(input>>30)+c", "S((oriented::I(input)*4+bias)>>32)")
    start = header.index("\n    if (reverse) {", header.index("PAIR_INLINE void split("))
    end = header.index("\n}", start)
    assert "const S y = floor_times(other,root,q);" in header[start:end]
    result[rounded.LAYOUT] = header[:start]+body+header[end:]
    if mode in INVERSE+FOLLOWUP+LOADS:
        from gfn_discovery_signed_inverse import layout

        header = layout(result[rounded.LAYOUT], mode != "rounded", mode.startswith("middle"))
        if mode.endswith("vector"):
            marker = "            const RootTwin normal = table->twins[plane+i];"
            header = _replace(header, marker, VECTOR+marker)
        if mode.startswith("shared"):
            # Use the same offset in both directions. This negates both
            # outgoing values relative to the other signed variant.
            first = header.index("struct Joined {")
            last = header.index("template<bool Subtract>", first)
            helper = header[first:last]
            header = header[:first]+header[last:]
            split = header.index("PAIR_INLINE void split(")
            header = header[:split]+helper+header[split:]
            header = _replace(header, SIGNED, """
    const auto pair = corrected(input,other,root,q,nq);
    a = reverse ? pair.delta : S(pair.sum);
    b = reverse ? S(pair.sum) : pair.delta;""")
        if mode.endswith("cached"):
            header = _replace(header, "                return {{normal.a, normal.b}};", """
                Root other = normal.b;
#if defined(__CUDA_ARCH__)
                asm("mov.b32 %0, %0;" : "+r"(other.quotient));
#endif
                return {{normal.a, other}};""")
        result[rounded.LAYOUT] = header
    return result


def local(folder):
    from gfn_discovery_parity_kernel import PRIMES, rounded, sources
    from gfn_pair_connected import COMPILER

    base = sources()
    for mode in MODES+INVERSE+("shared",):
        header = variant(base, mode)[rounded.LAYOUT]
        (folder/(mode+".cuh")).write_text(header.replace("namespace pair_transform", "namespace "+mode))
    for key in (rounded.ARITHMETIC, "gfn_dither_ntt.h"):
        (folder/key).write_text(base[key])
    binary = folder/"signed_branch"
    run([*COMPILER, "-I", folder, Path(__file__).with_suffix(".cpp"), "-o", binary],
        check=True, timeout=60)
    run([binary], input=" ".join(map(str, PRIMES)), text=True, check=True, timeout=90)


def physical(folder, mode):
    """Replay a perturbed geometric input at every position for both real field plans."""
    from gfn_discovery_ordinary import plan as second
    from gfn_discovery_parity_check import N, R, output_limit
    from gfn_discovery_parity_kernel import plan as first, rounded, sources
    from gfn_discovery_parity_transform import host_source
    from gfn_pair_connected import COMPILER

    records = []
    for plan in (first(), second()):
        for q, denominator, target, scale in plan.fields:
            expected = target*pow(denominator, -1, q) % q
            assert (scale**2*(N//8)-expected*R) % q == 0
            records.append((q, scale, expected, output_limit(q)))
    assert len(records)==22
    data = variant(sources(), mode)
    for key in (rounded.LAYOUT, rounded.ARITHMETIC, "gfn_dither_ntt.h"):
        (folder/key).write_text(data[key])
    source = folder/"physical.cpp"
    source.write_text(host_source(records))
    binary = folder/"physical"
    run([*COMPILER, "-I", folder, "-I", rounded.ROOT, source, "-o", binary],
        check=True, timeout=90)
    run([binary], check=True, timeout=180)
    print(mode, "physical coefficient checks", N*len(records))


def inspect(folder, case, mode):
    from gfn_discovery_centered_native import BINARIES, mix
    from gfn_discovery_direct_paths import roles
    from gfn_discovery_parity_work import trial_costs
    from gfn_discovery_torus_native import verify_digest
    from gfn_skip_counts import opcode

    digest = (BINARIES if mode=="skipped" else IMAGES)[case, mode]
    actual = verify_digest(folder, digest)
    print(case, mode, "normalized SHA-256", digest)
    with redirect_stdout(None):
        code, timing = native.inspect(folder, expected_digest=actual)
        table, costs = trial_costs(folder, code, timing)
    seen = {}
    for name, body in code.items():
        if "pipeline" in name:
            paths = roles(body, False)
            for role in ("F", "I"):
                lines = [body[i] for i in paths[role]]
                counts = Counter(opcode(line) for line in lines)
                fused = counts["LEA.HI.SX32"], counts["LEA.HI"]
                row = mix(lines), fused
                assert seen.setdefault(role, row) == row
        elif "middle" in name:
            seen["middle"] = mix(body[:body.index("EXIT")+1])
    print("Linked role mix", seen)
    for role in ("F", "I"):
        print(role, *(int(costs[1, axis][role]) for axis in ("visits", "spacing", "waits")))
    print("Middle", table["middle"])
    return table


def audit(root, modes):
    from gfn_discovery_parity_work import percent, slice_work

    stage_cases(root, False, tuple(dict.fromkeys(("skipped", *modes))), variant)
    improving = set(modes)-{"skipped"}
    for case in CASES:
        ref = inspect(root/(case+"_skipped")/"parity", case, "skipped")
        for mode in modes:
            if mode == "skipped":
                continue
            candidate = inspect(root/(case+"_"+mode)/"parity", case, mode)
            for length in (32, 33, 1537, 1584):
                for which in ("sum", "peak"):
                    before = slice_work(ref, length, which)
                    after = slice_work(candidate, length, which)
                    gain = percent(before, after)
                    if min(gain)<=0:
                        improving.discard(mode)
                    print(case, mode, length, which, before, after, gain)
    print("Improved every static measure", sorted(improving))


def main():
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("action", choices=("stage", "build", "audit", "local", "chain", "physical"))
    cli.add_argument("directory", type=Path, nargs="?")
    cli.add_argument("--modes", nargs="+", choices=ALL_MODES, default=MODES)
    cli.add_argument("--toolkit", type=Path, default=Path("/var/tmp/gfn-cuda"))
    args = cli.parse_args()
    if args.action in ("stage", "build", "audit") and args.directory is None:
        cli.error("select a trials directory")
    if args.action == "stage":
        stage_cases(args.directory, True, args.modes, variant)
    elif args.action == "build":
        for case in CASES:
            for mode in args.modes:
                print("Building", case, mode)
                native.build(args.directory/(case+"_"+mode), args.toolkit, arms=("parity",))
    elif args.action == "audit":
        audit(args.directory, args.modes)
    elif args.action == "local":
        with TemporaryDirectory() as folder:
            local(Path(folder))
    elif args.action == "physical":
        for mode in args.modes:
            with TemporaryDirectory() as folder:
                physical(Path(folder), mode)
    else:
        from gfn_discovery_parity_chain import replay
        from gfn_discovery_parity_kernel import sources

        for mode in args.modes:
            with TemporaryDirectory() as folder:
                replay(Path(folder), variant(sources(), mode))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable all comparison checks")
    main()
