"""Repack the two middle runs and recover one of the three deep root words."""

from argparse import ArgumentParser
from pathlib import Path

from gfn_five_sources import _replace

CONTROL = "shared_both"
# Changes are independent. The middle retains B's ordinary and reciprocal
# high words in every case, including when the low word is reconstructed.
ARMS = {
    CONTROL: set(),
    "twins": {"twins"},
    "starts": {"starts"},
    "paired": {"twins", "starts"},
    "header": {"header"},
    "limb": {"limb"},
    "light": {"limb", "header"},
    "merged": {"limb", "twins", "starts"},
    "all": {"limb", "twins", "starts", "header"},
}
FOLLOWUP = {
    "outer": {"starts", "outer"},
    "inner": {"starts", "inner"},
    "rounded": {"starts", "limb"},
    "floor": {"limb", "floor"},
    "floor_outer": {"starts", "outer", "limb", "floor"},
    "floor_inner": {"starts", "inner", "limb", "floor"},
    "floor_both": {"starts", "limb", "floor"},
}
VECTOR = {
    "vector": {"vector"},
    "vector_starts": {"vector", "starts"},
    "vector_limb": {"vector", "limb"},
    "vector_both": {"vector", "starts", "limb"},
}
MODES = ARMS | FOLLOWUP | VECTOR

SPARE = """    Root first[17480];
    RootTwin starts[512+8192];
    RootTwin metadata;
    Root padding_slots[74];"""

PRIVATE = """            if (b >= 512) {
                const Root* reflected = out.data()+b+(b-1-i);
                twin[3*b] = {f[6*b], reflected[6*b]};
            } else {
                twin[3*b] = {f[6*b], f[4*b]};
            }"""

INVERSE = """        if constexpr (Base>=512 && Inverse && Depth==2) {
            const int j = Base-1-i;
            constexpr int forward = 7*prior+2*Base;
            const auto left = table->twins[forward+i];
            const auto right = table->twins[forward+j];
            const auto ends = table->twins[forward+Base+i];
            return {{ends.b, left.b, right.b, ends.a}};
        } else """

STARTS = """        if constexpr (Base>=512 && Depth==0) {
            const auto both = table->starts[(Base==512 ? 0 : 512)+i];
            if constexpr (Inverse) return {{both.b}};
            return {{both.a}};
        } else """


def vector_layout(source):
    source = _replace(source, "struct Bank {", """struct alignas(8) HighPair {
    S natural, reciprocal;
};
struct Bank {""")
    source = _replace(source, "    S tail[2*deep];\n    S back[deep];",
                      "    S tail[deep];\n    HighPair high_pair[deep];")
    source = _replace(source, "bank->tail[deep+i] =", "bank->high_pair[i].natural =")
    source = _replace(source, "bank->back[i] =", "bank->high_pair[i].reciprocal =")
    source = _replace(source,
                      "    const S t = Back ? table->back[index-deep] : table->tail[index-deep];",
                      """    const auto pair = table->high_pair[index-(Back ? deep : 2*deep)];
    const S t = Back ? pair.reciprocal : pair.natural;""")
    return _replace(source, """        S natural = table->tail[start];
        S reciprocal = table->back[start-deep];""",
                    """        const auto pair = table->high_pair[start-deep];
        S natural = pair.natural;
        S reciprocal = pair.reciprocal;""")


def layout(source, arm, *, force_floor=False):
    changes = MODES[arm]
    if not changes:
        return source
    if changes & {"starts", "header"}:
        source = _replace(source, "    Root first[single_capacity];", SPARE)
        source = _replace(source, "static_assert(unit_slot < single_capacity);",
                          "static_assert(unit_slot < 17480);")
    anchor = "        const int i = start-Base;\n        if constexpr (Depth==0) {"
    prefix = ""
    if "starts" in changes:
        original = "            bank->first[2+2*prior+b+i] = r[0];"
        source = _replace(source, original, original + """
            if (b >= 512) bank->starts[(b==512 ? 0 : 512)+i] = {f[0],r[0]};""")
        condition = "Base>=512"
        if "outer" in changes:
            condition = "Base==512"
        if "inner" in changes:
            condition = "Base==8192"
        prefix += STARTS.replace("Base>=512", condition)
    if "twins" in changes:
        source = _replace(source,
                          "// Depth two uses groups (0,1) or (3,1), duplicating group 1.",
                          "// The middle reuses the two forward copies of group 1.")
        source = _replace(source, "            twin[3*b] = {f[6*b], f[4*b]};", PRIVATE)
        prefix += INVERSE.lstrip() if prefix else INVERSE
    if prefix:
        source = _replace(source, anchor,
                          "        const int i = start-Base;\n" + prefix + "if constexpr (Depth==0) {")
    if "header" in changes:
        marker = "    for (int b=2; b<deep; b*=16) {"
        source = _replace(source, marker,
                          "    bank->metadata = {out[0],bank->first[unit_slot]};\n" + marker)
        left, right = source.split("void __launch_bounds__(256,3) middle(")
        right = _replace(right, "    const S q = table->first[0].value;",
                         "    const auto meta = table->metadata;\n    const S q = meta.a.value;")
        source = left + "void __launch_bounds__(256,3) middle(" + right
        source = _replace(source, "        const Root unit = table->first[unit_slot];",
                          "        const auto meta = table->metadata;\n        const Root unit = meta.b;")
    if "limb" in changes:
        source = _replace(source, "        const Root w{t,table->tail[start-deep]};",
                          "        const Root w = expand_weight(t,-q,unit);")
    if "floor" in changes or force_floor:
        assert "limb" in changes
        source = _replace(source, "    return {t,encode_product(residue,unit)};", """
    const S lower = oriented::high(residue,unit.quotient);
    return {t,S(U(residue)*U(unit.value)+U(lower))};""")
    if "vector" in changes:
        source = vector_layout(source)
    return source


def variant(data, arm):
    from gfn_discovery_middle_reuse import variant as reuse
    from gfn_discovery_parity_kernel import rounded

    result = reuse(data, CONTROL)
    result[rounded.LAYOUT] = layout(result[rounded.LAYOUT], arm)
    return result


def stage(folder, write, arms=ARMS):
    from gfn_discovery_terminal_native import stage_cases

    stage_cases(folder, write, arms, variant)


def host(folder, use_floor):
    from fractions import Fraction
    from gfn_discovery_parity_grid import PRIMES
    from gfn_discovery_parity_kernel import rounded, sources

    folder.mkdir(parents=True, exist_ok=True)
    files = variant(sources(), CONTROL)
    original = files.pop(rounded.LAYOUT)
    for name, source in files.items():
        (folder/name).write_text(source)
    for name, arm in (("prior", CONTROL), ("trial", "all")):
        text = layout(original, arm, force_floor=use_floor and arm == "all")
        text = text.replace("namespace pair_transform", "namespace " + name)
        (folder/(name+".cuh")).write_text(text)
    assert len(PRIMES) == len(set(PRIMES)) == 64
    word = 1 << 32
    # All three bounds grow less favorable as the field grows.
    q = int(max(PRIMES))
    rounding = 1 if use_floor else Fraction(1, 2)
    low_error = rounding + Fraction(q//2, 2*word)
    margin = Fraction(word, 2*q) - Fraction(5, 4) - low_error/2
    assert margin > 0 and low_error < Fraction(word, 2*q)
    print("Signed decode margin", float(margin), "at", q)
    fields = ",".join(map(str, PRIMES))
    (folder/"fields.hpp").write_text(
        f"constexpr bool use_floor = {str(use_floor).lower()};\n"
        f"constexpr int32_t fields[] = {{{fields}}};\n")


def physical(folder, arm):
    """Replay full-length polynomial squares against a geometric-series oracle."""
    from subprocess import run
    from gfn_discovery_ordinary import plan as second
    from gfn_discovery_parity_check import N, R, output_limit
    from gfn_discovery_parity_kernel import plan, rounded, sources
    from gfn_discovery_parity_transform import host_source
    from gfn_pair_connected import COMPILER

    records = []
    for field_plan in (plan(), second()):
        for q, denominator, target, scale in field_plan.fields:
            expected = target * pow(denominator, -1, q) % q
            assert (scale * scale * (N // 8) - expected * R) % q == 0
            records.append((q, scale, expected, output_limit(q)))
    assert len(records) == 22
    folder.mkdir(parents=True, exist_ok=True)
    files = variant(sources(), arm)
    for name in (rounded.LAYOUT, rounded.ARITHMETIC, "gfn_dither_ntt.h"):
        (folder/name).write_text(files[name])
    path = folder/"physical.cpp"
    body = host_source(records)
    if "vector" in MODES[arm]:
        body = _replace(body, "w->tail[deep+7] = w->tail[deep+6];",
                        "w->high_pair[7].natural = w->high_pair[6].natural;")
    path.write_text(body)
    binary = folder/"physical"
    run([*COMPILER, "-I", folder, "-I", rounded.ROOT, path, "-o", binary],
        check=True, timeout=60)
    run([binary], check=True, timeout=120)
    print("Physical coefficients validated", arm, N*len(records))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with source and arithmetic checks enabled")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("host", "stage", "check", "physical"))
    parser.add_argument("folder", type=Path)
    parser.add_argument("--arm", choices=MODES, default="all")
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--followup", action="store_true")
    group.add_argument("--vector", action="store_true")
    args = parser.parse_args()
    if args.action == "host":
        host(args.folder, args.followup)
    elif args.action == "physical":
        physical(args.folder, args.arm)
    else:
        collection = FOLLOWUP if args.followup else ARMS
        stage(args.folder, args.action == "stage", VECTOR if args.vector else collection)
