"""Check and compile less expensive modular folds for the fixed-index eight-term GFN square."""

from argparse import ArgumentParser
from collections import Counter
from pathlib import Path
from tempfile import TemporaryDirectory

import gfn_direct_sass as native


# The compiler may recompute a negation per value. Pass the negative
# prime in the unused second word of the first root to test sharing it.
def negative_word(source, *, sign):
    from gfn_five_sources import _replace

    source = _replace(source, "out[0] = {S(q),0};", "out[0] = {S(q),-S(q)};")
    source = _replace(source, "S fold(S a, S q) {\n    return S(U(a)-U(a>>30)*U(q));",
                      "S fold(S a, S nq) {\n    return S(U(a)+U(a>>30)*U(nq));")
    source = _replace(source, "Root root, S q, bool reverse, bool cheap)",
                      "Root root, S q, S nq, bool reverse, bool cheap)")
    source = _replace(source, "Root root, S q, bool swap, bool direct, bool cheap)",
                      "Root root, S q, S nq, bool swap, bool direct, bool cheap)")
    for x in ("input", "sum"):
        source = _replace(source, f"fold({x},q)", f"fold({x},nq)")
        if sign:
            source = _replace(source, f"lift_negative({x},q)", f"lift_negative({x},nq)")
    if sign:
        source = _replace(source, "S lift_negative(S a, S q) {\n    return a+(a<0 ? q : 0);",
                          "S lift_negative(S a, S nq) {\n    return S(U(a)+U(a>>31)*U(nq));")
    if "struct alignas(16) RootTwin" in source:
        source = _replace(source, "S q, Root w) {", "S q, const Bank* table, Root w) {")
        assert source.count(",q,roots.group[") == 32
        source = source.replace(",q,roots.group[", ",q,w,roots.group[")
    assert source.count(",w,q,false,false);") == 8
    source = source.replace(",w,q,false,false);", ",w,q,table->first[0].quotient,false,false);")
    source = _replace(source, "(a,b,w,q,swap,direct,", "(a,b,w,q,table->first[0].quotient,swap,direct,")
    source = _replace(source, "(a,b,w,q,!direct && reverse,", "(a,b,w,q,table->first[0].quotient,!direct && reverse,")
    return _replace(source, "fold(a+b,q);", "fold(a+b,table->first[0].quotient);")


def negative_forward(source):
    """Form -U inside forward split so the addend instead of a factor changes sign."""
    from gfn_five_sources import _replace
    source = _replace(source, "const S x = cheap ? lift_negative(input,q) : fold(input,q);",
                      "const S x = cheap ? -lift_negative(input,q) : S(U(input>>30)*U(q)-U(input));")
    source = _replace(source, "const S sum = (x-q)+y;", "const S sum = S(U(y)-U(x)-U(q));")
    return _replace(source, "const S difference = x-y;", "const S difference = -x-y;")


def half_terminal(source):
    """Center only the first three positive slots exactly. Use the proved mask 0xf8."""
    from gfn_five_sources import _replace
    old = "PAIR_INLINE void square8(S* v, Root w, S q) {"
    source = _replace(source, "template<bool Negative>\n"+old, """PAIR_INLINE S half_fold(S x, S nq) {
    return S(U(x)+U((x+(1<<29))>>30)*U(nq));
}

template<bool Negative>
PAIR_INLINE void square8(S* v, Root w, S q, S nq) {""")
    for i in range(8):
        center = f"oriented::center(v[{i}],q)"
        fold = f"half_fold(v[{i}],nq)"
        source = _replace(source, center, fold if i >= 3 else f"Negative ? {fold} : {center}")
    source = _replace(source, "if constexpr (Negative) return oriented::center(z,q);",
                      "if constexpr (Negative) return half_fold(z,nq);")
    nq = "table->first[0].quotient" if "out[0] = {S(q),-S(q)};" in source else "-q"
    source = _replace(source, "square8<false>(x,w,q);", f"square8<false>(x,w,q,{nq});")
    return _replace(source, "square8<true>(x+8,w,q);", f"square8<true>(x+8,w,q,{nq});")


NAMES = ("control", "forward", "shift", "both", "half", "twin", "shift_half",
         "both_half", "twin_shift", "twin_both", "twin_shift_half", "twin_both_half")


def layout(name):
    from gfn_direct_sixteen import floor, middle_layout
    from gfn_twinned_roots import layout as twinned
    assert name in NAMES
    source = native.fixed(middle_layout(floor.layout(forward=True, inverse=True)), direct=False)
    if "twin" in name:
        source = twinned(source)
    if name == "forward":
        source = negative_forward(source)
    if "shift" in name or "both" in name:
        source = negative_word(source, sign="both" in name)
    if "half" in name:
        source = half_terminal(source)
    return source


def stage(root):
    from gfn_direct_sixteen import rounded

    for name in NAMES:
        folder = root/name
        folder.mkdir(parents=True, exist_ok=True)
        (folder/rounded.LAYOUT).write_text(layout(name))
        (folder/rounded.ARITHMETIC).write_text(rounded.arithmetic())
        (folder/"gfn_dither_ntt.h").write_bytes((rounded.ROOT/"gfn_dither_ntt.h").read_bytes())
        (folder/"square.cu").write_text(native.UNIT)
    assert layout("control") == native.generate()["fixed_row8"]
    print("Source map", native.fingerprint(root, NAMES))


def host(arm):
    from gfn_direct_sixteen import padded_host, quartet, rounded
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        (folder/rounded.ARITHMETIC).write_text(rounded.arithmetic())
        (folder/rounded.LAYOUT).write_text(layout(arm))
        quartet.check(folder, host_program=lambda: padded_host(True, row=True), omitted_scale=4)


def audit(root):
    digest = native.fingerprint(root, NAMES)
    print("Source map", digest)
    assert digest == "9c8d9374c63f694426bd063710f9e66f5da90387b9cc1af508260af60a4e16d5"
    print("name, forward middle inverse visits, registers, stack/store/load, low high wide, global 128-bit, predicated")
    for arm in NAMES:
        folder = root/arm
        first = native.assembly((folder/"assembly.txt").read_text(), False)
        other = native.assembly((folder/"second.txt").read_text(), True)
        usage = native.resources(folder)
        assert first == other and first.keys() == usage.keys()
        totals = Counter()
        visits, regs, spills = [], [], []
        masked = 0
        for tag in ("ILb0", "6middle", "ILb1"):
            name, = (key for key in first if tag in key)
            ops, spans, pred = native.path(first[name])
            assert not spans and ops["BAR.SYNC"] == (2 if tag == "6middle" else 1)
            assert ops["STG.E.SYS"] == 16 and usage[name][4] == (17408 if tag == "6middle" else 32768)
            visits.append(ops.total())
            regs.append(usage[name][0])
            spills.append(sum(usage[name][1:4]))
            totals.update(ops)
            masked += pred
        if arm == "control":
            assert visits == [803,1827,800] and regs == [63,80,63] and not any(spills)
        print(arm, visits, sum(visits), regs, spills, totals["IMAD"], totals["IMAD.HI"],
              totals["IMAD.WIDE"], sum(v for op,v in totals.items() if op.startswith("LDG.")),
              totals["LDG.E.128.SYS"], masked)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    cli = ArgumentParser(description=__doc__)
    tasks = cli.add_subparsers(dest="task", required=True)
    for command in ("stage", "audit"):
        tasks.add_parser(command).add_argument("root", type=Path)
    build = tasks.add_parser("build")
    build.add_argument("root", type=Path)
    build.add_argument("toolkit", type=Path)
    tasks.add_parser("host").add_argument("arm", choices=NAMES)
    args = cli.parse_args()
    if args.task == "stage":
        stage(args.root)
    elif args.task == "build":
        native.build(args.root, args.toolkit.resolve(), NAMES)
    elif args.task == "audit":
        audit(args.root)
    else:
        host(args.arm)
