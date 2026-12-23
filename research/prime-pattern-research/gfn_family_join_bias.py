"""Build equivalent inverse-root decoders in the linked fourth-power square."""

from argparse import ArgumentParser
from functools import partial
from itertools import combinations
from pathlib import Path

import gfn_family_join_residue as join
from gfn_five_sources import _replace
from gfn_fourth_link import linked, panels
from gfn_fourth_port import rounded


EXPRESSIONS = {
    "plus": "oriented::high(t+1,q)",
    "field": "S((oriented::I(t)*q+oriented::I(q))>>32)",
    "low": "S((oriented::I(t)*q+oriented::I(2u-U(q)))>>32)",
    "quarter": "S((oriented::I(t)*q+(oriented::I(1)<<30))>>32)",
}
ROOTS = ("shared.a", "reflected.b", "shared.b", "reflected.a")
INITIAL = ("original", "keep_outer", "keep_inner",
           *(name+"_"+level for name in EXPRESSIONS for level in ("outer", "both")))
PAIRS = tuple("keep_"+str(i)+str(j) for i, j in combinations(range(4), 2))
MIXED = tuple(mode.replace("keep", "plus") for mode in PAIRS)
BATCHES = {"initial": INITIAL, "pairs": PAIRS, "mixed": MIXED}
ALTERNATIVES = INITIAL[1:]+PAIRS+MIXED


def variant(files, mode):
    """Only change the common depth-three inverse lookup."""
    data = variant(files, "plus_both") if mode in MIXED else join.combined(files, True)
    if mode == "original":
        return data
    header = data[rounded.LAYOUT]
    if mode in ("keep_outer", "keep_inner"):
        base = 8192 if mode == "keep_outer" else 512
        header = _replace(header, "Inverse && Base>=512) {", f"Inverse && Base=={base}) {{")
    elif mode in PAIRS+MIXED:
        function = "recover_inverse<Base>" if mode in MIXED else "recover_inverse"
        for digit in mode[-2:]:
            root = ROOTS[int(digit)]
            call = f"{function}({root}.quotient,q)"
            header = _replace(header, call, f"Base==512 ? {root} : {call}")
    else:
        name, scope = mode.split("_")
        assert scope in ("outer", "both")
        # Leave the original quotient available for the high product in the inverse.
        helper = "PAIR_INLINE Root recover_inverse(S t, S q) {"
        header = _replace(header, helper, "template<int Base>\n"+helper)
        for root in ROOTS:
            call = f"recover_inverse({root}.quotient,q)"
            header = _replace(header, call, call.replace("inverse(", "inverse<Base>("))
        old = "    return {oriented::rounded_high(t,q),t};"
        new = "    return {"+EXPRESSIONS[name]+",t};"
        if scope == "outer":
            new = "    if constexpr (Base==8192) return {oriented::rounded_high(t,q),t};\n"+new
        start = header.index(helper)
        end = header.index("template<int Count>", start)
        header = header[:start]+_replace(header[start:end], old, new)+header[end:]
    return data | {rounded.LAYOUT: header}


def sources(batch, selected=None):
    radices = panels() | {"balanced": 4*join.BALANCED**4}
    if batch == "confirm":
        assert selected in ALTERNATIVES
        for name in ("low", "high", "balanced"):
            yield name, variant(linked(radices[name], False), selected)
    else:
        files = linked(radices["public"], False)
        for mode in BATCHES[batch]:
            yield mode, variant(files, mode)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with source and replay checks enabled")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("action", choices=(*BATCHES, "confirm", "connected"))
    cli.add_argument("folder", nargs="?", type=Path)
    cli.add_argument("--mode", choices=ALTERNATIVES)
    args = cli.parse_args()
    if args.action in ("confirm", "connected") and not args.mode:
        cli.error("Provide the selected mode")
    if args.action == "connected":
        join.connected({args.mode: partial(variant, mode=args.mode)})
    elif args.folder is None:
        cli.error("Specify an empty output directory")
    else:
        print(join.stage(args.folder, True, sources(args.action, args.mode)))
