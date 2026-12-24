"""Compile both 16/32 splits to SM75 PTX and check the odd split on the host."""

from pathlib import Path
from tempfile import TemporaryDirectory

import gfn_discovery_ordinary as ordinary
from gfn_discovery_parity_folds import chain, compile_variant, parity
from gfn_dither_device import row
from gfn_family_reverse_head import B, C, F, nearest, packed
from gfn_five_sources import _replace


def split(base, plan, odd):
    data = base.copy()
    header = parity.kernel.PLAN
    carry = parity.kernel.CARRY
    for a in (1, 3):
        weights = [nearest(a*x*F, plan.radix) for x in plan.cofactors]
        old = [nearest(w, B) for w in weights]
        hi = [2*(w//(2*C))+1 if odd else nearest(w, C) for w in weights]
        low = [w-C*h for w, h in zip(weights, hi, strict=True)]
        small = [w-B*h for w, h in zip(weights, old, strict=True)]
        assert max(map(abs, low)) <= C
        data[header] = _replace(data[header], row(old, 6), row(hi, 6))
        data[header] = _replace(data[header], row(small, 6), row(low, 6))
        whole = nearest(a*plan.t, plan.radix)
        fraction = nearest((a*plan.t-whole*plan.radix)*B, plan.radix)
        m, f = packed(whole, fraction)
        data[header] = _replace(data[header], f", {whole}, {fraction},", f", {m}, {f},")
    for src, dst in (("I(top)>>24", "I(top)>>32"),
                     ("I(low+(W(draw)<<32))>>24", "I(low+(W(draw)<<32))>>16"),
                     ("I(remainder)>>24", "I(remainder)>>32")):
        data[carry] = _replace(data[carry], src, dst)
    if odd:
        data[carry] = _replace(data[carry], "z^previous[0]^v[0]^v[1]^v[2]^v[3]^v[4]^v[5]",
                               "z^previous[0]^S(U(top))")
    return data


def compare(folder, plan):
    base = parity.sources(plan)
    ref = compile_variant(folder, base)
    roles = sorted(ref)
    print("Roles", *roles)
    print("Sites", plan.d, *(sum(ref[k][2].values()) for k in roles))
    passed = set()
    for odd in (False, True):
        result = compile_variant(folder, split(base, plan, odd))
        assert result.keys() == ref.keys()
        delta = [sum(result[k][2].values())-sum(ref[k][2].values()) for k in roles]
        changed = [k for k in roles if result[k][:2] != ref[k][:2]]
        print("Changes", plan.d, "odd" if odd else "nearest", *delta, "flow or memory", changed)
        if not changed and min(delta) < 0 and max(delta) <= 0:
            passed.add("odd" if odd else "nearest")
    return passed


def main():
    if not __debug__:
        raise RuntimeError("Enable the host arithmetic checks")
    first = parity.plan()
    with TemporaryDirectory() as temp:
        folder = Path(temp)
        choices = compare(folder, first) & compare(folder, ordinary.plan())
        print("Pass on both controls", sorted(choices), flush=True)
    with TemporaryDirectory() as temp:
        folder = Path(temp)
        chain.stage(folder, split(parity.sources(first), first, True))
        source = folder/"check.cpp"
        original = Path(chain.__file__).with_suffix(".cpp").read_text()
        source.write_text(_replace(original, "(top>>24)*plan.recip", "(top>>32)*plan.recip"))
        chain.compile_staged(folder, source=source)


if __name__ == "__main__":
    main()
