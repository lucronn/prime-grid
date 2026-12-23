"""Price the two compiled middle schedules and folded carries under the existing T4 proxy."""

from argparse import ArgumentParser
from hashlib import sha256
from math import ceil
from pathlib import Path

import gfn_discovery_float_native as native
from gfn_discovery_direct_paths import target, visit
from gfn_discovery_float_group import grouped
from gfn_discovery_float_middle_t4 import Trial
from gfn_discovery_match_t4 import manifest

MIDDLE = "60c74ddda6c4782039fcfe27122909ecaca70cdf147f24584557fd9b392e2d32"
FOLDED = "87181cfa9e016d1e2334926c1a07f150bf20c217dff17ec956bc9f6cefea692e"
ORIGINAL = "bd98e979128a403f54dce476980b71f3fcb935eabda3c74caf819b785aacbbbb"


def mixed(code):
    """Follow the uniform integer and FP warps through their own barriers."""
    assert code[3].startswith("@!P0 BRA ") and code[6] == code[9] == "@!P0 EXIT"
    split = target(code[3])
    back = code.index("EXIT")-1
    assert split == back+2 and code[back].startswith("@!P1 BRA ")
    top = target(code[back])
    assert (top, back, split) == (50, 1407, 1409)
    assert code[split+3] == "@P0 EXIT"
    end = code.index("EXIT", split)
    # Each converged warp jumps past the three-instruction divergence helper.
    setup = code[:top]+[code[back+1]]
    loop = [code[i] for i in visit(code, top, back, [])]+[code[back]]
    fp = code[:4]+code[split:split+4]+[code[i] for i in visit(code, split+4, end, [])]+[code[end]]
    assert [s for s in fp if "BAR.SYNC" in s] == ["BAR.SYNC 0x1, 0x200"]*2
    assert [s for s in loop if "BAR.SYNC" in s] == ["BAR.SYNC 0x2, 0x100"]*3
    assert all("LDL " not in s and "STL " not in s for s in setup+loop+fp)
    return native.work(setup), native.work(loop), native.work(fp)


def middle(folder):
    data = Trial.payload()
    assert manifest(data) == MIDDLE
    assert all((folder/name).read_bytes() == source.encode() for name, source in data.items())
    image = (folder/"square.cubin").read_bytes()
    assert image and (folder/"check").read_bytes().count(image) == 1
    print("Linked module", sha256(image).hexdigest())
    kernels, _ = native.listing(folder, 15)
    table = {}
    for name, code in kernels.items():
        regs, stack, shared = native.resources(folder, name)
        assert stack == 0
        if "8together" in name:
            assert regs == 80 and shared == 0
            setup, loop, fp = mixed(code)
            assert (table.setdefault("setup", setup) == setup).all()
            assert (table.setdefault("loop", loop) == loop).all()
            table["small" if "Lb1" in name else "large"] = fp
        elif "5eight" in name or "6middle" in name:
            assert regs == 80 and shared == 17408
            table["eight" if "5eight" in name else "K"] = native.work(code[:code.index("EXIT")+1])
    assert set(table) == {"setup", "loop", "small", "large", "eight", "K"}
    print("Matched paths", {k: v.tolist() for k, v in table.items()})
    return table


def price(k, pairs, packed, epochs, overlap):
    def cost(v):
        return native.pressure(v, overlap)

    # A 256-thread row uses half a 16-warp slot. The two 512-block
    # launches run sequentially. Each has its own final partial wave.
    def waves(blocks):
        return ceil(blocks/40)/2

    base = native.control_boundary(k, pairs, overlap)
    control = base+waves(11*512)*cost(k["M"])
    front = native.common_work(k, len(epochs))+native.boundary(epochs, packed, overlap)

    def mixed_cost(key, rows):
        return cost(2*packed[key]+packed["setup"]+rows*packed["loop"])

    savings = []
    for small, large in ((4, 4), (2, 3)):
        stage = waves(512)*(mixed_cost("small", small)+mixed_cost("large", large))
        stage += waves(512*(8-small-large))*cost(packed["eight"])
        savings.append(100*(1-(front+stage)/control))
    return 100*(front-base)/(control-base), *savings


def audit(root, original, reference):
    assert native.fingerprint(original) == ORIGINAL
    assert native.fingerprint(root, ("folded484", "folded538")) == FOLDED
    k, pairs = native.baseline(reference)
    packed = k | native.transforms(original/"transform") | middle(root/"final")
    assert (k["M"] == packed["K"]).all()
    for d in (484, 538):
        control, setup = native.carry_probe(original/f"control{d}", False)
        native.carry_probe(original/f"packed{d}", True)
        folded, init = native.carry_probe(root/f"folded{d}", True)
        delta = folded-control
        front = k["B"]+delta+init-setup
        if d == 484:
            packed.update(C=k["C"]+delta, B=front)
        assert (packed["C"] == k["C"]+delta).all() and (packed["B"] == front).all()
    epochs = native.packed_epochs(grouped)
    print("Wide weight, overlap, required middle saving %, B and T step savings %")
    for weight in (1, 2):
        control = native.prices(k, weight)
        trial = native.prices(packed, weight)
        for overlap in (1, .98, .9):
            row = price(control, pairs, trial, epochs, overlap)
            print(weight, overlap, *(round(float(v), 6) for v in row))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assembly checks")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("root", type=Path)
    cli.add_argument("original", type=Path)
    cli.add_argument("reference", type=Path)
    args = cli.parse_args()
    audit(args.root, args.original, args.reference)
