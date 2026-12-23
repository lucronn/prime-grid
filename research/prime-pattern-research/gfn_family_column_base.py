"""Hoist the external port before the sixteen displacements of each resident column."""

from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory

import gfn_family_column_bits as bits
import gfn_family_column_pairs as pairs
from gfn_five_sources import _replace


MODES = ("S", "B", "R", "BA", "BP", "BPL")
MAPS = {"B": "S", "R": "S", "BA": "A", "BP": "P", "BPL": "P"}
SIGNATURE = "template<bool Before, bool Inverse, bool Held, class Roots>"


def hoist(phase):
    phase = _replace(phase,
        "const int outside = lane%16+32*((outer/16&15)+(Inverse ? 128 : 64)*(outer>>8));",
        """const U outside = (U(outer)&15u) | ((U(outer)&240u)<<1)
                      | ((U(outer)&256u)<<(Inverse ? 4 : 3));""")
    for operation, expr, pointer in (
        ("src", "Inverse ? inside : outside", "const U* input"),
        ("dst", "Inverse ? outside : inside", "U* output"),
    ):
        anchor = f"{operation}[({expr})+"
        assert phase.count(anchor) == 16
        start = phase.rindex("\n", 0, phase.index(anchor)) + 1
        phase = (phase[:start] + f"        {pointer} = {operation} + ({expr});\n"
                 + phase[start:].replace(anchor, pointer.split()[-1]+"["))
    return phase


def last_join(phase, namespace):
    for j in range(8):
        old = f"join<true>(x.r{j},x.r{j+8},weight,q,-q,false,false,false,false);"
        new = f"""{{
                const S sum = x.r{j}+x.r{j+8};
                const S delta = x.r{j+8}-x.r{j};
                const S high = {namespace}::rounded_high(sum,4);
                x.r{j} = S(U(sum)+U(high)*U(table->first[0].quotient));
                x.r{j+8} = {namespace}::times(delta,weight,q);
            }}"""
        phase = _replace(phase, old, new)
    return phase


def transform(header, mode):
    """Make a second phase for the resident path, preserving the original K path."""
    mapped = bits.phase(header, mode[0], separate=False)
    start = header.index(SIGNATURE)
    end = header.index("\n}", start)+2
    mapped_end = mapped.index("\n}", start)+2
    if MAPS[mode] == "S":
        extra = _replace(mapped[start:mapped_end], "void column_phase(", "void mapped_phase(")
    else:
        joined = pairs.transform(mapped, MAPS[mode])
        extra = joined[mapped_end+2:len(joined)-len(mapped[mapped_end:])]
    extra = hoist(extra)
    if mode == "BPL":
        namespace = "parity_oriented" if "using parity_oriented::Root;" in header else "oriented"
        extra = last_join(extra, namespace)
    assert extra.count("void mapped_phase(") == 1 and extra.endswith("\n}")
    return header[:end]+"\n\n"+extra+header[end:]


def dispatch_mode(mode):
    return "P" if MAPS[mode] == "P" else "A"


def mapping():
    bits.mapping()
    for inverse in (False, True):
        shift = 4 if inverse else 3
        bad = 0
        for lane in range(512):
            u = (lane & 239) | ((lane & 16) << 4) | ((lane & 256) >> 4)
            base = (u & 15) | ((u & 240) << 1) | ((u & 256) << shift)
            wrong = (u & 15) | ((u & 240) << 1) | ((u & 256) << (7-shift))
            old = lane%16 + 32*((u//16 & 15) + (1 << (shift+3))*(u >> 8))
            assert base == old
            for i in range(16):
                address = base + offset(i, inverse)//4
                assert address%32 == lane%16 and 0 <= address < 16384-16
                bad += wrong != base
        assert bad == 4096
        print("Detected wrong shift", inverse, bad)
    for value in (-(1 << 31), (1 << 31)-1, *(
            (2*k+1)*(1 << 29)+d for k in range(-2, 2) for d in (-1, 0, 1))):
        assert ((value >> 29)+1) >> 1 == (4*value+(1 << 31)) >> 32


def offset(i, inverse):
    j = i % 8
    digit = j if inverse else j+(j & 4)
    return 2048*digit+32768*(i//8)


def host(mode):
    def render(header, layout):
        assert layout == dispatch_mode(mode)
        return transform(header, mode)
    with TemporaryDirectory() as tmp:
        pairs.host(Path(tmp), dispatch_mode(mode), layout_fn=render)


def sources(cases, modes):
    for case, arm, plan, original in pairs.sources():
        if arm != "S" or case not in cases:
            continue
        for mode in modes:
            data = original.copy()
            if mode != "S":
                data[pairs.TRANSFORM] = transform(original[pairs.TRANSFORM], mode)
                data[pairs.DISPATCH] = pairs.dispatch(
                    original[pairs.DISPATCH], dispatch_mode(mode), "folded_transform")
            yield case, mode, plan, data


def stage(root, cases, modes, write):
    from gfn_family_column_extrema import compile_pair, setup

    assert modes[0] == "S"
    digest = sha256()
    for case, mode, plan, data in sources(cases, modes):
        path = root/f"{case}_{mode}"
        if write:
            path.mkdir(parents=True)
        for name, body in sorted(data.items()):
            if write:
                (path/name).write_text(body)
            payload = (path/name).read_bytes()
            assert payload == body.encode()
            digest.update(f"{path.name}/{name} {sha256(payload).hexdigest()}\n".encode())
        if not write:
            continue
        with TemporaryDirectory() as tmp:
            folder = Path(tmp)
            setup(folder, data)
            compiled = compile_pair(folder, plan)
        if mode == "S":
            reference = compiled
        for key in ("K1", "K3"):
            assert compiled[key] == reference[key]
        for key in ("S1", "S3"):
            flow, memory, sites = compiled[key]
            assert flow == reference[key][0]
            diff = Counter(dict(memory))
            diff.subtract(dict(reference[key][1]))
            diff = {op: n for op, n in diff.items() if n}
            assert all(".shared." in op for op in diff)
            if key == "S1":
                first = len(sites), diff
            else:
                assert (len(sites), diff) == first
        print(path.name, "PTX sites, memory change", *first)
    print("Source digest", digest.hexdigest())
    if cases == ("484",):
        assert digest.hexdigest() == "a51b56176b94b3892e18048648e58ea61c112500b00bbede8e5ba5bce5099cc4"
    elif modes == ("S", "BP"):
        assert digest.hexdigest() == "3872b54d7d789bb102ca5c3cece332c1ba8524d4714201482c66b35172b73c00"
    return digest.hexdigest()


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable verification assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("mapping", "host", "stage", "check", "build", "audit"))
    parser.add_argument("root", nargs="?", type=Path)
    parser.add_argument("--endpoints", choices=MODES[1:])
    parser.add_argument("--toolkit", type=Path, default=Path("/var/tmp/gfn-cuda"))
    args = parser.parse_args()
    cases = ("below", "above") if args.endpoints else ("484",)
    modes = ("S", args.endpoints) if args.endpoints else MODES
    if args.action == "mapping":
        mapping()
    elif args.action == "host":
        for arm in modes[1:]:
            print(arm)
            host(arm)
    elif args.action == "build":
        pairs.build(args.root, args.toolkit, cases=cases, modes=modes)
    else:
        stage(args.root, cases, modes, args.action == "stage")
        if args.action == "audit":
            from gfn_family_column_base_audit import audit
            audit(args.root, cases, modes)
