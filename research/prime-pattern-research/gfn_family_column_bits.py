"""Keep the baseline column masks and choose distinct bits for opposite exchanges."""

from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory

from gfn_five_sources import _replace


MODES = ("S", "B", "R")
CASES = ("484", "below", "above")

FORWARD = """
            const Root root = table->first[1];
            const U sign = 1u-2u*U(lane>>4&1);
"""
FOLDED = """
            const U value = sign*U(root.value);
            const U negative = sign*U(table->first[0].quotient);
"""
INVERSE = """
            const U sign = 1u-2u*U(lane>>4&1);
            const Root root = table->first[1];
            const Root weight{S(sign*U(root.value)),S(sign*U(root.quotient))};
"""


def exchange(inverse):
    """Emit the hardware shuffle and its host replay from the same peer selectors."""
    source, dest = ("y", "x") if inverse else ("x", "y")
    device, host = [], []
    for j in range(8):
        i = j if inverse else j+(j&4)
        peer = i+8 if inverse else i+4
        keep = f"{dest}.r{i} = {source}.r{j};"
        device.extend([keep, f"{dest}.r{peer} = __shfl_xor_sync(0xffffffffu,{source}.r{j+8},16);"])
        host.extend([keep, f"{dest}.r{peer} = sent[lane^16].r{j+8};"])
    indent = "\n            "
    return ("\n#if defined(__CUDACC__) || defined(__CUDA__)"+indent+indent.join(device)
            +"\n#else"+indent+f"if (capture) {{ sent[lane] = {source}; return; }}"
            +indent+indent.join(host)+"\n#endif\n")


def front(mode):
    code = FORWARD
    if mode == "B":
        code += FOLDED
    for j in range(8):
        code += f"""
            {{
                const U plain = U(x.r{j});
                const S other = x.r{j+8};"""
        if mode == "B":
            code += """
                const U high = U(oriented::rounded_high(other,root.quotient));
                const U keep = plain+U(other)*value+high*negative;"""
        else:
            code += """
                const U term = U(oriented::times(other,root,q));
                const U keep = plain+sign*term;"""
        code += f"""
                x.r{j} = S(keep);
                x.r{j+8} = S(plain+plain-keep);
            }}"""
    return code+exchange(False)


def back():
    code = exchange(True)+INVERSE
    for j in range(8):
        code += f"            join<true>(x.r{j},x.r{j+8},weight,q,-q,false,false,false,false);\n"
    return code


def phase(header, mode, *, separate):
    assert mode in ("R","B")
    start = header.index("template<bool Before, bool Inverse, bool Held, class Roots>")
    end = header.index("\n}",start)+2
    body = header[start:end]
    body = _replace(body, "const int outside = lane%16+(outer/16)*32;",
                    "const int outside = lane%16+32*((outer/16&15)+(Inverse ? 128 : 64)*(outer>>8));")
    for i in range(16):
        offset = 16*(i%8+(i&4))+256*(i//8)
        body = _replace(body, f"+{i}*32*input_pitch]", f"+(Inverse ? {32*i} : {offset})*input_pitch]")
        offset = 16*(i%8)+256*(i//8)
        body = _replace(body, f"+{i}*32*output_pitch]", f"+(Inverse ? {offset} : {32*i})*output_pitch]")
    first = body.index("            x = column_run<false,1,1>")
    last = body.index("            y = column_run<false,4,2>")
    forward = front(mode)
    if "using parity_oriented::Root;" in header:
        from gfn_discovery_match_t4 import isolate
        forward = isolate(forward)
    body = body[:first]+forward+body[last:]
    first = body.index("#if defined(__CUDACC__)",body.index("y = column_run<true,4,2>"))
    last = body.index("\n",body.index("x = column_run<true,1,1>"))+1
    body = body[:first]+back()+body[last:]
    assert "exchange<" not in body and body.count("__shfl_xor_sync")==16
    if separate:
        body = _replace(body, "void column_phase(", "void mapped_phase(")
        return header[:end]+"\n\n"+body+header[end:]
    return header[:start]+body+header[end:]


def host(mode):
    import gfn_family_column_host as replay
    from gfn_family_column_repeat import typed_copy
    from subprocess import run

    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        replay.stage(folder)
        header = folder/"resident.cuh"
        header.write_text(phase(typed_copy(header.read_text()),mode,separate=False))
        run(["clang++", "-std=c++17", "-O2", "-Wall", "-Wextra", "-Werror",
             "-fsanitize=undefined", "-fno-sanitize-recover=all", "-I", folder,
             Path(replay.__file__).with_suffix(".cpp"), "-o", folder/"check"],check=True,timeout=60)
        run([folder/"check"],check=True,timeout=90)


def mapping():
    for inverse in (False, True):
        covered, bases = set(), set()
        counts = Counter()
        for i in range(16):
            offsets = []
            for lane in range(512):
                outer = (lane&239) | ((lane&16)<<4) | ((lane&256)>>4)
                t = 2*((lane//32)%8)+lane//256
                h = (lane>>4)&1
                j = i%8
                digit = j if inverse else j+(j&4)
                mask = (8 if inverse else 4)*h
                row = (outer//16&15)+(128 if inverse else 64)*(outer>>8)
                row += 16*digit+256*(i//8)
                assert row==t+16*(digit^mask)+256*(i//8)
                peer = digit^(8 if inverse else 4)
                assert digit^mask==peer^((8 if inverse else 4)*(1-h))
                index = 32*row+lane%16
                offsets.append(index)
                covered.add(index)
            bases.add(tuple(p-offsets[0] for p in offsets))
            for j in range(0,512,32):
                addresses = offsets[j:j+32]
                assert len(set(p//8 for p in addresses))==4
                assert len(set(p//32 for p in addresses))==2
                counts[(addresses[16]-addresses[0])//32] += 1
        assert len(bases)==1 and covered=={32*r+c for r in range(512) for c in range(16)}
        print("Inverse, row gaps and warp counts",inverse,counts)


def sources():
    import gfn_family_column_pairs as pairs

    for case, mode, plan, source in pairs.sources():
        if mode!="S":
            continue
        for trial in MODES:
            files = source.copy()
            if trial!="S":
                files[pairs.TRANSFORM] = phase(source[pairs.TRANSFORM],trial,separate=True)
                files[pairs.DISPATCH] = pairs.dispatch(source[pairs.DISPATCH],"A","folded_transform")
            yield case,trial,plan,files


def stage(root, write):
    from gfn_family_column_extrema import compile_pair, setup
    digest = sha256()
    for case, mode, plan, files in sources():
        path = root/f"{case}_{mode}"
        if write:
            path.mkdir(parents=True)
        for name,text in sorted(files.items()):
            if write:
                (path/name).write_text(text)
            assert (path/name).read_bytes()==text.encode()
            digest.update(f"{path.name}/{name} {sha256(text.encode()).hexdigest()}\n".encode())
        if not write:
            continue
        with TemporaryDirectory() as tmp:
            folder = Path(tmp)
            setup(folder,files)
            compiled = compile_pair(folder,plan)
        if mode=="S":
            control = compiled
        for role in ("K1","K3"):
            assert compiled[role]==control[role]
        for role in ("S1","S3"):
            flow, memory, sites = compiled[role]
            assert flow==control[role][0]
            diff = Counter(dict(memory))
            diff.subtract(dict(control[role][1]))
            # R splits one 16-byte shared read into two words and one pair.
            expected = {"ld.shared.b32": 2, "ld.shared.b64": 1, "ld.shared.v4.b32": -1}
            assert {op:n for op,n in diff.items() if n} == (expected if mode=="R" else {})
        print(path.name,"resident PTX sites",len(sites))
    print("Source digest",digest.hexdigest())
    assert digest.hexdigest()=="ddcc7bac125a7788d83df4fcbac7f4711f95346b7b3b96532d3d907b68578460"


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable verification assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("action",choices=("mapping","host","stage","check"))
    parser.add_argument("root",nargs="?",type=Path)
    args = parser.parse_args()
    if args.action=="mapping":
        mapping()
    elif args.action=="host":
        for arm in MODES[1:]:
            print(arm)
            host(arm)
    else:
        stage(args.root,args.action=="stage")
