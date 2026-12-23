"""Feed a shortened signed prefix to the next terminal dot on the five corrected fields."""
from argparse import ArgumentParser
from pathlib import Path
import re
from tempfile import TemporaryDirectory
from textwrap import indent

from gfn_discovery_rotated_joint import END, FINISH, JOIN, START
from gfn_discovery_rotated_mad import WIDE
from gfn_five_sources import _replace
from gfn_fourth_anchor import COMBINE, CORRECT
from gfn_fourth_link import linked, panels, port_data
from gfn_fourth_port import dense, rounded
from gfn_fourth_split import function


def explicit_dot(expression, initial):
    result = initial
    for term in expression.split(" + "):
        match = re.fullmatch(r"I\(((?:2\*)?x[0-7])\)\*([xz][0-7])",term)
        assert match, term
        result = f"wide_add({match[1]},{match[2]},{result})"
    return result


def wide_helpers():
    source = Path(__file__).with_name("gfn_family_quartet.hpp").read_text()
    add = function(source,"PAIR_INLINE oriented::I wide_add(")
    add = _replace(add," && defined(QUARTET_WIDE_MAD)","")
    short = _replace(WIDE,"oriented::I(S(z>>32))*d+U(z)", "wide_add(S(z>>32),d,U(z))")
    finish = """PAIR_INLINE S scan_finish(oriented::I z, S q) {
    const S correction = S(U(z)*(2u-U(q)));
    return S(wide_add(-q,correction,z)>>32);
}

"""
    return add+"\n\n"+short+finish


def scan(header, anchor, explicit):
    """Extract the exact centered input, wrapping roots and mixed dot terms."""
    assert anchor in (0,4)
    dot = function(header, "PAIR_INLINE void dot8(")
    variables = dot[dot.index("    using oriented::I;"):dot.index("    raw[0] =")]
    expressions = []
    for i in range(8):
        prefix = f"    raw[{i}] = (Negative ? raw[{i}] : 0) + "
        line, = [row for row in dot.splitlines() if row.startswith(prefix)]
        assert line.endswith(";") and line.count("I(")==5-i%2
        expressions.append(line[len(prefix):-1])
    body = ["template<bool Negative>",
            "PAIR_INLINE S scan_child(S* v, Root w, S q) {",
            variables.rstrip(), "    I right = 0;"]
    if anchor:
        body.append("    I left = 0;")
    for offset in range(8-anchor):
        if offset < anchor:
            i = anchor-1-offset
            body.append(f"    left = scan_term(left + {expressions[i]},q);")
            body.append(f"    v[{i}] = oriented::finish(left,q);")
        j = offset+anchor
        output = "-oriented::finish(right,q)" if offset else "0"
        body.append(f"    v[{j}] = {output};")
        if j==7:
            # The last dot is only consumed in the total. Skip its shortening.
            body.append(f"    right = right + {expressions[j]};")
        else:
            body.append(f"    right = scan_term(right + {expressions[j]},q);")
    add_left = "v[0] + " if anchor else ""
    body.append("    return "+add_left+"oriented::finish(right,q);")
    child = "\n".join(body)+"\n}\n\n"
    if not explicit:
        return WIDE+child
    for i,expr in enumerate(expressions):
        name = "left" if i<anchor else "right"
        child = _replace(child,name+" + "+expr,explicit_dot(expr,name))
    return wide_helpers()+child.replace("oriented::finish(", "scan_finish(")


def variant(data, anchor, explicit=False):
    """Keep the ordinary path chained and branch only after loading the end roots."""
    original = data[rounded.LAYOUT]
    header = _replace(original, "const W ratio = (q-v)*reciprocal%q*((q+1)/2)%q;",
                      "const W ratio = (q-v)*reciprocal%q;")
    first = header.index("PAIR_INLINE S relative_scan(")
    last = header.index("PAIR_INLINE int column_lane",first)
    opening, rest = START.split("    I a[8], b[8];")
    fixed = "    I a[8], b[8];"+rest+JOIN+FINISH
    corrected = "    S low, high;\n"+CORRECT.replace("anchor_four(x,q)", "scan_child<false>(x,w,q)")
    corrected = _replace(corrected, "anchor_four(x+8,q)", "scan_child<true>(x+8,w,q)")
    if not anchor:
        corrected = _replace(corrected, "-nearest_word(x[0]+x[8],q)", "")
        corrected = _replace(corrected, "-nearest_word(x[0]-x[8],q)", "")
    terminal = (opening+"    if (q<=last_variable) {\n"+indent(corrected+COMBINE,"    ")+
                "    } else {\n"+indent(fixed,"    ")+"    }\n"+END)
    result = data.copy()
    result[rounded.LAYOUT] = header[:first]+scan(header,anchor,explicit)+terminal+header[last:]
    assert [key for key in result if result[key]!=data[key]]==[rounded.LAYOUT]
    return result


def variants(public):
    yield "public",public
    for name,anchor in (("four",4),("zero",0)):
        yield name,variant(public,anchor)
        yield name+"_mad",variant(public,anchor,True)


def stage(folder,write):
    from gfn_discovery_match_t4 import manifest
    from gfn_family_spacing_launch import exponent, plan
    from gfn_fourth_link import record

    bits = exponent(plan().radix).digits(2)[1:]
    assert len(bits)==1<<20 and bits[28:1612].count("1")==800
    public = linked(panels()["public"],False)
    for name,files in variants(public):
        dest = folder.resolve()/name
        if write:
            dest.mkdir(parents=True)
        for key, body in files.items():
            if write:
                (dest/key).write_text(body)
            assert (dest/key).read_text()==body
        print("Matched sources",name,manifest(files))
        if not write:
            record(dest,bits)


def endpoints(explicit):
    for location in ("low","high"):
        radix = panels()[location]
        data = port_data(radix,False)
        for anchor in (4,0):
            print("Endpoint, anchor, explicit",location,anchor,explicit)
            with TemporaryDirectory() as folder:
                dense(Path(folder),radix,variant(data,anchor,explicit))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable the source checks")
    parser = ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--stage",type=Path,help="Write matched linked sources to a new folder")
    mode.add_argument("--verify",type=Path,help="Check staged sources and the full host launch trace")
    mode.add_argument("--explicit",action="store_true",help="Check the explicit wide-add fallback")
    args = parser.parse_args()
    if args.stage or args.verify:
        stage(args.stage or args.verify,args.stage is not None)
    else:
        endpoints(args.explicit)
