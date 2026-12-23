"""Build a 16-word parent square with a common subtotal for each output pair."""

from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
import re
from tempfile import TemporaryDirectory

from gfn_five_sources import _replace
from gfn_fourth_accumulate_ptx import counts, profile
from gfn_fourth_link import panels, port_data
from gfn_fourth_port import VARIABLE, dense, middle_histograms, rounded
from gfn_fourth_split import TERMINAL, function


PREPARE = """
    // sqrt(2) = r + 1/r for a primitive eighth root r.
    const W s = (power(root,length/4,q)+power(root,7*length/4,q))%q;
    if (s*s%q!=2) throw std::logic_error("invalid eighth root");
    bank->first[unit_slot] = wrapping_root(oriented::encode(U(s),q),q);
    const W normal = s*power(octet_weight,q-2,q)%q;
    const W reversed = s*octet_weight%q;
    W product = 1;
    for (int i=0; i<deep; ++i) {
        const W w = powers[deep+i];
        const W reciprocal = q-powers[2*deep-1-i];
        const W v = w*octet_weight%q;
        // Three centered inputs A=s*x, B=s*z*y/v and D=s*z*v*y.
        const W b = (i&2) ? normal*(reciprocal*reciprocal%q)%q : normal;
        const W d = (i&2) ? reversed : reversed*(w*w%q)%q;
        bank->split[i] = wrapping_root(oriented::encode(U(b),q),q);
        const Root scale = wrapping_root(oriented::encode(U(d),q),q);
        bank->ends[i] = {scale.value,scale.quotient};
"""


CENTER = """
    const int slot = start-deep;
    const Root unit = table->first[unit_slot];
    const Root base = table->split[slot];
    const auto ends = table->ends[slot];
    const Root weighted = {ends.root,ends.inverse};
    S a[8], b[8], d[8];
    #pragma unroll
    for (int i=0; i<8; ++i) {
        a[i] = decode_word(encode_product(x[i],unit),q);
        b[i] = decode_word(encode_product(x[i+8],base),q);
        d[i] = decode_word(encode_product(x[i+8],weighted),q);
    }
"""


CORRECT = """
    Root high_scale = {1,4};
    if (q<=last_variable) {
        const S low_sum = relative_scan(x,q);
        const S high_sum = relative_scan(x+8,q);
        const auto correction = table->correction[slot];
        const Root ratio = expand(correction.plus,q);
        high_scale = expand(correction.minus,q);
        const S common = oriented::times(low_sum+high_sum,ratio,q);
        const S low = nearest_word(common+x[0],q);
        const S high = nearest_word(common-low_sum+x[8],q);
        #pragma unroll
        for (int i=0; i<8; ++i) {
            x[i] = low-x[i];
            x[8+i] = high-x[8+i];
        }
    }
    #pragma unroll
    for (int i=0; i<8; ++i) {
        x[i] = fold(x[i],-q);
        x[i+8] = floor_times(x[i+8],high_scale,q);
    }
}
"""


def terms(row, shared):
    """Build one pair of integer dots. Choose one orientation of each edge."""
    common, low, high = [], [], []
    for left in range(8):
        right = (row-left) % 8
        if left > right:
            continue
        wrapped = left+right >= 8
        if left == right:
            square = [(f"a[{left}]", f"a[{left}]"), (f"d[{left}]", f"b[{left}]")]
            if wrapped:
                high.extend(square)
                low.append((f"2*a[{left}]", f"d[{left}]"))
            else:
                low.extend(square)
                high.append((f"2*a[{left}]", f"b[{left}]"))
            continue
        # All ordinary heads lie at 0..3, all wrapped heads at 5..7.
        i, j = (left, right) if wrapped else (right, left)
        if shared:
            second = f"d[{j}]" if wrapped else f"b[{j}]"
            common.append((f"2*a[{i}]", f"a[{j}]+{second}"))
            low.append((f"d[{i}]-a[{i}]", f"2*a[{j}]" if wrapped else f"2*b[{j}]"))
            high.append((f"b[{i}]-a[{i}]", f"2*d[{j}]" if wrapped else f"2*a[{j}]"))
        elif wrapped:
            low.extend([(f"2*a[{i}]", f"d[{j}]"), (f"2*a[{j}]", f"d[{i}]")])
            high.extend([(f"2*a[{i}]", f"a[{j}]"), (f"2*b[{i}]", f"d[{j}]")])
        else:
            low.extend([(f"2*a[{i}]", f"a[{j}]"), (f"2*d[{i}]", f"b[{j}]")])
            high.extend([(f"2*a[{i}]", f"b[{j}]"), (f"2*a[{j}]", f"b[{i}]")])
    return common, low, high


def evaluate(terms, explicit, initial="0"):
    if explicit:
        result = initial
        for left, right in terms:
            result = f"wide_add({left},{right},{result})"
        return result
    products = [f"I({left})*({right})" for left,right in terms]
    return " + ".join([initial, *products])


def helpers():
    from gfn_fourth_accumulate import wide_helpers

    source = wide_helpers()
    return (function(source, "PAIR_INLINE oriented::I wide_add(")+"\n"+
            function(source, "PAIR_INLINE S scan_finish(")+"\n")


def forced_control(data):
    """Apply the same wide MACs and signed finish to the old octet dots."""
    from gfn_fourth_accumulate import explicit_dot

    header = data[rounded.LAYOUT]
    dot = function(header,"PAIR_INLINE void dot8(")
    changed = dot
    for row in range(8):
        seed = f"(Negative ? raw[{row}] : 0)"
        prefix = f"    raw[{row}] = {seed} + "
        line, = [s for s in dot.splitlines() if s.startswith(prefix)]
        value = explicit_dot(line[len(prefix):-1],seed)
        changed = _replace(changed,line,f"    raw[{row}] = {value};")
    marker = "template<bool Negative>\n"+dot
    header = _replace(header,marker,helpers()+"template<bool Negative>\n"+changed)
    kernel = function(header,TERMINAL)
    header = _replace(header,kernel,kernel.replace("oriented::finish(","scan_finish("))
    return {**data,rounded.LAYOUT:header}


def terminal(shared, explicit, deferred):
    finish = "oriented::finish"
    if explicit:
        finish = "scan_finish"
    center = CENTER
    if deferred:
        center = _replace(center,"    const Root unit = table->first[unit_slot];\n","")
        center = _replace(center,"decode_word(encode_product(x[i],unit),q)","nearest_word(x[i],q)")
    code = [helpers() if explicit else "", TERMINAL, "    using oriented::I;", center]
    count = 0
    for row in range(8):
        common, low, high = terms(row,shared)
        count += len(common)+len(low)+len(high)
        start = "0"
        if common:
            start = f"common{row}"
            code.append(f"    const I {start} = {evaluate(common,explicit)};")
        for offset, dot in ((row,low), (row+8,high)):
            value = evaluate(dot,explicit,start)
            code.append(f"    x[{offset}] = {finish}({value},q);")
    assert count == (108 if shared else 136)
    return "\n".join(code)+CORRECT


def variant(data, shared=True, explicit=False, deferred=False):
    original = data[rounded.LAYOUT]
    header = _replace(original, "    bank->first[unit_slot] = wrapping_root(oriented::encode(1,q),q);", "")
    prepare = PREPARE
    if deferred:
        prepare = "\n    const W s = 1;\n"+PREPARE[PREPARE.index("    const W normal"):]
        header = _replace(header,"const W undo = power(U(wings_base*wings_weight%q),q-2,q);",
                          "const W undo = 2ull*power(U(wings_base*wings_weight%q),q-2,q)%q;")
    start = header.index("    W product = 1;", header.index("    U octet_weight = 1;"))
    end = header.index("        auto& correction = bank->correction[i];",start)
    header = header[:start]+prepare+header[end:]
    start = header.index("            const W ratio = (q-v)*reciprocal")
    end = header.index("            inv = inv*",start)
    header = header[:start]+"""            // t/(t-1) = 1 - 1/(1-t). The inverse sweep still uses 1-v^2.
            correction.plus = oriented::encode(U((q+1-reciprocal)%q),q).quotient;
            correction.minus = oriented::encode(octet_weight,q).quotient;
"""+header[end:]
    # Keep the same physical orientation and call sites. The input scaling
    # now takes place inside terminal, before any of the old words are lost.
    start = header.index("        const Root unit = table->first[unit_slot];")
    end = header.index("    } else {",start)
    assert header[start:end].count("wrapping_pair(") == 8
    header = header[:start]+header[end:]
    header = _replace(header, function(header,TERMINAL), terminal(shared,explicit,deferred))
    return {**data, rounded.LAYOUT:header}


def trace(body, ops):
    """Trace the one uniform conditional for S against the fall-through T path."""
    assert counts(body) == ops and ops["bar.sync"] == ops["bar.warp.sync"] == 2
    assert ops["bra"] == 1 and not ops["bra.uni"]
    (predicate,target), = re.findall(r"@(%p\d+)\s+bra\s+(\S+);",body)
    assert re.search(rf"setp\.gt\.s32\s+{predicate}, %r\d+, {max(VARIABLE)};",body)
    corrected_only = body.split(target+";",1)[1].split(target+":",1)[0]
    return ops, ops-counts(corrected_only)


def virtual():
    data = port_data(panels()["public"],False)
    body,ops,control = profile(data)
    baseline = middle_histograms(body,ops,True)
    assert tuple(arm.total() for arm in baseline) == (2183,1984)
    reference = 5*baseline[0].total()+6*baseline[1].total()
    report("public",baseline,reference)
    body,ops,rest = profile(forced_control(data))
    assert rest == control and ops["mad.wide.s32"]==88
    report("public_mad",trace(body,ops),reference)
    for shared,deferred in ((False,False),(True,False),(True,True)):
        for explicit in (False,True):
            label = "deferred" if deferred else ("shared" if shared else "direct")
            label += "_mad" if explicit else ""
            body,ops,rest = profile(variant(data,shared,explicit,deferred))
            assert rest == control
            arms = trace(body,ops)
            print(label,sha256(body.encode()).hexdigest())
            if explicit:
                assert all(arm["mad.wide.s32"] == (124 if shared else 152) for arm in arms)
            report(label,arms,reference)


def report(label, arms, reference):
    wide_products = ("mul.wide.s32", "mad.wide.s32", "mul.lo.s64", "mad.lo.s64")
    extra = 0
    for group, part, fields in zip("ST", arms, (5, 6), strict=True):
        extra += fields * sum(part[op] for op in wide_products)
        print(label,group,part.total(),{op:n for op,n in part.items()
              if "wide" in op or op in ("mad.lo.s64","mul.lo.s64","add.s64","sub.s64")})
    weighted = 5*arms[0].total()+6*arms[1].total()
    print("Weighted sites and change %",weighted,round(100*(weighted/reference-1),6))
    print("Weighted sites counting signed wide products twice", weighted + extra)


def replay(explicit, deferred):
    for location in ("low","high"):
        radix = panels()[location]
        data = port_data(radix,False)
        with TemporaryDirectory() as tmp:
            dense(Path(tmp),radix,variant(data,True,explicit,deferred))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Keep the arithmetic assertions enabled")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("mode",choices=("ptx","dense","dense_mad"))
    parser.add_argument("--deferred", action="store_true")
    args = parser.parse_args()
    if args.mode == "ptx":
        virtual()
    else:
        replay(args.mode=="dense_mad",args.deferred)
