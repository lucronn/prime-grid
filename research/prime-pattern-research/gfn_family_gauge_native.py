"""Generate the one-root transform and compare both native parity programs."""

from argparse import ArgumentParser
from pathlib import Path

from gfn_five_sources import _replace
from gfn_family_gauge_bank import layout

ARMS = ("shared_both", "gauge")

FORWARD = """    } else if constexpr (Base==8192) {
        static_assert(!Inverse);  // gauge_inverse reads the inverse planes directly.
        const int i = start-8192;
        const int j = 8191-i;
        if constexpr (Depth==0) {
            return {{gauge_pair(table,0,i).a}};
        } else if constexpr (Depth==1) {
            const auto t = gauge_pair(table,2,i);
            return {{t.a,t.b}};
        } else if constexpr (Depth==2) {
            const auto a = gauge_pair(table,4,i);
            const auto b = gauge_pair(table,4,j);
            return {{a.a,a.b,b.b,b.a}};
        } else {
            static_assert(Depth==3);
            const auto a = gauge_pair(table,6,i);
            const auto b = gauge_pair(table,7,i);
            const auto c = gauge_pair(table,6,j);
            const auto d = gauge_pair(table,7,j);
            return {{a.a,b.a,d.b,c.b,a.b,b.b,d.a,c.a}};
        }
"""

INVERSE = """// Both d16 children now use ordinary sums and t^-5 differences.
// Absorb the reflected d15 signs into the first and fourth pairs.
template<bool Reverse>
PAIR_INLINE Children gauge_joins(S a, S b, S c, S d, S q, RootTwin weights) {
    const S p0 = fold(S(U(a)+U(b)-U(q)),-q);
    const S p1 = fold(S(U(c)+U(d)-U(q)),-q);
    const S v0 = floor_times(S(U(a)-U(b)),weights.a,q);
    const S v1 = floor_times(S(U(c)-U(d)),weights.b,q);
    return {{U(p0)+U(p1)-U(q), Reverse ? p0-p1 : p1-p0},
            {U(v0)+U(v1)-U(q), Reverse ? v1-v0 : v0-v1}};
}

PAIR_INLINE ColumnWords gauge_inverse(ColumnWords x, S q, const Bank* table, int start, int lane) {
    const int i = start-8192;
    const auto p0 = gauge_joins<true>(x.r0,x.r1,x.r2,x.r3,q,gauge_pair(table,8,i));
    const auto p1 = gauge_joins<false>(x.r4,x.r5,x.r6,x.r7,q,gauge_pair(table,9,i));
    const auto p2 = gauge_joins<false>(x.r8,x.r9,x.r10,x.r11,q,gauge_pair(table,10,i));
    const auto p3 = gauge_joins<true>(x.r12,x.r13,x.r14,x.r15,q,gauge_pair(table,11,i));
    const auto left = gauge_pair(table,5,i);
    const auto right = gauge_pair(table,5,8191-i);
    next_joins<true>(p0.left,p1.left,x.r0,x.r2,x.r4,x.r6,q,-q,left.a,left.b);
    next_joins<false>(p0.right,p1.right,x.r1,x.r3,x.r5,x.r7,q,-q,left.a,left.b);
    next_joins<true>(p2.left,p3.left,x.r12,x.r14,x.r8,x.r10,q,-q,right.b,right.a);
    next_joins<false>(p2.right,p3.right,x.r13,x.r15,x.r9,x.r11,q,-q,right.b,right.a);

    // Correct the crossings of X^256 = t^2 before the final transpose.
    const auto parent = gauge_pair(table,3,i);
    const auto pair = gauge_pair(table,1,i);
    const Root extra = gauge_pair(table,0,i).b;
    const bool swapped = i&1;
    const bool upper = lane&8;
    const Root g = swapped ? pair.a : pair.b;
    last_join<true>(x.r0,x.r8,q,-q,parent.b,upper ? pair.b : g);
    last_join<true>(x.r1,x.r9,q,-q,parent.b,g);
    last_join<true>(x.r2,x.r10,q,-q,parent.b,g);
    last_join<true>(x.r3,x.r11,q,-q,parent.b,g);
    last_join<false>(x.r4,x.r12,q,-q,parent.a,g);
    last_join<false>(x.r5,x.r13,q,-q,parent.a,pair.a);
    last_join<false>(x.r6,x.r14,q,-q,parent.a,g);
    last_join<false>(x.r7,x.r15,q,-q,parent.a,pair.a);
    if (swapped) {
        x.r5 = oriented::times(x.r5,extra,q);
        x.r7 = oriented::times(x.r7,extra,q);
    }
    if (!swapped && upper) x.r0 = oriented::times(x.r0,extra,q);
    return x;
}

"""

ROTATE = """PAIR_INLINE void load_middle(S* x, const TileWord* scratch, int lane, int mask,
                             bool rotated=false) {
    if constexpr (Stride==256) {
        if (rotated) {
            const int logical = outer_lane(lane);
            const int moved = (logical>>4)+((logical>>3)&1);
            const int row = (moved-4*(moved&1))&15;
            lane = outer_lane((row<<4)|(logical&15));
        }
    }"""


def transform(source):
    source = layout(source)
    anchor = "    } else {\n        constexpr int prior = (Base-2)/15;"
    source = _replace(source, anchor, FORWARD + anchor)
    source = _replace(source, "    const Root inverse = load<deep,true>(table,start,q);\n", "")
    source = _replace(source, "floor_times(oriented::finish(difference,q),inverse,q)",
                      "floor_times(oriented::finish(difference,q),w,q)")
    old = """template<bool Inverse, int Levels, int Base>
PAIR_INLINE void run(S* x, S q, const Bank* table, int start) {"""
    source = _replace(source, old, INVERSE + old.replace("int start)", "int start, int lane=0)"))
    begin = source.index("        S natural = table->tail[start];")
    end = source.index("        wrapping_pair(x[0]", begin)
    source = _replace(source, source[begin:end],
                      "        const Root w{table->tail[start],table->tail[start-deep]};\n")
    source = _replace(source, "        const auto result = column_run<Inverse,4,Base>(words,q,table,start);",
                      """        ColumnWords result;
        if constexpr (Inverse && Base==8192) result = gauge_inverse(words,q,table,start,lane);
        else result = column_run<Inverse,4,Base>(words,q,table,start);""")
    source = _replace(source, "PAIR_INLINE void load_middle(S* x, const TileWord* scratch, int lane, int mask) {",
                      ROTATE)
    source = _replace(source, "load_middle<To>(x,scratch,lane,to_mask);",
                      "load_middle<To>(x,scratch,lane,to_mask,From==16 && To==256);")
    source = _replace(source, "reorder<16,1>(x,scratch,lane,0,(start&2)*4);",
                      "reorder<16,1>(x,scratch,lane,0,0);")
    return _replace(source, "run<true,4,8192>(x,q,table,sub);",
                    "run<true,4,8192>(x,q,table,sub,lane);")


def variant(data, arm):
    from gfn_discovery_middle_reuse import variant as reuse
    from gfn_discovery_parity_kernel import rounded

    assert arm in ARMS
    output = reuse(data, "shared_both")
    if arm == "gauge":
        output[rounded.LAYOUT] = transform(output[rounded.LAYOUT])
    return output


def host(folder):
    from gfn_discovery_parity_kernel import rounded, sources

    folder.mkdir(parents=True, exist_ok=True)
    data = variant(sources(), "shared_both")
    original = data.pop(rounded.LAYOUT)
    for name, source in data.items():
        (folder/name).write_text(source)
    for name, header in (("b", original), ("new", transform(original))):
        body = header.replace("namespace pair_transform", "namespace gauge_" + name)
        (folder/f"gfn_gauge_{name}.cuh").write_text(body)


def stage(root, write):
    from gfn_discovery_terminal_native import stage_cases

    stage_cases(root, write, ARMS, variant)


GAUGE_IMAGES = {
    "484": "87d16b9a779f68c1975c40773ed7b8a2fd608a97f71045f32e36125d519396fd",
    "538": "03db9e7108eb98cadd6f403d67c46120a49eb9a9c7444640c842162cd0c5f88b",
}


def audit(root):
    from contextlib import redirect_stdout
    from gfn_discovery_middle_reuse import CASES, IMAGES
    from gfn_discovery_parity_native import inspect
    from gfn_discovery_parity_work import percent, slice_work, trial_costs
    from gfn_discovery_torus_native import verify_digest
    from gfn_family_gauge_sass import compare

    stage(root, False)
    profiles = compare(root)
    for case in CASES:
        costs = {}
        for arm in ARMS:
            folder = root/f"{case}_{arm}"/"parity"
            expected = IMAGES[case, arm] if arm == "shared_both" else GAUGE_IMAGES[case]
            digest = verify_digest(folder, expected)
            with redirect_stdout(None):
                code, times = inspect(folder, expected_digest=digest)
                table, _ = trial_costs(folder, code, times)
            record = profiles[case, arm]
            assert table["middle"] == tuple(record[key] for key in ("visits", "spacing", "waits"))
            costs[arm] = table
            print(case, arm, "canonical cubin", expected)
        for length in (1537, 1584):
            for mode in ("sum", "peak"):
                old, new = (slice_work(costs[arm], length, mode) for arm in ARMS)
                print(case, length, mode, "static reductions (%)", percent(old, new))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable source and native checks")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("action", choices=("host", "stage", "audit"))
    cli.add_argument("root", type=Path)
    args = cli.parse_args()
    if args.action == "host":
        host(args.root)
    elif args.action == "stage":
        stage(args.root, True)
    else:
        audit(args.root)
