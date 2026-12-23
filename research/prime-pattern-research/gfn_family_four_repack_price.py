"""Equal-target operation counts for the three fourth-power layouts."""

from fractions import Fraction as F
from pathlib import Path
from tempfile import TemporaryDirectory

import gfn_discovery_rotated_joint as joint
import gfn_family_four_repack_tiles as tiles
from gfn_dither_columns_ptx import kernel_bodies
from gfn_discovery_rotated_carry import FIXED, VARIABLE
from gfn_family_four_repack import fields
from gfn_warp_floor import rounded


HALF = F(1, 2)
STEP_CUT = F("0.04203633409191")  # Fixed order, rounded at 14 decimal places.


def field_price(s, q, w, f):
    options = []
    for depth in (1, 2, 3):
        d = 1 << depth
        if (q-1) % (1 << (s+1-depth)):
            continue
        rounds = (s-depth)*(F(7,2)+2*f)
        terminal = HALF+5+F(3,2*d)+F(d+1,2)*w
        options.append((rounds+terminal, d))
    return min(options)


def carries(w, f, mode):
    def group(r, length):
        dense = 2*r*w
        paired = (r+1)*w+2*r*f
        unit = {"dense": dense, "paired": paired, "best": min(dense,paired)}[mode]
        return (length//2)*unit+(length%2)*r*w

    def balanced(m):
        # Waive the separate input scaling in the deterministic host oracle.
        return (8*m+group(m,m)+group(m+1,m-1)+w+group(m,2)
                +group(2*m,2)+(2*m+1)*w)

    legacy = 47+group(6,5)+group(7,6)+group(5,2)+group(6,3)+8*w
    rotated = 53+group(6,5)+group(6,6)+group(11,2)+18*w
    mixed = 98+2*group(11,10)+group(10,2)+group(21,2)+24*w
    result = (legacy, rotated, balanced(11), balanced(3), mixed)
    if mode == "dense":
        assert result == (47+108*w,53+106*w,88+331*w,24+43*w,98+306*w)
    if mode == "paired":
        assert result == (47+71*w+88*f,53+71*w+82*f,88+195*w+296*f,
                          24+31*w+32*f,98+177*w+282*f)
    return result


def banks():
    narrow, wide = fields(20)
    longer, _ = fields(22)
    return [(21, list(VARIABLE+FIXED)), (20, narrow[:22]), (22, longer[:6]),
            (20, wide[:19]+narrow[:2]), (20, wide[:18]+narrow[:3])]


def quote(inventory, w, f, mode):
    prices = []
    for s, primes in inventory:
        choices = [field_price(s,q,w,f) for q in primes]
        if f == HALF or w == 1:
            assert all(d == 8 for _,d in choices)
        prices.append(sum(p for p,_ in choices))
    ref, short, long, plain, parity = prices
    assert plain == parity
    old, rotated, small, large, mixed = carries(w,f,mode)
    # Report each margin per digit of the challenger, including the carry.
    control = ref+rotated
    return (ref+old, control, 2*control-short-small, control/2-long-large,
            2*control-plain-mixed)


def switches(f):
    # All pair crossings are 2fr/(r-1). At f=0 only the D=4 vs D=8
    # switch lies in the price interval. D=2 is dominated throughout.
    knots = {F(1),F(2)}
    if f == HALF:
        knots.update(F(r,r-1) for r in (3,4,5,6,7,10,11,12,21,22))
    else:
        assert f == 0
        knots.add(F(59,32))
    return sorted(knots)


def tariff(inventory):
    print("w f mode | old, rotated, room for 22 / 6 / 21, 21 at the 5% target")
    for f in (HALF,F(0)):
        for w in (F(1),F(2)):
            for mode in ("dense","paired","best"):
                row = quote(inventory,w,f,mode)
                extra = row[-1]-2*row[1]*STEP_CUT
                print(w,f,mode,*map(float,row),round(float(extra),6))
    for f in (HALF,F(0)):
        results = [quote(inventory,w,f,"best") for w in switches(f)]
        print("Best rows, add cost", f, "room extrema for 22, 6, 21",
              [(float(min(col)),float(max(col))) for col in list(zip(*results))[2:]])


ROOTS = """
using Bank = uint2;
template<bool Inverse, int Base, int Depth>
PAIR_INLINE auto layer_roots(const Bank* table, int) {
    constexpr int first = 1 << Depth;
    struct Roots { Root group[first]; } roots;
    #pragma unroll
    for (int i=0; i<first; ++i) {
        roots.group[i] = {S(table[first+i].x),S(table[first+i].y)};
    }
    return roots;
}
"""


def signed_tile(inverse):
    """Four interior levels at Base=32, with the current swap and skip schedule."""
    mode = "true" if inverse else "false"
    inputs = ",".join(f"src[{i}]" for i in range(16))
    outputs = "\n".join(f"    dst[{i}] = y.r{i};" for i in range(16))
    return f"""
extern "C" __global__ void interior_{int(inverse)}_4(
        S* dst, const S* src, const uint2* table, S q) {{
    ColumnWords x = {{{inputs}}};
    const auto y = column_run<{mode},4,32>(x,q,table,32);
{outputs}
}}
"""


def interior(folder, data=None):
    """Keep the generated layer21 fusion. Supply unpacked roots on both arms."""
    if data is None:
        data = joint.sources("both",joint.RADICES[0])
    header = data[rounded.LAYOUT]
    start = header.index("PAIR_INLINE S fold(")
    end = header.index("\n}", header.index("PAIR_INLINE void join(",start))+2
    columns = header.index("struct ColumnWords {")
    wings = header.index("PAIR_INLINE void wings_split(", columns)
    layer = header.index("template<bool Inverse, int Base>\nPAIR_INLINE ColumnWords layer0", wings)
    # The wings only execute at Base 1 and 2. Omit those dead cases and
    # their corresponding extra root bank to isolate the interior arithmetic.
    branch = header.index("    if constexpr (!Inverse && Base==2)",layer)
    plain = header.index("    const auto roots = layer_roots<Inverse,Base,0>",branch)
    finish = header.index("\n}",header.index("PAIR_INLINE ColumnWords column_run",plain))+2
    body = header[columns:wings]+header[layer:branch]+header[plain:finish]
    assert "layer21<Base>" in body and body.count("cross_inverse<") == 4
    (folder/rounded.ARITHMETIC).write_text(data[rounded.ARITHMETIC])
    source = """#include <cuda_runtime.h>
#include <gfn_oriented.cuh>
using namespace oriented;
#define PAIR_INLINE __device__ __forceinline__
""" + ROOTS+header[start:end]+"\n"+body+"\n"
    source += "\n".join(signed_tile(inv) for inv in (False,True))
    result = []
    for name, _, counts in kernel_bodies(folder,source):
        assert name.startswith("interior_")
        assert counts["ld.global.b32"] == 46 and counts["st.global.b32"] == 16
        total = sum(n for op,n in counts.items()
                    if not op.startswith(("ld.","st.","cvta.","ret")))
        products = sum(n for op,n in counts.items() if op.startswith(("mad.","mul.")))
        wide = counts["mul.wide.s32"]+counts["mad.wide.s32"]
        assert products == 112 and wide == counts["mul.hi.s32"] == 16
        result.append((total,products,wide,counts["mov.b64"]))
    assert len(result) == 2
    return tuple(sum(column) for column in zip(*result,strict=True))


def blocks(folder):
    from gfn_family_four_repack_signs import counts

    original = tiles.compile_tiles(folder, "\n".join(tiles.wide_tiles()))
    reference = interior(folder)
    optimized = counts(folder)
    ordinary = {(inv,k): original["fused",inv,k][:3] for inv,k in optimized}
    print("Interior, sites, products, wide, moves", reference)
    for name, rows in (("ordinary",ordinary),("signs",optimized)):
        total, low, high = (sum(col) for col in zip(rows[0,4],rows[1,4],strict=True))
        assert (low,high) == (128,64)
        print(name, "sites, products", total, low+high)
        yield name, reference, (total,low+high)


def sensitivity(inventory):
    with TemporaryDirectory() as tmp:
        comparisons = list(blocks(Path(tmp)))
    print("w mode move | cost per wide field, differential room 18/19, "
          "substituted room 18/19, 5% room 18/19")
    best = {}
    previous = {}
    for w in switches(HALF):
        _, control, _, _, room = quote(inventory,w,HALF,"best")
        for name, (sites,products,wide,moves), (newsites,newproducts) in comparisons:
            for move in (0,1):
                # Keep four replicated interior blocks of 16 words, leave
                # every edge and terminal at its original tariff on both sides.
                signed = (products+wide*(w-1)+HALF*(sites-products-(1-move)*moves))/4
                unsigned = (newproducts+HALF*(newsites-newproducts))/4
                premium = unsigned-signed
                extra = signed-16*(F(7,2)+2*HALF)
                differential = [room-k*premium for k in (18,19)]
                substituted = [gap+extra for gap in differential]
                basis = 2*control+22*extra
                target = [gap-STEP_CUT*basis for gap in substituted]
                for k, gap, goal in zip((18,19),substituted,target,strict=True):
                    # The signed block has 32 high products, the unsigned
                    # block has 64. A surcharge h-1 applies to either.
                    high = gap-8*(k-1)*(w-1)
                    if name == "signs":
                        if (k,move) in previous:
                            prior, prior_gap = previous[k,move]
                            assert prior_gap < gap
                            if prior_gap < 0 <= gap:
                                cross = prior-prior_gap*(w-prior)/(gap-prior_gap)
                                print("Crossover, fields, moves, w", k,move,cross,float(cross))
                        previous[k,move] = (w,gap)
                    for case,amount in (("gap",gap),("target",goal),("high=w",high),
                                        ("step %",100*gap/basis)):
                        key = (k,case)
                        if key not in best or amount > best[key][0]:
                            best[key] = (amount,w,name,move)
                if w in (1,2):
                    print(w,name,move,float(premium),
                          *(round(float(x),5) for x in differential+substituted+target))
    for key,(amount,w,name,move) in sorted(best.items()):
        print("Maximum substituted", *key, round(float(amount),6),w,name,move)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable price checks")
    inventory = banks()
    tariff(inventory)
    sensitivity(inventory)
