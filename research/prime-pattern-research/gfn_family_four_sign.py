"""Reorder signed Shoup products and audit the eleven-plane fourth-power square."""

from argparse import ArgumentParser
from collections import Counter
from contextlib import redirect_stdout
from hashlib import sha256
from itertools import product
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
from zlib import crc32

import gfn_discovery_rotated_joint as joint
from gfn_dither_columns_ptx import RUNTIME
from gfn_discovery import MIXED, PLAIN
from gfn_discovery_direct_paths import roles, visit
from gfn_discovery_parity_work import EXIT_BLOCKS, schedule
from gfn_discovery_rotated_joint_sass import IMAGES, compare
from gfn_discovery_rotated_sass import WARPS, inspect, interval, total
from gfn_family_four_repack_price import interior
from gfn_five_sources import _replace
from gfn_skip_counts import MIDDLE, instructions, opcode
from gfn_skip_layers import rounded


ARMS = ("original","floor","dual","reverse","wide")
RADICES = {"low":min(joint.RADICES),"high":max(joint.RADICES)}

# Raw images from /var/tmp/{endpoint}/{arm}_{endpoint}/square.cu.
BUILDS = {
    "original_high": "be300fa25be2b35407fa10e234914fff5a02567a5be601aecfc5c46ed2457b8b",
    "floor_high": "f97a76bdeb423509b36b67645f0aa8a31aef0d4e849afe6e205bec1d2e479498",
    "dual_high": "c91e003a980e47d1f76b63c7e459f61821a1653dcbe6246f27ca66de729a473d",
    "reverse_high": "b7eb24d18151086744c4d32463973320cc75a8fbd2aa4841860f864dd3f76b8f",
    "wide_high": "af84363ed13f83721b9d1967e5a535207d231dc4676c58b0489b8c9aa3592a13",
    "original_low": "5d0d46f9a2189860602b1683a48f1daa0135b7274383283c0605e959c0c7dd4f",
    "floor_low": "aff99aacc2d5112e5eda78c1ef99fe3fe8415d97544080e52f5e8cfd78b5b5e0",
    "dual_low": "3135522e3d0e6c7302ffa456300d5ef9b001af511f97bd855fca9d727d846773",
    "reverse_low": "08cbe19acc269932ed3322eb8ec5e8d83ba0a398b9bac430da29c0a2dac3b2d7",
    "wide_low": "6a025bc7b8b2c1f1dc375e6d363a61d53af29d42ee587be41b73fcb7ea980866",
}


def verify_control(folder, endpoint):
    """Reproduce the previous image hash after restoring the old path tag."""
    binary = (folder/"square.cubin").read_bytes()
    source = f"/var/tmp/{endpoint}/{folder.name}/square.cu"
    tag = f"{crc32(source.encode()):08x}".encode()
    old = {"high": b"8e94c790", "low": b"a61c8751"}[endpoint]
    assert binary.count(b"_INTERNAL_"+tag+b"_9_square_cu") == 1
    assert binary.count(tag) == 1
    assert sha256(binary.replace(tag,old)).hexdigest() == IMAGES["both_"+endpoint]

FINISH = r"""
// Compute x*w independently of the signed high product h. Keep every
// low operation in Z/2^32, including the subtraction of h*q.
ORIENTED_INLINE S finish_product(S x, S w, S h, S q) {
    const U partial = U(x)*U(w);
    const U nq = 0u-U(q);
#if defined(__CUDA_ARCH__)
    U word;
    asm("mad.lo.u32 %0, %1, %2, %3;" : "=r"(word) : "r"(h), "r"(nq), "r"(partial));
    return S(word);
#else
    return S(partial+U(h)*nq);
#endif
}

"""

ROUND = r"""#if defined(__CUDA_ARCH__)
    I total;
    asm("mad.wide.s32 %0, %1, %2, %3;" : "=l"(total) : "r"(x), "r"(y), "l"(I(1)<<31));
    return S(total>>32);
#else
    return S((I(x)*y+(I(1)<<31))>>32);
#endif"""

REVERSE = """        const U y = U(floor_times(other,root,q));
        a = S(x-y);
        b = S(U(q)-x-y);"""


def sources(arm, radix):
    return signed_products(joint.sources("both",radix),arm)


def signed_products(data, arm):
    if arm == "original":
        return data
    assert arm in ARMS
    header = data[rounded.ARITHMETIC]
    layout = data[rounded.LAYOUT]
    marker = "ORIENTED_INLINE S times("
    header = _replace(header,marker,FINISH+marker)
    layout = _replace(layout,"return S(U(b)*U(root.value)-U(h)*U(q));",
                      "return oriented::finish_product(b,root.value,h,q);")
    if arm != "floor":
        header = _replace(header,"return S(U(x)*U(root.value)-U(quotient)*U(q));",
                          "return finish_product(x,root.value,quotient,q);")
    if arm in ("reverse","wide"):
        first = layout.index("        const S h = oriented::high(other,root.quotient);")
        last = layout.index("\n        return;",first)
        assert "b = S(U(q)-x+z);" in layout[first:last]
        layout = layout[:first]+REVERSE+layout[last:]
    if arm == "wide":
        header = _replace(header,"    return S((I(x)*y+(I(1)<<31))>>32);",ROUND)
    data[rounded.ARITHMETIC] = header
    data[rounded.LAYOUT] = layout
    return data


def stage(root, endpoint, arms, write):
    for arm in arms:
        folder = root/(arm+"_"+endpoint)
        if write:
            folder.mkdir(parents=True,exist_ok=True)
        data = sources(arm,RADICES[endpoint])
        for name,body in data.items():
            file = folder/name
            if write:
                file.write_text(body)
            assert file.read_bytes() == body.encode()
        print(folder.name,"header digests",*(sha256(data[key].encode()).hexdigest()[:16]
                                            for key in (rounded.ARITHMETIC,rounded.LAYOUT)))


def ptx(folder):
    (folder/"cuda_runtime.h").write_text(RUNTIME)
    print("Base 32, both directions, sites, products, wide, moves, four weighted prices")
    for arm in ARMS:
        data = sources(arm,RADICES["high"])
        total,products,wide,moves = interior(folder,data)
        assert (products,wide) == (224,32)
        if arm == "original":
            assert (total,moves) == (526,32)
        prices = []
        for high,wide_cost in product((1,2),repeat=2):
            prices.append(products+32*(high-1)+wide*(wide_cost-1)+(total-products-moves)/2)
        print(arm,total,products,wide,moves,*prices)


HOST = r"""
#include <cassert>
#include <cstdio>
#include <random>
#include <gfn_oriented.cuh>
#define PAIR_INLINE inline
using namespace oriented;

BODY

int main() {
    std::mt19937 rng(3081354812u);
    long long checks=0,ties=0,wrong=0,exact=0;
    for (S q : primes) {
        for (int j=0;j<96;++j) {
            const U w = j<2 ? (j ? U(q)-1 : 1u) : 1+rng()%(q-1);
            const Root encoded=encode(w,q);
            const S edges[] = {INT32_MIN,INT32_MIN+1,-q,-1,0,1,q,INT32_MAX,
                               -(1<<29),1<<29,-(1<<30),1<<30};
            for (int i=0;i<100;++i) {
                const S y = i<12 ? edges[i] : S(rng());
                const I raw = I(y)*encoded.quotient;
                const I low = I(y)*encoded.value;
                const I floor = low-I(q)*(raw>>32);
                const I round = low-I(q)*((raw+(I(1)<<31))>>32);
                assert(floor_times(y,encoded,q)==floor);
                assert(times(y,encoded,q)==round);
                if (U(raw)==(1u<<31)) {
                    ++ties;
                    assert(floor-round==q);
                }
                if (!U(raw)) ++exact;
                // The reversed split uses the negated *result*, including
                // at integral multiples of R where q-y would add an extra q.
                S a=y, b=S(rng());
                const I x=I(b)-I(b>>30)*q;
                split(a,b,encoded,q,-q,true,false);
                assert(a==x-floor && b==q-x-floor);
                wrong += b!=q-x+floor;
                checks+=4;
            }
        }
    }
    assert(ties && exact && wrong);
    std::printf("Host checks %lld, ties %lld, multiples %lld, wrong signs %lld\n",
                checks,ties,exact,wrong);
}
"""


def host(folder):
    data = sources("wide",RADICES["low"])
    (folder/rounded.ARITHMETIC).write_text(data[rounded.ARITHMETIC])
    layout = data[rounded.LAYOUT]
    body = layout[layout.index("PAIR_INLINE S fold("):layout.index("template<bool Last>\nPAIR_INLINE void join(")]
    binary = folder/"words"
    run(["clang++","-std=c++17","-O2","-fsanitize=undefined","-fno-sanitize-recover=all",
         "-I",folder,"-x","c++","-","-o",binary],
        input=_replace(HOST,"BODY",body),text=True,check=True,timeout=20)
    run([binary],check=True,timeout=10)


def replay(arm, endpoint, connected):
    import gfn_discovery_rotated_chain as chain
    import gfn_discovery_rotated_connected as pair

    def generate(mode, radix):
        assert mode=="wings"
        return sources(arm,radix)

    radix = RADICES[endpoint]
    if connected:
        pair.main(radix=radix,generate=generate)
    else:
        with TemporaryDirectory() as tmp:
            chain.check(Path(tmp),"wings",radix=radix,generate=generate)


def matched():
    """Check the new product order on the public composite and staged banks."""
    from gfn_family_four_connected import FACTOR, N, checkpoint, port_data, staged_columns, tables
    from gfn_family_four_repack import BALANCED

    radix = 4*BALANCED**4
    assert pow(radix,N,FACTOR) == FACTOR-1
    data = signed_products(port_data(radix,False),"reverse")
    data.update(tables(radix))
    data["replay.hpp"] = staged_columns(data[rounded.LAYOUT])
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        for name,text in data.items():
            (folder/name).write_text(text)
        checkpoint.host(folder,True)


def operations(body):
    """Find immediate arithmetic consumers, stopping at a register redefinition."""
    parsed = []
    for line in body:
        if line.startswith("@"):
            line = line.split(" ",1)[1]
        op,_,args = line.partition(" ")
        parsed.append((op,args.split(", ")))

    def consumer(index):
        reg = parsed[index][1][0]
        for pos in range(index+1,len(parsed)):
            op,args = parsed[pos]
            if any(x.lstrip("-~")==reg for x in args[1:]):
                return pos
            if args[0]==reg:
                break
        return None

    counts = Counter()
    for i,(op,args) in enumerate(parsed):
        if op != "IMAD.HI":
            continue
        kind = "floor" if args[-1]=="RZ" else "biased"
        counts[kind] += 1
        j = consumer(i)
        if j is None or parsed[j][0]!="IMAD":
            continue
        product = parsed[j][1]
        if product[-1]!="RZ":
            counts["direct"] += 1
            continue
        k = consumer(j)
        if k is not None and parsed[k][0]=="IMAD" and parsed[k][1][-1]=="-"+product[0]:
            counts["serial "+kind] += 1
    return tuple(counts[key] for key in ("floor","biased","serial floor","serial biased","direct"))


def product_counts(body, path):
    """Count native multiplies separately from IMAD move, add and shift aliases."""
    ops = Counter(opcode(body[i]) for i in path)
    low = ops["IMAD"]+ops["IMAD.U32"]
    high = ops["IMAD.HI"]+ops["IMAD.HI.U32"]
    wide = ops["IMAD.WIDE"]+ops["IMAD.WIDE.U32"]
    return len(path), low, high, wide, ops["IMAD.X"]


def pipeline_products(body, route, counts):
    # The protocol checks in inspect() fix these positions relative to
    # the first conditional branch. Include one successful poll per block.
    start = next(i for i, line in enumerate(body) if opcode(line)=="BRA")
    common = [*range(1,10), *range(13,17), 59, 60, 64]
    poll = [start+i for i in 32*common+list(range(17,53))]
    assert product_counts(body,poll) == (548,2,0,0,0)
    return total((141*40,product_counts(body,poll)),
                 *((counts[k],product_counts(body,path)) for k,path in route.items()))


def dependencies(folder):
    # The native verifier has already checked both disassemblies, branch
    # orientation, resource budgets, dispatch and the two multipliers.
    code = instructions((folder/"assembly.txt").read_text(),False,kernel_count=7)
    rows = {}
    products = {}
    counts = schedule(folder)
    counts["seed"], remainder = divmod(counts.pop("B"),16)
    assert not remainder
    counts["skip"] = 15*counts["seed"]
    for symbol,b in code.items():
        if "pipeline" in symbol:
            route = roles(b,False)
            assert route.keys()==counts.keys()
            value = pipeline_products(b,route,counts)
            assert products.setdefault("pipeline",value)==value
            for key in ("F","I"):
                row = operations([b[i] for i in route[key]])
                assert rows.setdefault(key,row)==row
        elif "middle" in symbol:
            forks = [i for i,v in enumerate(b) if v.startswith("@") and opcode(v)=="BRA"]
            branch, = forks
            ordinary_jumps = not b[branch].startswith("@!")
            arms = []
            for key in ("S","T"):
                jump = (key=="T")==ordinary_jumps
                path = visit(b,0,b.index("EXIT"),forks if jump else [])
                rows[key] = operations([b[i] for i in path])
                arms.append((WARPS[key],product_counts(b,path+[b.index("EXIT")])))
            products["middle"] = total(*arms)
        elif "direct_exit" in symbol:
            full = product_counts(b,range(b.index("EXIT")+1))
            short = product_counts(b,range(b.index("@P0 EXIT")+1))
            value = total((8*EXIT_BLOCKS-3,full),(3,short))
            assert products.setdefault("exit",value)==value
        else:
            assert "columns" in symbol
            key = "I" if "ILb1" in symbol else "F"
            products[key] = total((MIDDLE,product_counts(b,range(b.index("EXIT")+1))))
    assert set(rows)==set("FIST")
    print("Floor high, biased high, serial floor, serial biased, direct",rows)
    return products


def prices(row):
    visits, _, high, wide, _ = row
    return visits, visits+high, visits+wide, visits+high+wide


def best_components(profiles, steps):
    """Give each metric its own best kernel at each stage, with free mixing."""
    baseline = profiles["original"]
    ref = interval(baseline,steps)
    best = {}
    for key in baseline:
        variants = [table[key] for table in profiles.values()]
        best[key] = tuple(map(min,zip(*variants,strict=True)))
    print(steps,"optimistic per-metric delta %",compare(ref,interval(best,steps)))
    if "reverse" in profiles:
        mixed = dict(baseline, pipeline=profiles["reverse"]["pipeline"])
        print(steps,"pipeline only delta %",compare(ref,interval(mixed,steps)))


def audit(root,endpoint,arms):
    assert arms[0]=="original"
    stage(root,endpoint,arms,False)
    profiles = {}
    for arm in arms:
        folder = root/(arm+"_"+endpoint)
        digest = BUILDS[folder.name]
        print(folder.name,digest)
        with redirect_stdout(None):
            table = inspect(folder,"both",expected_hash=digest)
        products = dependencies(folder)
        assert {k:v[0] for k,v in products.items()} == {k:v[0] for k,v in table.items()}
        profiles[arm] = table
        if arm=="original":
            verify_control(folder,endpoint)
            baseline = table
            control = products
        for steps in (PLAIN,MIXED):
            ref = interval(baseline,steps)
            trial = interval(table,steps)
            print(steps,trial,"delta %",compare(ref,trial))
            counts = interval(products,steps)
            print("Low, high, wide, extended",counts[1:],"unit, high, wide, both double %",
                  compare(prices(interval(control,steps)),prices(counts)))
    for steps in (PLAIN,MIXED):
        best_components(profiles,steps)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic checks")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("mode",choices=("local","stage","audit","dense","connected","matched"))
    cli.add_argument("root",type=Path,nargs="?")
    cli.add_argument("--endpoint",choices=RADICES,default="high")
    cli.add_argument("--arms",nargs="+",choices=ARMS,default=ARMS)
    args = cli.parse_args()
    if args.mode=="local":
        with TemporaryDirectory() as tmp:
            host(Path(tmp))
            ptx(Path(tmp))
    elif args.mode=="matched":
        matched()
    elif args.mode=="stage":
        stage(args.root,args.endpoint,args.arms,True)
    elif args.mode=="audit":
        audit(args.root,args.endpoint,args.arms)
    else:
        for arm in args.arms:
            replay(arm,args.endpoint,args.mode=="connected")
