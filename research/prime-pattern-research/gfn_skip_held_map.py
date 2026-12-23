"""Check the held-slot source, signed predecessor roots and grid lifetimes."""

from collections import Counter, defaultdict
from math import prod
from pathlib import Path
from re import findall
from subprocess import PIPE, run
from tempfile import TemporaryDirectory

from gfn_skip_held import front, moved, sources
from gfn_skip_middle_cut import root
from gfn_skip_scale_split import FIELDS, N, R, RADICES

# Bind the independent schedule to the exact seven-file generator outputs.
MANIFEST = {
    "one": "51252b9ab70f4fa56337fb43993f0ad6ba2e91d30385369effd41d0cb5a2e80c",
    "four": "c7a3735436a3bc61eeae26091b84a333b4df8ee7e7f1a3d3418c714448f3ed6a",
}
ROWS, PITCH, WIDTH = 512, 4096, 32
PLANE = ROWS*WIDTH


def encode(w, q):
    w %= q
    if w > q//2:
        w -= q
    return w, (R*w+q//2)//q


def times(x, pair, q):
    w, t = pair
    return x*w-q*((x*t+R//2)//R)


def roots(layout, point):
    rows = findall(r"case (\d+)u: a = (\d+)u; c = (\d+)u;", layout)
    assert tuple(int(q) for q, _, _ in rows) == FIELDS
    for j, values in enumerate(rows):
        q, a, c = map(int, values)
        factor = prod(FIELDS[:6] if j<6 else FIELDS)//q
        assert c == RADICES[point]%q
        assert a == R**(5 if j<6 else 6)*pow((N//8)*factor, -1, q)%q
        for i in ((6, 7) if j<6 else (0,)):
            lower = a*pow(c, -i-1, q)%q if j<6 else a
            upper = lower*root(q, 4)
            yield (j,i), (encode(lower,q),encode(upper,q),encode(-upper,q))


def bootstrap(layout, point):
    table = dict(roots(layout, point))
    assert len(table) == 17
    counts, seen, wrong = Counter(), set(), 0
    for block in range(32):
        for lane in range(32):
            index = ((16*block+lane//2)*PITCH-2+lane%2)%N
            row, col = divmod(index, PITCH)
            assert row == (16*block+lane//2-1)%ROWS and col == PITCH-2+lane%2
            source = (1+row//16%2) if row>=256 else 0
            local = (1+block%2) if block>=16 else 0
            counts["same" if source==local else "opposite" if source and local else "cross"] += 1
            for j in range(11):
                pos = j*PLANE+row*WIDTH+index%WIDTH
                assert pos == (j*ROWS+row)*WIDTH+30+lane%2
                seen.add(pos)
                key = j, index%8 if j<6 else 0
                desired = table[key][source]
                wrong += table[key][local] != desired
                # Recover the old inverse lane's h from bit 4 of the physical row.
                h = (index>>16)&1
                assert desired == table[key][(1+h)*int(index>=N//2)]
    assert len(seen)==11264 and counts=={"same":990,"opposite":30,"cross":4}
    assert wrong==34*11

    ties = []
    for (j, i), (_, positive, negative) in table.items():
        assert negative == tuple(-part for part in positive)
        t = positive[1]
        x = (R//2)//(t & -t)
        if x < R//2:
            q = FIELDS[j]
            y, z = times(x,positive,q), times(x,negative,q)
            assert x*t%R==R//2 and y+z==-q and 4*max(abs(y),abs(z))<=3*q
            ties.append((q,i,x,y,z))
    assert ties
    print(point, counts, "wrong local roots", wrong, "ties", len(ties), ties[0])


def generated_trace(ring):
    """Compile the real dispatch, replacing arithmetic calls by port recorders."""
    constants = ring[ring.index("constexpr int threads"):ring.index("static_assert(blocks")]
    constants = constants.replace("__device__ __forceinline__ ", "")
    loop = ring[ring.index("    for (int epoch="):ring.rindex("\n}\n} // namespace ring")]
    loop = loop.replace("grid.sync();", "++syncs;")
    loop = loop.replace("edge_correction = a.carry.edge[threadIdx.x/width];", "")
    loop = loop.replace("pair_transform::detail::ring_columns<true,false>", "INVERSE")
    loop = loop.replace("pair_transform::detail::ring_columns<false,false>", "FORWARD")
    loop = loop.replace("initialize<A>", "BOOT").replace("advance<A>", "CARRY")
    unit = r"""
#include <cstdio>
namespace pair_transform { constexpr int fields = 11; }
using U = unsigned char;
using Bank = unsigned char;
""" + constants + r"""
static_assert(blocks==76 && scratch_words==720896 && length==2097152);
static U work[fields*length], scratch[scratch_words], roots[fields];
#define RECORD(k,p,s) std::printf("%d %d %d %ld %ld\n",epoch,id,k,long(p),long((s)-scratch))
#define INVERSE(dst,src,...) RECORD(0,(src)-work,dst)
#define FORWARD(dst,src,...) RECORD(1,(dst)-work,src)
#define BOOT(src,draws,state,row,...) RECORD(2,row,src)
#define CARRY(work,src,draws,state,row,t,...) RECORD(3,(row)*tiles+t,src)
int main() {
    for (int id=0; id<blocks; ++id) {
        int syncs = 0;
""" + loop + """
        if (syncs!=129) return 1;
    }
}
"""
    with TemporaryDirectory() as tmp:
        binary = Path(tmp)/"ports"
        run(["clang++", "-std=c++17", "-x", "c++", "-", "-o", binary],
            input=unit, text=True, check=True, timeout=15)
        output = run([binary], stdout=PIPE, check=True, timeout=10).stdout
    return Counter(tuple(map(int, row.split())) for row in output.splitlines())


def schedule(fault="", trace=None):
    # A column group covers 16 columns in one field. A carry group owns
    # 16 full rows in every field. Check each complete partition before
    # advancing its tile as a unit. No two roles may touch a slot together.
    wide = ["input"]*128
    scratch = [None]*4
    counts = Counter()
    for e in range(130):
        jobs = defaultdict(set)
        for block in range(76):
            if block<22 and e<127:
                jobs["inverse",e,e%3].add(block)
            elif 22<=block<44:
                t = e-2
                if e==0:
                    jobs["inverse",127,1 if fault=="overwrite" else 3].add(block-22)
                elif e>=2:
                    jobs["forward",t,t%3 if t<127 or fault=="late read" else 3].add(block-22)
            elif block>=44 and 1<=e<=128:
                t = e-1
                if e==1:
                    jobs["bootstrap",127,0 if fault=="bootstrap" else 3].add(block-44)
                jobs["carry",t,t%3 if t<127 or fault=="late carry" else 3].add(block-44)
        used, touched = set(), set()
        for (op,t,s), groups in jobs.items():
            column = op in ("inverse", "forward")
            assert groups == set(range(22 if column else 32))
            assert s not in used and 0<=s<(3 if fault=="capacity" else 4)
            used.add(s)
            counts[op] += len(groups)
            if trace is not None:
                for g in groups:
                    if column:
                        field, half = divmod(g,2)
                        wide_pos = field*N+t*WIDTH+16*half
                        slot_pos = (s*11+field)*PLANE+16*half
                        block = g+22 if op=="forward" or t==127 else g
                        trace[e,block,int(op=="forward"),wide_pos,slot_pos] += 1
                    else:
                        kind, pos = (2,16*g) if op=="bootstrap" else (3,16*g*128+t)
                        trace[e,g+44,kind,pos,s*11*PLANE] += 1
            if column:
                assert t not in touched
                touched.add(t)
            if op=="inverse":
                assert scratch[s] is None and wide[t]=="input"
                scratch[s], wide[t] = ("raw",t), "consumed"
            elif op=="forward":
                assert scratch[s]==("ready",t) and wide[t]=="consumed"
                scratch[s], wide[t] = None, "output"
            else:
                assert scratch[s]==("raw",t)
                if op=="carry":
                    scratch[s] = ("ready",t)
    assert wide==["output"]*128 and scratch==[None]*4
    assert counts=={"inverse":2816,"forward":2816,"carry":4096,"bootstrap":32}
    return counts


def main():
    assert N == ROWS*PITCH
    trace = Counter()
    print("block visits", schedule(trace=trace))
    for point, expected in MANIFEST.items():
        data = sources("slot",point)
        assert moved.fingerprint(data) == expected
        assert generated_trace(data[front.RING]) == trace
        bootstrap(data[front.LAYOUT],point)
    faults = ("bootstrap","overwrite","late carry","late read","capacity")
    for fault in faults:
        try:
            schedule(fault)
        except AssertionError:
            continue
        raise AssertionError(f"undetected slot fault {fault}")
    image, tile, halo = 4*11*N, 4*11*PLANE, 4*11*2*ROWS
    print(len(faults), "rejected. Tile, moved bytes, total data bytes",
          tile, 2*tile+halo, 6*image+halo)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable checks")
    main()
