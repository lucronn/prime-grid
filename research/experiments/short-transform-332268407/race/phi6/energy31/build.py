"""Specialize the verified Φ6 transform with the canonical 31-bit butterfly."""
from pathlib import Path
import re
import sys

here = Path(__file__).resolve().parent
base = here.parent
narrow = base.parent/"parity/narrow/full/transform.metal"
sys.path.insert(0,str(base))
from criterion import require
from sieve import guarded, digest

fields = [(1953497087,813665000,573752924),
          (1840250879,409014718,1460359230),
          (1670381567,253719757,1253564874)]


def sources():
    paths = [base/file for file in ("field.metal","transform.metal","carry.metal","values.h",
                                    "measure.mm","dense.mm","chain.json","sieve.py","criterion.py")]
    paths += [here/file for file in ("build.py","charge.metal","carry.metal","compare.mm","test.py")]
    paths.append(narrow)
    return {str(p.relative_to(base.parent)):digest(p) for p in paths}


def once(src,old,new):
    require(src.count(old)==1,"upstream interface changed: "+old)
    return src.replace(old,new)


def transform(out):
    # Keep the identical tiling, twiddles, 72-point square and wrap.
    field = narrow.read_text()
    ops = field[field.index("inline uint2 plusQ"):field.index("inline uint2 root(")]
    scale = field[field.index("inline uint2 scaleQ"):field.index("inline uint2 weights")]
    prefix = field[:field.index("constant uint pass")]
    (out/"field.metal").write_text(prefix+ops+scale+(here/"charge.metal").read_text())
    src = (base/"transform.metal").read_text()
    src = re.sub(r"\bint2\b","uint2",src)
    src = once(src,"canonicalQ(pair)","pair")
    src = once(src,"uint group [[threadgroup_position_in_grid]],\n                    uint tid",
               """device atomic_uint* totals [[buffer(4)]],
                    uint lane [[thread_index_in_simdgroup]],
                    uint group [[threadgroup_position_in_grid]],
                    uint tid""")
    src = once(src,"bool middle =", """uint localCharge = 0;
    bool measure = pass==0 && Q==1953497087u;
    bool middle =""")
    src = once(src,"uint2 raw = reduceQ(pair.x,pair.y);",
               """if (measure) localCharge += charge(pair);
            uint2 raw = loadPair(pair);""")
    src = once(src,"    fft256(x,table,tile,row,col);","""    if (measure) {
        uint total = simd_sum(localCharge);
        if (lane==0) atomic_fetch_add_explicit(totals,total,memory_order_relaxed);
    }
    fft256(x,table,tile,row,col);""")
    (out/"transform.metal").write_text(src)
    (out/"carry.metal").write_bytes((here/"carry.metal").read_bytes())


def driver():
    src = (base/"measure.mm").read_text()
    start,end = src.index("constexpr Field fields[]"),src.index("struct Tables")
    params = ",\n".join("    {%du,%du,%du}"%t for t in fields)
    src = src[:start]+"constexpr Field fields[] = {\n"+params+"\n};\n\n"+src[end:]
    src = once(src,"""        if (x > q/2) x -= q;
        if (x < -Wide(q/2)) x += q;""","        if (x < 0) x += q;")
    src = once(src,"{-v,1-v,-1,0,1,v-1,v}","{0,1,v-1,v,v+1,int32_t(f.q-2),int32_t(f.q-1)}")
    src = once(src,"extra,flags;","flags,totals;")
    src = once(src,"split,normalize,finish;","split,finish;")
    src = once(src,'        normalize=h.compile(@"carrySplit");\n',"")
    src = once(src,"""        carry=h.allocate(2*L*sizeof(int64_t));
        extra=h.allocate(L*sizeof(Pair));""","        carry=h.allocate(2*(L/32)*2*sizeof(int64_t));")
    start = src.index("        [enc setBuffer:extra offset:0 atIndex:2];")
    end = src.index("        [enc setBuffer:flags offset:0 atIndex:2];",start)
    src = src[:start]+src[end:]
    src = once(src,"dispatch(enc,finish,L,256);","dispatch(enc,finish,L/32,256);")
    src = once(src,"first=h.allocate(L*sizeof(Pair));","""first=h.allocate(digits.length);
        totals=h.allocate(8*sizeof(u32));""")
    src = once(src,"void encode(Encoder enc)","void encode(Encoder enc,u32 slot)")
    src = once(src,"dispatch(enc,passes[j][i],L/8,256);","""[enc setBuffer:totals offset:slot*sizeof(u32) atIndex:4];
                dispatch(enc,passes[j][i],L/8,256);""")
    # Ping-pong with the idle transform workspace, preserving every
    # input pair until the CRT pass has read both diagonal terms.
    src = once(src,"[enc setBuffer:digits offset:0 atIndex:1];","""[enc setBuffer:digits offset:0 atIndex:4];
        Buffer prior=digits;
        digits=first;
        first=prior;
        [enc setBuffer:digits offset:0 atIndex:1];""")
    src = once(src,"auto start=Clock::now();","""check(count<=8,"energy slots exceeded");
        auto start=Clock::now();
        std::memset(totals.contents,0,totals.length);""")
    src = once(src,"i<count;++i) encode(enc);","i<count;++i) encode(enc,i);")
    src = once(src,"u32 bits=*static_cast<u32*>(flags.contents);","""u32 bits=*static_cast<u32*>(flags.contents);
        auto charges=static_cast<const u32*>(totals.contents);
        for (u32 i=0;i<count;++i) {
            if (charges[i]>560000000u) bits |= 4;
            std::printf("ENERGY %u %u\\n",firstStep+i,charges[i]);
        }""")
    return src


def build(mode,out,lock):
    folder = out/mode
    folder.mkdir()
    if mode=="energy":
        transform(folder)
        (folder/"measure.mm").write_text(driver())
    else:
        for file in ("measure.mm","field.metal","carry.metal","transform.metal"):
            (folder/file).write_bytes((base/file).read_bytes())
    (folder/"values.h").write_bytes((base/"values.h").read_bytes())
    dense = (base/"dense.mm").read_text()
    ref = dense[dense.index("mpz_class exact("):dense.index("void putLimit")]
    (folder/"exact.h").write_text("constexpr u32 exponent=36*L;\n"+ref)
    guarded(["clang++","-O3","-std=c++20","-fobjc-arc","-I.","-isystem","/opt/homebrew/include",
             "-DENERGY="+str(int(mode=="energy")),here/"compare.mm","-L/opt/homebrew/lib",
             "-lgmpxx","-lgmp","-framework","Metal","-framework","Foundation","-o","check"],folder,lock)
    return digest(folder/"check")
