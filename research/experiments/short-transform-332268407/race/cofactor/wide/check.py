"""Execute both OpenCL modular-power functions on the CPU and compare to exact inverses."""
import ctypes
import json
from pathlib import Path
from random import Random
import subprocess
from tempfile import TemporaryDirectory

import measure
from measure import p, here, cases, require, digest

prefix="""
#include <cstdint>
using uint=uint32_t;
using ulong=uint64_t;
using ulong2=ulong __attribute__((ext_vector_type(2)));
constexpr uint MASK=16383;
uint mul_hi(uint a,uint b) { return (ulong(a)*b)>>32; }
int clz(uint x) { return __builtin_clz(x); }
"""
suffix="""
extern "C" void compute(uint p,ulong k,int bits,ulong* result) {
    auto v=residue(p,k,0,bits);
    result[0]=v.x;
    result[1]=v.y;
}
"""


def questions():
    rng=Random(1000000007)
    # Include both sides of bit boundaries, low words near a carry
    # transition and random inputs. Composites are valid trial moduli.
    inputs=set()
    for exponent in {p,*(q for q,m,r in cases)}:
        stride=2*exponent
        for bits in range(68,79):
            first,last=measure.controls.interval(1<<(bits-1),1<<bits) if exponent==p else (
                ((1<<(bits-1))-2)//stride+1, ((1<<bits)-2)//stride)
            for delta in (0,1,2,3,7,63,255):
                inputs.update([(exponent,first+delta),(exponent,last-delta)])
            for n in (14,28,32,38):
                # q close to a radix boundary, using 2p*k = q-1.
                for target in (1,3,-1,-3):
                    modulus=1<<(n-1)
                    k=((target-1)//2*pow(exponent,-1,modulus))%modulus
                    k+=((last-k)//modulus)*modulus
                    if k>=first:
                        inputs.add((exponent,k))
            for _ in range(84):
                inputs.add((exponent,rng.randint(first,last)))
    inputs.update((exponent,m*r) for exponent,m,r in cases)
    return sorted(inputs)


def check():
    inputs=questions()
    by_bits={}
    references=[]
    for exponent,k in inputs:
        q=2*exponent*k+1
        bits=q.bit_length()
        require(68<=bits<=78,"modulus outside kernel")
        by_bits[str(bits)]=by_bits.get(str(bits),0)+1
        references.append(pow(2,-exponent,q))
    known={(exponent,m*r) for exponent,m,r in cases}
    require(all(expected==1 for pair,expected in zip(inputs,references) if pair in known),"missed factor")
    sources={}
    for method in measure.methods:
        path=here/(method+".cl")
        sources[path.name]=digest(path)
        fragment=path.read_text().split("__kernel void prime_powers")[0]
        # The OpenCL vector constructor uses a comma-separated cast.
        fragment=measure.change(fragment,"return (ulong2)(","return ulong2{")
        head,tail=fragment.split("return ulong2{")
        fragment=head+"return ulong2{"+tail.replace(");","};",1)
        with TemporaryDirectory(dir=here) as temp:
            lib=Path(temp)/"test.dylib"
            subprocess.run(["clang++","-dynamiclib","-O3","-std=c++20","-x","c++","-","-o",lib],
                           input=prefix+fragment+suffix,text=True,check=True)
            compute=ctypes.CDLL(str(lib)).compute
            compute.argtypes=(ctypes.c_uint,ctypes.c_uint64,ctypes.c_int,ctypes.POINTER(ctypes.c_uint64))
            compute.restype=None
            result=(ctypes.c_uint64*2)()
            for (exponent,k),expected in zip(inputs,references,strict=True):
                bits=0
                while (exponent+70)>>bits > 70:
                    bits+=1
                compute(exponent,k,bits,result)
                actual=(result[1]<<32)+result[0]
                require(result[0]<1<<32 and actual==expected,f"{method}: p={exponent} k={k}")
    return dict(sources=sources,positive_controls=len(known),per_kernel=len(inputs),by_bits=by_bits)


if __name__=="__main__":
    report=check()
    dest=here/"checks.json"
    if not dest.exists():
        measure.save(dest,report)
    require(report==json.loads(dest.read_bytes()),"arithmetic checks changed")
    print(report["per_kernel"],"inputs matched in each kernel",report["by_bits"])
