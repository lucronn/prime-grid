"""Assemble a self-contained CUDA source set from the measured M4 code."""
from hashlib import sha256
from pathlib import Path
import re
import subprocess
import sys
import tempfile

here=Path(__file__).resolve().parent
wide=here.parent
sys.path.insert(0,str(wide))
import measure as m
import search
from measure import require, change


def kernel():
    text=(wide/"three.cl").read_text().split("__kernel void prime_powers")[0]
    text=change(text,"inline ulong2 residue(uint p, ulong k, ulong initial, int bits)",
                "__device__ __forceinline__ ulonglong2 residue(U p, W k)")
    text=change(text,"bits = 26 - (int)clz(code);","int bits = 26 - __clz(code);")
    text=change(text,"return (ulong2)(a,upper);","return make_ulonglong2(a,upper);")
    text=text.replace("mul_hi(","__umulhi(")
    return re.sub(r"\buint\b","U",re.sub(r"\bulong\b","W",text))


def schedule():
    reference=(m.project/"pm1_complement.cpp").read_text()
    primes=reference[reference.index("std::vector<U> primes()"):reference.index("std::vector<Strike> strikes(")]
    primes=change(primes,"std::vector<U> primes()","std::vector<U> primes(U sieve_limit)")
    strikes=(wide/"paired.h").read_text()
    strikes=change(strikes,"U max_m, bool paired","U max_m, const std::vector<U>& small")
    strikes=change(strikes,'    require(paired, "paired kernel requires two progressions");\n    const auto small=primes();\n',"")
    jobs=reference[reference.index("bool admissible("):reference.index("void audit_block(")]
    controls=",\n".join(f"    {{{p},{mul},{r}ULL}}" for p,mul,r in m.cases)
    return primes+strikes+"\n"+jobs+"constexpr W controls[][3]={\n"+controls+"\n};\n"


def files():
    m.sources()
    bundle={f:(here/f).read_text() for f in ("common.hpp","engine.cu","run.cu","verify.hpp")}
    bundle.update({"power.cuh":kernel(),"schedule.hpp":schedule()})
    return bundle


def hashes():
    return {name:sha256(text.encode()).hexdigest() for name,text in files().items()}


# Host-only compilation is a preflight for source assembly. The device
# code, cross-device counts and positive controls are tested on the T4.
stub=r"""
#pragma once
#include <cstdint>
#include <cstdlib>
#define __device__
#define __global__
#define __shared__
#define __forceinline__ inline
struct { unsigned x; } threadIdx,blockIdx,blockDim;
struct ulonglong2 { unsigned long long x,y; };
ulonglong2 make_ulonglong2(uint64_t x,uint64_t y) { return {x,y}; }
unsigned __umulhi(unsigned a,unsigned b) { return uint64_t(a)*b>>32; }
int __clz(unsigned a) { return __builtin_clz(a); }
int __popc(unsigned a) { return __builtin_popcount(a); }
int __ffs(unsigned a) { return __builtin_ffs(a); }
void __syncthreads() {}
unsigned atomicOr(unsigned* x,unsigned y) { unsigned z=*x; *x|=y; return z; }
unsigned atomicAdd(unsigned* x,unsigned y) { unsigned z=*x; *x+=y; return z; }
using cudaError_t=int;
constexpr int cudaSuccess=0, cudaMemcpyDeviceToHost=1, cudaMemcpyHostToDevice=2;
int cudaGetLastError() {return 0;}
const char* cudaGetErrorString(int) {return "";}
int cudaMalloc(void**,size_t) {return 0;}
int cudaFree(void*) {return 0;}
int cudaMemcpy(void*,const void*,size_t,int) {return 0;}
int cudaMemset(void*,int,size_t) {return 0;}
"""

test=r"""
int main() {
    for (auto [p,m,r]:controls) {
        auto a=residue(p,m*r);
        require(a.x==1 && a.y==0,"missing known factor");
        audit_power(p,{m*r,a.x,a.y});
    }
    for (U j=0;j<12;++j) {
        for (U i=0;i<=1024;++i) {
            W k=edge(j)+(edge(j+1)-edge(j)-1)*i/1024;
            auto a=residue(target,k);
            audit_power(target,{k,a.x,a.y});
        }
    }
    auto jobs=schedule(target,edge(0),edge(0)+5499999999ULL,true);
    W positions=0;
    for (Block b:jobs) positions+=U(b.packed);
    std::cout<<jobs.size()<<" "<<positions<<" "<<edge(0)<<" "<<edge(12)-1<<std::endl;
    for (U limit:{4096,8192,16384,32768}) {
        auto small=primes(limit);
        auto rows=strikes(target,1,small);
        U n=0;
        for (U s:small) {
            U lanes=1;
            while (lanes*s<256) lanes*=2;
            n+=lanes;
        }
        require(rows.size()==n,"strike table disagreement");
    }
}
"""


def cpu():
    with tempfile.TemporaryDirectory(dir=here) as tmp:
        out=Path(tmp)
        for name,data in files().items():
            (out/name).write_text(data)
        (out/"cuda_runtime.h").write_text(stub)
        host=re.sub("<<<.*?>>>","",(out/"run.cu").read_text())
        host=change(host,"int main(int argc,char** argv)","int device_main(int argc,char** argv)")
        (out/"host.cpp").write_text(host+test)
        subprocess.run(["clang++","-std=c++17","-O1","-I.","host.cpp","-o","host"],
                       cwd=out,timeout=15,check=True)
        line=subprocess.check_output(["./host"],cwd=out,timeout=6,text=True)
    plan=m.schedule(*m.window)
    require(list(map(int,line.split()))==[plan["blocks"],plan["positions"],search.interval(0)[0],
                                         search.interval(11)[1]],"wrong host plan")
    print("CPU checks",12*1025,"powers",len(m.cases),"known divisors",line.strip())


if __name__=="__main__":
    cpu()
