"""Generate and inspect the two isolated physical K and six-MMA column passes."""
from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from pathlib import Path
import re
from subprocess import run
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent

UNIT = """
#include "gfn_discovery_byte_fan.cuh"
using namespace fan;

template<bool Inverse>
__device__ __forceinline__ void outer(U* data, Quad* scratch, S q, const Panel* panel) {
    const int lane = threadIdx.x;
    const Frame x = read<Inverse>(data,scratch,panel,lane,q);
    const Coefficients weight{panel->head[lane%32],panel->tail[lane%32]};
    Frame y = evaluate<Inverse>(&x,lane&3,&weight,panel->unit,q);
    write<Inverse>(data,scratch,panel,lane,q,y);
}

template<bool Inverse>
__device__ __forceinline__ void proposed(U* data, const Bank* bank, const Panel* panel) {
    __shared__ Quad buffer[2048];
    const S q = bank->first[0].value;
    if constexpr (Inverse) inner<true>(data,buffer,bank,threadIdx.x,q);
    else outer<false>(data,buffer,q,panel);
    __syncthreads();
    if constexpr (Inverse) outer<true>(data,buffer,q,panel);
    else inner<false>(data,buffer,bank,threadIdx.x,q);
}

template<bool Inverse>
__device__ __forceinline__ void scalar(U* data, const Bank* bank) {
    __shared__ S buffer[8192];
    const S q = bank->first[0].value;
    column_phase<true,Inverse,false>(data,data,bank,q,buffer,threadIdx.x);
    __syncthreads();
    column_phase<false,Inverse,false>(data,data,bank,q,buffer,threadIdx.x);
}
"""

ENTRY = """
extern "C" __global__ void __launch_bounds__(512,2) NAME(
        U* data, const Bank* bank, const Panel* panel) {
    BODY
}
"""


def prepare(path, wide):
    from gfn_discovery_shift_launch import CLANG, RUNTIME
    from gfn_family_column_middle import sources

    unit = UNIT
    for side,value in (("F","false"),("I","true")):
        for name,call in (("K",f"scalar<{value}>(data,bank);"),
                          ("M",f"proposed<{value}>(data,bank,panel);")):
            unit += ENTRY.replace("NAME",name+side).replace("BODY",call)
    runtime = RUNTIME.replace("#define __launch_bounds__(...)",
                              "#define __launch_bounds__(n,m) __attribute__((launch_bounds(n,m)))")
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        for name, text in sources().items():
            if wide and name=="gfn_parity_oriented.cuh":
                original = "return S((I(x)*y+(I(1)<<31))>>32);"
                assert text.count(original)==1
                text = text.replace(original, '''#if defined(__CUDA_ARCH__)
    I value;
    asm("mul.wide.s32 %0, %1, %2;" : "=l"(value) : "r"(x), "r"(y));
    return S((value+(I(1)<<31))>>32);
#else
    '''+original+'''
#endif''')
            (folder/name).write_text(text)
        (folder/"cuda_runtime.h").write_text(runtime)
        cmd = [CLANG,"-std=c++17","-I",folder,"-I",HERE,"-x","cuda","--cuda-gpu-arch=sm_75",
               "-nocudainc","-nocudalib","-Xclang","-target-feature","-Xclang","+ptx75",
               "-O3","--cuda-device-only","-S","-DCOLUMN_KERNELS","-isystem","/opt/homebrew/include",
               "-","-o","-"]
        data = run(cmd,input=unit,text=True,stdout=-1,check=True).stdout
    assert data.count(".visible .entry ") == 4
    bounds = [line.partition("//")[0].split() for line in data.splitlines()
              if "maxntid" in line or "minncta" in line]
    assert bounds == [[".maxntid","512"],[".minnctapersm","2"]]*4
    for section in data.split(".visible .entry ")[1:]:
        key = section[:2]
        ops = Counter(re.findall(r"^\s*(?:@!?%p\d+\s+)?([a-z][\w.]+)\b",section,re.M))
        assert ops["mma.sync.aligned.m8n8k16.row.col.s32.u8.s8.s32"] == (48 if key[0]=="M" else 0)
        assert ops["bar.sync"] == 1
        assert not any("local" in op or "call" in op for op in ops)
        print(key,ops.total(),{op:n for op,n in ops.items() if op.startswith(("ld.","st.","shfl."))})
    path.mkdir(exist_ok=True)
    (path/"fan.ptx").write_text(data)
    print("PTX",sha256(data.encode()).hexdigest())


def build(path, toolkit):
    from gfn_direct_sass import command

    tools = toolkit/"bin"
    assert "V13.0.88" in command(path,[tools/"ptxas","--version"]).stdout
    data = command(path,[tools/"ptxas","-v","-arch=sm_75","fan.ptx","-o","fan.cubin"])
    (path/"compile.log").write_text(data.stderr)
    print(data.stderr)
    for name,flag in (("cuobjdump","-sass"),("nvdisasm","-c")):
        text = command(path,[tools/name,flag,"fan.cubin"]).stdout
        (path/(name+".txt")).write_text(text)
    print("CUBIN",sha256((path/"fan.cubin").read_bytes()).hexdigest())


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("action",choices=("prepare","build"))
    cli.add_argument("path",type=Path)
    cli.add_argument("--wide",action="store_true")
    cli.add_argument("--toolkit",type=Path,default=Path("/tmp/gfn-cuda"))
    args = cli.parse_args()
    if args.action=="prepare":
        prepare(args.path,args.wide)
    else:
        build(args.path,args.toolkit)
