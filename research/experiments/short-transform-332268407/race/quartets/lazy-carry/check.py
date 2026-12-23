from pathlib import Path
from subprocess import run
import hashlib
import json

folder = Path(__file__).resolve().parent
src = folder.parent/"cuda-lazy/source/quartet_lazy_carry.cuh"
code = src.read_text().split("inline void carry_lazy")[0]
stub = """
#define __device__
#define __forceinline__ inline
#define __global__
#define __shared__ static
#define __syncthreads() ((void)0)
struct { unsigned x; } threadIdx,blockIdx;
inline unsigned __umulhi(unsigned a,unsigned b) { return ((unsigned long long)a*b)>>32; }
"""
(folder/"host.h").write_text(code.replace("#include <cuda_runtime.h>",stub))
run(["clang++","-std=c++20","-O2","-Wall","-Wextra","-isystem","/opt/homebrew/include",
     "-L/opt/homebrew/lib","host.cpp","-lgmpxx","-lgmp","-o","check"],cwd=folder,check=True)
results=run(["./check"],cwd=folder,check=True,capture_output=True,text=True)
report=dict(output=results.stdout,source=hashlib.sha256(src.read_bytes()).hexdigest())
print(report)
(folder/"result.json").write_text(json.dumps(report,indent=2))
