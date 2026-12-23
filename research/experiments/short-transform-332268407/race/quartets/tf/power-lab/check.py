from pathlib import Path
import subprocess
from hashlib import sha256
import json

folder=Path(__file__).resolve().parent
src=(folder / '../../../../../../eff-prime-search/quartet_tf_power.cuh')
stub="""
#include <cmath>
#include <cstdint>
#define __device__
#define __forceinline__ inline
inline float __ll2float_rn(long long x) {return float(x);}
inline int __float2int_rn(float x) {return int(std::nearbyint(x));}
inline float __frcp_rn(float x) {return 1.0f/x;}
inline uint64_t __umul64hi(uint64_t x,uint64_t y){return (__uint128_t(x)*y)>>64;}
"""
(folder/'host.h').write_text(src.read_text().replace('#include <cuda_runtime.h>',stub))
subprocess.run(['clang++','-std=c++17','-O3','-Wall','-Wextra','-fsanitize=undefined',
                '-fno-sanitize-recover=all','check.cpp','-o','test'],cwd=folder,check=True)
test=subprocess.run(['./test'],cwd=folder,check=True,text=True,capture_output=True)
report=dict(source=sha256(src.read_bytes()).hexdigest(),result=test.stdout)
print(report)
(folder/'result.json').write_text(json.dumps(report,indent=2))
