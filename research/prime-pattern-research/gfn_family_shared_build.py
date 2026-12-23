"""Build both isolated public plans with the same CUDA compiler and flags."""

from pathlib import Path
import re
import subprocess
import sys

import gfn_t4


def build(compiler, local_gmp):
    gfn_t4.require(compiler in gfn_t4.COMPILERS, "invalid host compiler")
    includes = []
    libraries = ["-lgmpxx", "-lgmp"]
    if local_gmp:
        includes = ["-Iusr/include", "-Iusr/include/x86_64-linux-gnu"]
        libraries = ["usr/lib/x86_64-linux-gnu/libgmpxx.a", "usr/lib/x86_64-linux-gnu/libgmp.a"]
    for d in (484, 538):
        command = ["nvcc", "-ccbin", compiler, "-std=c++17", "-O3", "-arch=sm_75",
                   "-Xptxas=-v", f"-DWIDE_PLAN={d}", *includes, "-o", f"shared{d}",
                   "gfn_family_shared_device.cu", *libraries, "-ldl"]
        result = subprocess.run(command, capture_output=True, text=True, timeout=65)
        if result.returncode:
            print(result.stdout[-2000:], file=sys.stderr)
            print(result.stderr[-10000:], file=sys.stderr)
            raise RuntimeError("CUDA compilation failed")
        print("COMPILED", d)
        # Preserve the full resource lines in stdout, without the worker's
        # bounded stderr tail cutting off the first of the two builds.
        print(result.stderr.rstrip())
        functions = re.findall(r"Function properties for (\w+)", result.stderr)
        gfn_t4.require(len(functions) >= 5, "missing assembler log")
    check = Path("check")
    check.write_text("""#!/usr/bin/env python3
import subprocess
for d in (484, 538):
    subprocess.run([f"./shared{d}"], check=True)
print("PASS SHARED DEVICE")
""")
    check.chmod(0o700)


if __name__ == "__main__":
    if len(sys.argv) != 3 or sys.argv[2] not in ("stock", "local"):
        raise ValueError("expected compiler and GMP source")
    build(sys.argv[1], sys.argv[2] == "local")
