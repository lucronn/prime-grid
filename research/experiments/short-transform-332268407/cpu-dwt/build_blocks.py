"""Link a separate, bounded PrMers-compatible test driver to a local Mlucas build."""
from pathlib import Path
import hashlib
import subprocess

directory = Path(__file__).resolve().parent
source = directory / "Mlucas-a75ab56d967e4c448c34e1f9ac5f815cf15d0cdc"
obj = source / "obj"
main = (source / "src/Mlucas.c").read_bytes()
if hashlib.sha256(main).hexdigest() != "57c214e269be0c7839526cd95ea91a8e5d30261e90e0332c66177ae56b5f0d23":
    raise ValueError("unrecognized upstream driver")
text = main.decode()
header = "uint32\ternstMain\n"
point = "\tif(ilo == 0)\n"
if text.count(header) != 1 or text.count(point) != 1:
    raise ValueError("unexpected initialization layout")
text = text.replace(header, '#include "marin-blocks.h"\n' + header)
text = text.replace(point, """
    require_ok(INTERACT && TEST_TYPE == TEST_TYPE_PRP && MODULUS_TYPE == MODULUS_TYPE_MERSENNE &&
               PRP_BASE == 3 && p == search_p && n == transform_n && NTHREADS == 1 &&
               RES_SHIFT == 0 && a && e && arrtmp, "configuration");
    // Reuse a[] for either 64-step power. Leave the other FFT arrays untouched.
    memset(a, 0, nbytes);
    marin_power(a, (uint8 *)e, (int *)arrtmp);
    exit(0);
""" + point)
objects = next(line for line in (obj / "Makefile").read_text().splitlines() if line.startswith("OBJS="))
deps = objects[5:].split()
deps.remove("Mlucas.o")
flags = ["-std=gnu99", "-O3", "-mcpu=native", "-march=native", "-D_GNU_SOURCE", "-DUSE_THREADS",
         "-DUSE_ARM_V8_SIMD", "-I../src", "-I/opt/homebrew/opt/gmp/include", "-I", directory]
subprocess.run(["/usr/bin/clang", *flags, "-x", "c", "-c", "-", "-o", "marin-blocks.o"],
               input=text, text=True, cwd=obj, check=True)
subprocess.run(["/usr/bin/clang", "-o", directory / "marin-blocks", "marin-blocks.o", *deps,
                "-L/opt/homebrew/opt/gmp/lib", "-lgmp"], cwd=obj, check=True)
