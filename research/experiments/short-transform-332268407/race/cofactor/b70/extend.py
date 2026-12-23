"""Build the recoded variant from the previous, hash-checked complement run."""
from hashlib import sha256
import json
from pathlib import Path
import os
import subprocess
import sys

here = Path(__file__).resolve().parent
previous = here.parent/"b69"
project = Path.home()/"Projects/eff-prime-search"
os.chdir(here)
pins = json.loads((previous/"band.json").read_text())["hashes"]


def load(path):
    raw = path.read_bytes()
    if sha256(raw).hexdigest()!=pins[path.name]:
        raise RuntimeError(f"source changed: {path}")
    return raw.decode()


def edit(name, changes):
    text = load(previous/name)
    for old,new in changes:
        if text.count(old)!=1:
            raise ValueError(old)
        text = text.replace(old,new)
    (here/name).write_text(text)


load(project/"pm1_complement.cpp")
load(project/"pm1_complement.cl")
edit("signed.cl", [
    ("For bit h choose t", "For h=1 or 2 choose t"),
    ("If |x|<q<R/2", "If |x|<q<R"),
    ("One extra cancellation bit incorporates the bit of the exponent.",
     "One or two extra bits implement a digit 1 or 2 instead of 0 or 1."),
    ("-2*B^2 (B=2^14)", "-4*B^2 (B=2^14)"),
    ("(2u<<28)) >> 14) - (2u<<14)", "(4u<<28)) >> 14) - (4u<<14)"),
    ("// |z[5]| < 6.5*B^2 + 12*B; later entries are smaller.",
     "// From z[5] through z[8], -5*B^2 < z[i] < 10*B^2, including carries."),
    ("(uint)(as_int(z[i+5]) >> 14)", "((z[i+5]+(5u<<28)) >> 14) - (5u<<14)"),
    ("    uint x[5] = ", """    // Read u=p+71 normally, keeping e=prefix(u)-1. On bit b,
    // the next e is 2e + (1+b). Thus every step divides by at least
    // 2R and allows any q<R. The last e is p+70 as before.
    uint recoded = p+71;
    initial = 1ul << (71 - (recoded >> bits));
    uint x[5] = """),
    ("needs 15 low bits of q, including bit 0 of q[1]", "needs 16 low bits of q"),
    ("    // If x represents 2^(70-prefix), a square advances the prefix to\n"
     "    // 2*prefix+h. The last prefix p+70 yields 2^(-p).\n", ""),
    ("square(x,q,-inv,((p+70)>>i)&1);", "square(x,q,-inv,1+((recoded>>i)&1));")
])

# Keep all five old controls. Both new ones have q = 7 mod 8.
edit("band.cpp", [
    ("first = upper + 1", "first = ((Big(1)<<69)-2)/(2*target)+1"),
    ("last = ((Big(1)<<69)", "last = ((Big(1)<<70)"),
    ("*last+1 < (Big(1)<<69)", "*last+1 < (Big(1)<<70)"),
    ("reserve(5500000)", "reserve(11000000)"),
    ("composite(550001)", "composite(800001)"),
    ("550000ULL*550000", "800000ULL*800000"),
    ("    std::cout<<\"interval first=\"", """    control(gpu,335076491,15,104336058527ULL);
    control(gpu,335096347,409,3198020537ULL);
    std::cout<<"interval first=\"""")
])

edit("controls.py", [
    ("69-bit","70-bit"),
    ("i << 66, (i + 1) << 66","i << 67, (i + 1) << 67"),
    ("!= 69:", "not in (69,70):"),
    ("    return matches", "    return sorted(matches, key=lambda row:int(row['q']).bit_length())"),
    ("interval(1 << 68, 1 << 69)", "interval(1 << 69, 1 << 70)"),
    ("< 1 << 69 <=", "< 1 << 70 <="),
    ("< 1 << 68 <=", "< 1 << 69 <="),
])
edit("verify.py", [
    ('len(reference["controls"])==5', 'len(reference["controls"])==7'),
    ('"controls.json","verify.py"', '"controls.json","verify.py","extend.py"'),
])
data=subprocess.check_output([sys.executable,"-B","controls.py"])
Path("controls.json").write_bytes(data)
subprocess.run(["clang++","-std=c++20","-O3","-Wall","-Wextra","-I"+str(project),
                "-isystem","/opt/homebrew/include","-L/opt/homebrew/lib","band.cpp",
                "-lgmpxx","-lgmp","-framework","OpenCL","-o","band"],check=True)
