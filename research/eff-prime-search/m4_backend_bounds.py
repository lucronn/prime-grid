"""Host-only checks for the M344700023 Apple GPU backend comparison."""

from math import gcd
from pathlib import Path
import re
import subprocess
import sys
import tempfile


EXPONENT = 344_700_023
FORGE_COMMIT = "5ce98379818e798d2918f53b4bfc2f129284f984"


def zero_coefficient(q, n):
    # Every input digit is d. At k=0, only (0,0) has weight 1.
    # All remaining pairs wrap, with ceil(qi/n)+ceil(q(n-i)/n)-q = 1.
    assert gcd(q, n) == 1
    d = (1 << (q//n))-1
    return (2*n-1)*d*d


def toy_convolution():
    q, n = 37, 8
    d = (1 << (q//n))-1
    positions = [(q*i+n-1)//n for i in range(n)]
    residue = sum(d << b for b in positions)
    coefficients = [0]*n
    for i in range(n):
        for j in range(n):
            k = (i+j) % n
            e = positions[i]+positions[j]-positions[k]-q*((i+j)//n)
            assert e in (0, 1)
            coefficients[k] += d*d << e
    assert coefficients[0] == zero_coefficient(q, n)
    reconstructed = sum(c << b for c,b in zip(coefficients, positions))
    assert (reconstructed - residue*residue) % ((1 << q)-1) == 0


def forge_plan(checkout):
    commit = subprocess.check_output(["git","-C",str(checkout),"rev-parse","HEAD"],
                                     text=True).strip()
    if commit != FORGE_COMMIT:
        raise ValueError("Unexpected MersenneForge commit")
    def source(name):
        return subprocess.check_output(
            ["git","-C",str(checkout),"show",f"{commit}:src/backend/gpu/{name}.rs"],text=True)
    model, wide = source("model"), source("wide")
    def constant(src,name):
        return re.search(rf"(?m)^(?:pub )?const {name}:[^\n]*;",src).group()
    def function(src,name):
        return re.search(rf"(?ms)^pub fn {name}\(.*?^\}}",src).group()

    # Extract the upstream arithmetic planner unchanged, without the GPU runtime or tables.
    code = [constant(model,n) for n in ("N_MIN","W_MIN")]
    code += [constant(wide,n) for n in ("N_MAX","W_MAX","Z_LIMIT")]
    code += [function(wide,n) for n in ("capacity_bound","choose_n","edge","top")]
    code.append("""
fn main() {
    let p = 344_700_023;
    assert_eq!(top(), 301_989_546);
    assert_eq!(choose_n(p), None);
    let coefficient_bound = capacity_bound(p, 1 << 25).unwrap();
    assert!(coefficient_bound <= Z_LIMIT);
    println!("Stock wide planner limit={}, target={:?}, enlarged coefficient bound={}",
             top(), choose_n(p), coefficient_bound);
}""")
    with tempfile.TemporaryDirectory() as scratch:
        root = Path(scratch)
        (root/"plan.rs").write_text("\n".join(code))
        subprocess.run(["rustc","--edition=2024","plan.rs","-o","plan"],cwd=root,check=True)
        subprocess.run([str(root/"plan")],check=True)


if __name__ == "__main__":
    toy_convolution()
    goldilocks = (1 << 64)-(1 << 32)+1
    coefficient = zero_coefficient(EXPONENT,1 << 24)
    assert coefficient > goldilocks
    assert (goldilocks-1)//192 % 3 != 0
    print(f"16M Marin coefficient {coefficient}, modulus {goldilocks}",flush=True)
    n = 1 << 25
    traffic = 2*((25+1)//2)*2*16*n
    print(f"Hypothetical wide radix-4 stage traffic {traffic:,} bytes, "
          f"{1000*traffic/120e9:.3f} ms at 120 GB/s",flush=True)
    if len(sys.argv) == 2:
        forge_plan(Path(sys.argv[1]).resolve())
    elif len(sys.argv) != 1:
        raise SystemExit("Usage: m4_backend_bounds.py [MERSENNEFORGE_CHECKOUT]")

