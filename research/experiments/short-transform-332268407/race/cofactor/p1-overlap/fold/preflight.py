"""Compile the prospective short P-1 worker and replay its exponent identity."""
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
PAIR = HERE.parent
sys.path.insert(0,str(PAIR))
from run_pair import exponent_bytes, sources, replace_once, require, pilot
from audit_pair import read, boundaries

L, M = 128,113
B = 1<<L
SRC = pilot.RACE/"checked-prpll"


def worker():
    staged = sources()
    main = staged["main.cpp"]
    main = replace_once(main,"int run(int argc, char** argv) {",
                        (HERE/"block.inc").read_text()+"\nint run(int argc, char** argv) {")
    main = replace_once(main,"    Gcd gcd(shared);\n","")
    main = replace_once(main,"gpu->pm1Stage1(task, gcd)", "CheckedBlock{*gpu}.run(power)")
    staged["main.cpp"] = main
    staged["Fold.h"] = (HERE/"Fold.h").read_text()
    return staged


def build(targets):
    with tempfile.TemporaryDirectory() as tmp:
        folder = Path(tmp)
        for name,text in worker().items():
            (folder/name).write_text(text)
        command = ["clang++","-std=c++20","-I"+str(SRC/"src")]
        subprocess.run(command+["-DMETAL_BACKEND","-I"+str(SRC/"src/metal"),
                                "-fsyntax-only",str(folder/"main.cpp")],check=True)
        program = folder/"control"
        subprocess.run(command+["-Wl,-dead_strip",str(HERE/"reference.cpp"),str(SRC/"build-metal/Pm1.o"),
                                "-o",str(program)],check=True)
        process = subprocess.run([program],input="\n".join(map(str,targets)),text=True,
                                 capture_output=True,check=True)
    rows = [tuple(map(int,line.split())) for line in process.stdout.splitlines()]
    require([r[0] for r in rows]==targets+[0,1,2,3],"incorrect control size")
    return rows


def proof(exponent, row):
    label,head,carry,rem,x,d = row
    prefix = exponent >> (L*M)
    parts = [(exponent >> (i*L))%B for i in range(M)]
    require(exponent.bit_length()==14476 and head==prefix and
            (carry,rem)==divmod(sum(parts)+prefix,B-1), "wrong folded exponent")
    require(x==3**head and d==3**(head+carry),"incorrect seeds")
    # Calculate the exact exponents without taking residues or using the native fold.
    current = prefix
    product = carry
    for part in reversed(parts):
        product += current
        current = B*current + part
    require(current==exponent and divmod(current,B-1)==(product,rem),"quotient identity")
    return dict(p=label,head=head,h=carry,seed_bits=d.bit_length(),r=f"{rem:032x}")


def replay(exponent, row, modulus):
    _,_,_,rem,x,d = row
    for i in range(M-1,-1,-1):
        for bit in range(L-1,-1,-1):
            x = x*x%modulus
            if exponent & (1 << (i*L+bit)):
                x = 3*x%modulus
        if i:
            d = d*x%modulus
    require(x==pow(3,exponent,modulus) and d%modulus==pow(3,exponent//(B-1),modulus),
            "chain differs from reference")
    def passes(check,end):
        right = check%modulus
        for bit in range(L-1,-1,-1):
            right = right*right%modulus
            if (rem>>bit)&1:
                right = 3*right%modulus
        return right==check*end%modulus
    require(passes(d,x),"honest trace rejected")
    require(not passes(d,x^1) and not passes(d^1,x),"endpoint fault missed")
    # Change each chunk output in turn by a factor of two, propagating the
    # corruption through every subsequent state. The final product and end
    # point both change under this fault.
    faults = 0
    for index in range(1,M+1):
        factor = 2
        changed = d
        for _ in range(index,M):
            changed = changed*factor%modulus
            factor = pow(factor,B,modulus)
        require(not passes(changed,x*factor%modulus),"propagated fault missed")
        faults += 1
    return faults+2


def evaluate():
    targets = read(PAIR.parent/"yields.json")["targets"][1:]
    require(len(targets)==10,"target inventory")
    rows = build(targets)
    samples = []
    faults = 0
    modulus = (1<<127)-1
    for row in rows:
        p = row[0]
        if p in targets:
            e = int.from_bytes(exponent_bytes(p),"little")
            samples.append(proof(e,row))
            faults += replay(e,row,modulus)
        elif p == 3:
            proof((1<<14476)-1,row)
        else:
            proof((3072<<(M*L))+(B-1)-3072-1+p,row)
    # In the native schedule each block checks a product with L squares
    # and at least m-1 internal multiplications, then multiplies by the end
    # and by the correction term. Omit setup of 3^(2^L) and H corrections.
    length,ends = boundaries(14476)
    updates = 14475
    blocks = [end-begin for begin,end in zip([1]+ends,ends)]
    previous = sum(min(length,n)+n//min(length,n)+1 for n in blocks)
    require(sum(blocks)==updates,"wrong native interval")
    return dict(samples=samples,carry_edge_cases=4,modulus=str(modulus),rejected_faults=faults,
                current=dict(steps=updates,blocks=len(ends),minimum_check_ops=previous),
                trial=dict(steps=M*L,blocks=1,check_ops=M+L,products=M,squares=L),
                hashes={name:sha256((HERE/name).read_bytes()).hexdigest()
                        for name in ("Fold.h","block.inc","reference.cpp")})


if __name__=="__main__":
    require(sys.argv[1:] in ([],["--record"]),"usage: preflight.py [--record]")
    result = evaluate()
    path = HERE/"preflight.json"
    if sys.argv[1:]:
        with path.open("x") as f:
            json.dump(result,f,indent=2,allow_nan=False)
            f.write("\n")
    require(read(path)==result,"control differs")
    print({k:v for k,v in result.items() if k not in ("samples","hashes")})
