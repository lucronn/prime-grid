"""Compute one exact part of each raw parity. The other terms are still needed."""
from hashlib import sha256
import json
from pathlib import Path
from random import Random
import subprocess
import sys
from tempfile import TemporaryDirectory

import numpy as np

from test import HERE, check, norm_parity, require

M = 332192808
WIDTH = 27
SOURCE = HERE/"contract.cpp"
MASK = HERE.parent/"raw-mask"


def compile_cpp(source, output):
    subprocess.run(["clang++","-std=c++17","-O3","-mcpu=native","-Wall","-Wextra",
                    str(source),"-o",str(output)],check=True)


def get_masks(work):
    reference = json.loads((MASK/"result.json").read_bytes())
    exe = work/"mask"
    source = MASK/"mask.cpp"
    require(sha256(source.read_bytes()).hexdigest()==reference["source"],"mask source changed")
    compile_cpp(source,exe)
    run = subprocess.run([str(exe),str(M),str(WIDTH),"65536"],capture_output=True,check=True)
    size = 1<<(WIDTH-3)
    possible,rough = run.stdout[:size],run.stdout[size:]
    for label,bitmap in (("possible",possible),("rough",rough)):
        require(sha256(bitmap).hexdigest()==reference["full"][label]["sha256"],"different mask")
    return int.from_bytes(possible,"little"),int.from_bytes(rough,"little")


def validate_kernel(kernel,k,full_prefix):
    D = 1<<k
    # Check floor(a*b/(4D)) against independently counted small norms,
    # grouping b into the intervals where the quotient is constant.
    data = np.unpackbits(np.frombuffer(kernel,np.uint8),bitorder="little")
    prefix = np.bitwise_xor.accumulate(data)
    require(len(data)==D and prefix[-1]==0,"kernel parity")
    checked = 0
    for a in range(1,1024,2):
        # For a=2v+1, floor(ab/M) mod 2 is the XOR of v thresholds.
        # ceil((ceil(jM/a)-1)/2) odd numbers are below threshold jM/a.
        indices = (np.arange(1,(a+1)//2,dtype=np.int64)*(4*D)+a-1)//a//2
        parity = int(np.bitwise_xor.reduce(prefix[indices-1],initial=0))
        require(parity==norm_parity(a),"floor-sum mismatch")
        checked += 1
    if full_prefix:
        for a in (3*D//2+1, 7*D//4-1, 15*D//8+3, 31*D//16-9):
            expected = sum(norm_parity(n) for n in range(a,0,-2*(2*D-a)))%2
            observed = 0
            for start in range(0,D,1<<18):
                stop = min(D,start+(1<<18))
                odd = 2*np.arange(start,stop,dtype=np.int64)+1
                observed ^= int(np.bitwise_xor.reduce((odd*a//(4*D))&data[start:stop]))
            require(observed==expected,"high floor-sum mismatch")
            checked += 1
    return checked


def verify_outputs(kernel,output,k):
    # Random positions verified by direct factorization of the small
    # odd multiplier. The 100-million-digit candidate is not factored here.
    D = 1<<k
    gen = Random(817111)
    def divisors(u):
        factors = [1]
        p = 3
        while p*p<=u:
            if u%p==0:
                prev = list(factors)
                term = p
                while u%p==0:
                    u //= p
                    factors.extend(v*term for v in prev)
                    term *= p
            p += 2
        if u>1:
            factors += [u*v for v in factors]
        return factors

    def bit(raw,i):
        return (raw[i//8]>>(i%8))&1

    positions = [0,1,D-1,(1<<WIDTH)-1]+gen.sample(range(1<<WIDTH),1024)
    for j in positions:
        parity = 0
        for d in divisors(2*j+1):
            r = d%(4*D)
            parity ^= bit(kernel,min(r,4*D-r)//2)
        require(parity==bit(output,j),"divisor sum mismatch")
    return len(positions)


def compute(exe,k,masks,options):
    require((1<<k)+k+2<=M,"insufficient stabilization depth")
    run = subprocess.run([str(exe),str(k),str(WIDTH),*options],capture_output=True,check=True)
    divided,expanded = map(float,run.stderr.split())
    split = 1<<(k-3)
    kernel,output = run.stdout[:split],run.stdout[split:]
    require(len(output)==1<<(WIDTH-3),"short output")
    passed = validate_kernel(kernel,k,bool(options))
    outputs = verify_outputs(kernel,output,k)
    bits = int.from_bytes(output,"little")
    if options:
        require(M%4==0 and M//2+14+(1<<k)+1<=M,"outside plateau")
        # Add the known x=1 contribution, u an odd square.
        squares = bytearray(len(output))
        for x in range(1,1<<14,2):
            j = x*x//2
            squares[j//8] ^= 1<<(j%8)
        bits ^= int.from_bytes(squares,"little")
    possible,rough = masks
    false_ones = bits & ~possible
    require(false_ones,"unexpected agreement on known zeros")
    row = dict(k=k, mass_bound=1<<k, aligned_exponent=M-k-2, kernel_sha256=sha256(kernel).hexdigest(),
               kernel_weight=int.from_bytes(kernel,"little").bit_count(),
               output_sha256=sha256(output).hexdigest(), positions=1<<WIDTH,
               ones=bits.bit_count(), ones_on_proven_zeros=false_ones.bit_count(),
               first_forced_cancellation_u=2*((false_ones & -false_ones).bit_length()-1)+1,
               ones_on_rough=(bits & rough).bit_count(), floor_checks=passed,
               direct_divisor_checks=outputs)
    if options:
        row.pop("aligned_exponent")
        row["square_terms"] = 1<<13
        row["corrected_sha256"] = sha256(bits.to_bytes(len(output),"little")).hexdigest()
    times = dict(k=k, seconds_for_kernel=divided, seconds_for_positions=expanded)
    print(row,times,flush=True)
    return row,kernel,times


def run(options):
    controls = check(prefix=bool(options))
    with TemporaryDirectory(dir=HERE) as directory:
        work = Path(directory)
        exe = work/"contract"
        compile_cpp(SOURCE,exe)
        raw = subprocess.check_output([str(exe),"6","6",*options],stderr=subprocess.PIPE)
        require(int.from_bytes(raw[:8],"little")==controls[-1]["kernel"] and
                int.from_bytes(raw[8:],"little")==controls[-1]["coefficients"],"native mismatch")
        masks = get_masks(work)
        rows = []
        times = []
        for k in (20,22,24):
            result,kernel,timing = compute(exe,k,masks,options)
            rows.append(result)
            times.append(timing)
    data = dict(source=sha256(SOURCE.read_bytes()).hexdigest(),m=M,controls=controls,rows=rows)
    return data,kernel,times


if __name__=="__main__":
    require(sys.argv[1:] in ([],["--prefix"],["--prefix","--record"]) and sys.byteorder=="little",
            "use --prefix or no arguments")
    options = sys.argv[1:2]
    data,kernel,times = run(options)
    path = HERE/("prefix.json" if options else "result.json")
    kernel_path = HERE/("prefix.bits" if options else "kernel.bits")
    if "--record" in sys.argv:
        with kernel_path.open("xb") as f:
            f.write(kernel)
        with path.open("x") as f:
            json.dump(dict(data,local_timings=times),f,indent=2)
            f.write("\n")
    saved = json.loads(path.read_bytes())
    saved.pop("local_timings")
    if not options:
        # The first record predates the addition of the prefix option.
        saved["source"] = json.loads((HERE/"prefix.json").read_bytes())["source"]
    require(saved==data and kernel_path.read_bytes()==kernel,"recorded computation changed")
