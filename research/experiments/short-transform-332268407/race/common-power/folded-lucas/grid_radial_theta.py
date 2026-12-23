"""Put each prime-search position into the class 5 mod 8, preserving the entire sieve."""
from hashlib import sha256
from math import gcd
from pathlib import Path
from random import SystemRandom
from subprocess import run
from tempfile import TemporaryDirectory
from time import process_time

from flint import ctx, fmpz
import numpy as np

from grid_radial_common import WHEEL, scales
from grid_radial_common_density import BATCHES, CAP, LIMIT, N
from grid_radial_eisenstein import MASK_DIGEST
from grid_radial_order_tree import HEIGHT
from grid_radial_walk import full_grid, DRAW
from grid_radial_walk_extend import DIGEST, END, PACKED

PERIOD = fmpz.primorial_ui(END)//2
ODD = WHEEL//64
RADICAL = int(fmpz.primorial_ui(LIMIT)//2)
FILE = Path(__file__).with_suffix(".draw")
DRAW_HASH = "b64e702a15a0aa641febbe3a4cf84a81fc96fd5490912defc9963e824ec2761f"
INDEX_HASH = "83e043e8bebdba4ff14080ad9b08d264a6eea64e56d99f513aaf51d188be17ca"
WORD = 1<<64


def sample(q, rng=None, wheel=WHEEL):
    """One CRT target and an independent 64-bit displacement for each row."""
    if rng is None:
        rng = SystemRandom()
    odd = wheel//(wheel&-wheel)
    small = int(q%odd)
    while True:
        u = 2+4*rng.randrange(wheel)
        if gcd(1+2*small*u,odd)==1:
            return u,rng.randrange(WORD)


def row_seeds(q):
    data = FILE.read_bytes()
    if len(data)!=21*BATCHES or sha256(data).hexdigest()!=DRAW_HASH:
        raise ValueError("Expected the saved theta draw")
    small = int(q%ODD)
    rows = []
    for start in range(0,len(data),21):
        u = int.from_bytes(data[start:start+13],"big")
        z = int.from_bytes(data[start+13:start+21],"big")
        if u>=4*WHEEL or u%4!=2 or gcd(1+2*small*u,ODD)!=1:
            raise ValueError("Invalid theta target")
        rows.append((u,z))
    print("Row bytes, SHA256",len(data),sha256(data).hexdigest())
    return rows


def adjust(k, a, u, z, period=PERIOD, radical=RADICAL):
    """Return the multiplier of 2q, valid for any row and scale in the grid."""
    d = period//gcd(a,radical)
    m = 4*a
    t = (u-int(k%4)*a)*pow(int(d%m),-1,m)%m
    return a*k + d*t + period*(4*a*a*z)


def label(q, shared, seeds, row, a):
    if not 0<=row<BATCHES or not 1<=a<=CAP or WHEEL%a:
        raise ValueError("Unknown row or scale")
    return 1+2*q*adjust(shared.multiplier(row),a,*seeds[row])


def load_grid():
    if sha256(DRAW.read_bytes()).hexdigest()!=DIGEST:
        raise ValueError("Expected the original walk draw")
    q,shared = full_grid()
    return q,shared,row_seeds(q)


def enumerate_low(q,shared,seeds,values,mask):
    """Return low 61 bits of the theta indices in scale-major order."""
    # D=(P/r). Reducing P modulo 4*W*rad(W) keeps D modulo 4a for every r.
    reduced = int(PERIOD%(4*WHEEL*RADICAL))
    low_period = int(PERIOD%WORD)
    table = np.empty((len(values),5),dtype="<u8")
    table[:,0] = values
    table[:,4] = mask
    for i,a in enumerate(values):
        r = gcd(a,RADICAL)
        d = reduced//r
        table[i,1] = r
        table[i,2] = d%(4*a)
        table[i,3] = low_period*pow(r,-1,WORD)%WORD
    ks = shared.coefficients(fmpz(1),fmpz(2*WORD))
    records = np.array([(u%WORD,u//WORD,z,int(ks[i]//2)) for i,(u,z) in enumerate(seeds)],dtype="<u8")
    header = np.array([int(q%WORD),low_period,len(values)],dtype="<u8")
    with TemporaryDirectory() as folder:
        exe = Path(folder)/"theta"
        run(["rtk","proxy","clang++","-O3","-std=c++17",str(Path(__file__).with_suffix(".cpp")),
             "-o",str(exe)],check=True)
        payload = header.tobytes()+records.tobytes()+table.tobytes()
        raw = run(["rtk","proxy",str(exe)],input=payload,capture_output=True,check=True).stdout
    if sha256(raw).hexdigest()!=INDEX_HASH:
        raise ValueError("Theta index replay mismatch")
    print("Scale-major low-word digest",INDEX_HASH)
    indices = np.frombuffer(raw,dtype="<u8")
    assert len(indices)==9_975_704 and np.all(indices<2**61)
    return indices


def check_full(q,shared,seeds,values,mask,indices):
    """Independently evaluate addresses with full arithmetic, including the gcd with P."""
    start = process_time()
    totals = np.cumsum(np.bitwise_count(mask),dtype=np.int64)
    powers = np.array([a&-a for a in values],dtype=np.uint64)
    for i,power in ((0,1),(31,4),(61,64)):
        k = shared.multiplier(i)
        u,z = seeds[i]
        for passes in (False,True):
            eligible = ((mask>>i)&1)==passes
            pos = int(np.flatnonzero(eligible & (powers==power))[-1])
            a = values[pos]
            h = adjust(k,a,u,z)
            assert h%(4*a)==u%(4*a)
            n = 1+2*q*h
            assert n%8==5 and N<n.bit_length()<=HEIGHT
            divisor = n.gcd(PERIOD)
            assert (divisor==1)==passes and divisor==(1+2*(q%PERIOD)*(k%PERIOD)*a).gcd(PERIOD)
            if passes:
                rank = int(totals[pos])-int(mask[pos]>>i).bit_count()
                assert int((n%WORD)//8)==int(indices[rank])
            print("Row, scale, bits, gcd, low index",i+1,a,n.bit_length(),divisor,int((n%WORD)//8))
    print("Full-precision control CPU seconds",process_time()-start)


def main():
    assert PERIOD.bit_length()==377_192 and WHEEL%128==64
    assert RADICAL==gcd(int(PERIOD),ODD)
    assert (4*WHEEL).bit_length()==98
    q,shared,seeds = load_grid()
    data = PACKED.read_bytes()
    assert sha256(data).hexdigest()==MASK_DIGEST
    mask = np.frombuffer(data,dtype="<u8")
    values = scales()
    assert len(values)==len(mask) and len(values)*BATCHES==57_074_844
    indices = enumerate_low(q,shared,seeds,values,mask)
    print("Checked, survivors, first and last index low words",len(values)*BATCHES,len(indices),
          indices[0],indices[-1])
    check_full(q,shared,seeds,values,mask,indices)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    main()
