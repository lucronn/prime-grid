"""Screen every row by sampling only the residues needed for the small primes."""
from hashlib import sha256
from pathlib import Path
from random import Random, SystemRandom
from subprocess import run
from tempfile import TemporaryDirectory
from time import perf_counter

from flint import ctx, fmpz
import numpy as np

from grid_radial_common import scales
from grid_radial_common_density import BATCHES, N
from grid_radial_step import FILE, SIZE, step_product
from grid_radial_order_tree import LEAVES
from grid_strip_holdout import small_primes

LIMIT = 65536
PERIOD = fmpz.primorial_ui(LIMIT)
RESIDUES = Path(__file__).with_suffix(".residues")
STAGES = (67,4096,LIMIT)


def choose_rows():
    """Store u = 2qk mod P. Under the truncated sampling rule each even u is equiprobable."""
    width = (PERIOD.bit_length()+7)//8
    if not RESIDUES.exists():
        rng = SystemRandom()
        ceiling = int(PERIOD)//2
        values = b"".join((2*rng.randrange(ceiling)).to_bytes(width,"big") for _ in range(BATCHES))
        with RESIDUES.open("xb") as out:
            out.write(values)
    data = RESIDUES.read_bytes()
    assert len(data) == width*BATCHES
    rows = [fmpz(int.from_bytes(data[i:i+width],"big")) for i in range(0,len(data),width)]
    assert all(0 <= u < PERIOD and u%2 == 0 for u in rows)
    print("Row residue SHA256",sha256(data).hexdigest())
    return rows


def sieve(values, rows):
    primes = list(small_primes(LIMIT))[1:]
    header = np.array([len(values),len(rows),len(primes)],dtype="<u4")
    strikes = np.empty((len(primes),len(rows)+1),dtype="<u2")
    with TemporaryDirectory() as folder:
        exe = Path(folder)/"screen"
        run(["rtk","proxy","clang++","-O3","-std=c++17",str(Path(__file__).with_suffix(".cpp")),
             "-o",str(exe)],check=True)
        started = perf_counter()
        for i,p in enumerate(primes):
            strikes[i,0] = p
            for j,u in enumerate(rows):
                c = int(u%p)
                strikes[i,j+1] = pow(-c,-1,p) if c else 0
        prepared = perf_counter()
        payload = header.tobytes()+values.tobytes()+strikes.tobytes()
        raw = run(["rtk","proxy",str(exe)],input=payload,capture_output=True,check=True).stdout
        print("Residue table and sieve wall seconds",prepared-started,perf_counter()-prepared)
    return np.frombuffer(raw,dtype="<u8").reshape((len(STAGES),len(values)))


def validate(values, rows, stages):
    """Check sampled flags with integer gcd and the untransformed coefficients."""
    prior = None
    rng = Random(859919)
    peak = values % 231 == 0
    print("Positions at multiples of 231",int(peak.sum())*len(rows))
    for limit,flags in zip(STAGES,stages,strict=True):
        if prior is not None:
            assert np.all((prior & flags) == flags)
        prior = flags
        count = int(np.bitwise_count(flags).sum())
        print("Through",limit,"kept",count,"rejected",len(rows)*len(values)-count)
        print("Kept at multiples of 231",int(np.bitwise_count(flags[peak]).sum()))
        print("Little-endian mask SHA256",sha256(flags.tobytes()).hexdigest())
        wheel = fmpz.primorial_ui(limit)
        for j,u in enumerate(rows):
            for i in (0,len(values)-1,rng.randrange(len(values)),rng.randrange(len(values))):
                hit = (1+u*int(values[i])).gcd(wheel) == 1
                assert hit == bool(int(flags[i]) & (1<<j))
        assert int(flags.max()) < 1<<len(rows)
    counts = [int(np.count_nonzero(prior & (1<<j))) for j in range(len(rows))]
    assert sum(counts) == count
    print("Row range",min(counts),max(counts),"gcd checks",4*len(rows)*len(stages))


def full_size_control(values, rows, flags):
    """Realize two labels from row 0 with the saved step. Only the residues are sampled."""
    factors = []
    with FILE.open("rb") as source:
        for _ in range(LEAVES):
            record = source.read(SIZE)
            assert len(record) == SIZE
            factors.append(fmpz(int.from_bytes(record[-64:],"big")))
        assert not source.read(1)
    q = step_product(factors)
    del factors
    # Use k=1 mod q and 2qk=u mod P. Pick a deterministic representative
    # well inside the allowed k interval to exercise the full arithmetic.
    half = PERIOD//2
    inverse = pow(q%half,-1,half)
    target = (rows[0]//2)*inverse%half
    # k=1+q*t with t a bounded power of two plus a CRT correction.
    t = fmpz(1) << (N-2*q.bit_length()+2)
    t += ((target-1)*inverse-t)%half
    k = 1+q*t
    del t
    step = 2*q*k
    assert step%PERIOD == rows[0] and (k-1)%q == 0
    del k, q
    assert N+1 <= step.bit_length() <= N+4
    for keep in (0,1):
        i = int(np.flatnonzero((flags & 1) == keep)[0])
        n = 1+step*int(values[i])
        divisor = n.gcd(PERIOD)
        assert (divisor == 1) == bool(keep)
        assert N < n.bit_length() <= N+44
        print("Example scale, label bits, gcd with screen",int(values[i]),n.bit_length(),divisor)
        del n


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    coefficients = np.array(scales(),dtype="<u8")
    rows = choose_rows()
    stages = sieve(coefficients,rows)
    validate(coefficients,rows,stages)
    if FILE.exists():
        full_size_control(coefficients,rows,stages[-1])
