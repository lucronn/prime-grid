"""Extend all saved masks and test direct reductions against the shared computation."""
from hashlib import sha256
from pathlib import Path
from time import process_time

from flint import ctx, fmpz
import numpy as np

from grid_radial_common import scales
from grid_radial_screen import LIMIT, PERIOD, choose_rows
from grid_radial_walk import DRAW, full_grid
from grid_radial_walk_screen import extend, initial
from grid_strip_holdout import small_primes
from principal_factorial_screen import remainder_tree

END = 1 << 18
PACKED = Path(__file__).with_suffix(".mask")
DIGEST = "9a127cb9541d5a28c9deffc4ff26932887354e48638bc5c8018bdb52968b9155"


def coefficients(q, shared, trial, product):
    started = process_time()
    projected = shared.coefficients(q,product)
    elapsed = process_time()-started
    print("Shared projections CPU seconds",elapsed)
    started = process_time()
    result = np.column_stack([remainder_tree(trial,value) for value in projected])
    print("Prime remainders CPU seconds",process_time()-started)
    return projected,result


def direct(q, shared, projected, product, first, final, values):
    """Form full-size row coefficients and check newly struck and surviving labels."""
    rows = choose_rows()
    for i in (0,31,61):
        started = process_time()
        multiplier = shared.multiplier(i)
        full = 2*q*multiplier
        assert full%product == projected[i] and full%PERIOD == rows[i]
        print("Row, multiplier bits, projection replay CPU seconds",
              i+1,multiplier.bit_length(),process_time()-started)
        for strip,passed in ((first ^ final,False),(final,True)):
            index = int(np.flatnonzero(strip & (1<<i))[0])
            scale = int(values[index])
            n = 1+scale*full
            divisor = n.gcd(product*PERIOD)
            assert (divisor == 1) == passed and divisor.gcd(PERIOD)==1
            print("Scale, label bits, gcd",scale,n.bit_length(),divisor)
            del n
        del full, multiplier


def screen():
    if sha256(DRAW.read_bytes()).hexdigest() != DIGEST:
        raise ValueError("Expected the original grid_radial_walk draw")
    trial = np.array([p for p in small_primes(END) if p>LIMIT],dtype=np.int64)
    product = fmpz.primorial_ui(END)//PERIOD
    q,shared = full_grid()
    projected,table = coefficients(q,shared,trial,product)
    values = np.array(scales(),dtype=np.uint64)
    before = initial()[-1]
    after = extend(trial,table)
    assert np.all((after & before)==after)
    peak = values%231==0
    count = int(np.bitwise_count(after).sum())
    group = int(np.bitwise_count(after[peak]).sum())
    ratio = np.prod(1-1/trial)
    print("Expected after extension, all and peak",11_220_215*ratio,1_557_230*ratio)
    print("Actual after extension, all and peak, new exclusions",count,group,11_220_215-count)
    print("Extended mask SHA256",sha256(after.tobytes()).hexdigest())
    direct(q,shared,projected,product,before,after,values)
    if PACKED.exists():
        assert PACKED.read_bytes()==after.tobytes()
    else:
        with PACKED.open("xb") as stream:
            stream.write(after.tobytes())


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    screen()
