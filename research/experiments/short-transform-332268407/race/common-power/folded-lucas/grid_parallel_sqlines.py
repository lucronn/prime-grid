"""Character and line sieve for the full balanced grid, using the viewer's prime strips."""
from hashlib import sha256
from math import isqrt
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

import numpy as np
from flint import arb, ctx

from grid_companion_powers import viewer_sieve
from grid_parallel_sqperiod import combine, short_primes, TRIAL
from grid_parallel_sqprimitive import DIGEST, LAST, LIMIT, LOWER, ROWS, WIDTH
from grid_strip_holdout import LAST as PIXEL_LIMIT, small_primes

SOURCE = Path(__file__).parent
DENSE_DIGEST = "cd31b40aace31b01a7904cb9fd52961c71ae70ba65cf1431ee77a0b69e3c8d86"
HOLDOUT = "2b536aef3e584eed3f25b2e89f634815485276c599d10d78e15bcfd1eef4605e"


def pixels(end):
    first = LIMIT + 1 + (-LIMIT) % 12
    last = end - (end-1) % 12
    size = 1+(last-first)//12
    raw = viewer_sieve(PIXEL_LIMIT, f"""
        process.stdout.write(primeProgression({last}, {size}, 12).reverse());
    """)
    flags = np.ones(size, dtype=np.uint8)
    for p in small_primes(isqrt(end)):
        if p > 3:
            flags[(-first*pow(12,-1,p)) % p::p] = 0
    assert flags.tobytes() == raw
    return (first + 12*np.flatnonzero(flags)).astype('<u4')


def geometry():
    beta = (arb(3).log()/arb(2).log()-1)/2
    assert LOWER < beta*2**64 < LOWER+1
    assert 4563*1330-389*15601 == 1
    assert 3299 < (1330*beta-389)*LAST < 3300
    assert -688 < (15601*beta-4563)*LAST < -687


def compile_native(name, dest):
    run(['rtk', 'proxy', 'clang++', '-std=c++17', '-O3', '-Wall', '-Wextra',
         SOURCE/(name+'.cpp'), '-o', dest], check=True)


def verify(path):
    mask = np.memmap(path, dtype=np.uint8, mode='r', shape=(ROWS, WIDTH))
    digest = sha256(mask).hexdigest()
    # The last x column has padded zeros for the rows that are shorter.
    counts = np.zeros(4,dtype=np.int64)
    for start in range(0,ROWS,128):
        counts += np.bincount(mask[start:start+128].ravel(), minlength=4)
    counts[0] -= ROWS*WIDTH-LAST
    print("Counts and digest", counts.tolist(), digest)
    return digest


def replay(folder, end):
    geometry()
    prime_file = folder/'pixels'
    trial = pixels(end)
    print("Verified prime pixels", len(trial), int(trial[0]), int(trial[-1]))
    trial.tofile(prime_file)
    initial = folder/'initial'
    old = folder/'first'
    current = folder/'lines'
    compile_native('grid_parallel_sqprimitive', old)
    compile_native('grid_parallel_sqlines', current)
    run(['rtk','proxy',old,initial], check=True)
    assert verify(initial) == DIGEST
    run(['rtk','proxy',current,initial,prime_file,folder/'mask',str(end)], check=True)
    assert verify(folder/'mask2000000') == HOLDOUT
    if end == TRIAL:
        dense = folder/f'mask{end}'
        assert verify(dense) == DENSE_DIGEST
        return combine(dense, short_primes())


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertion checks')
    ctx.prec = 128
    ctx.threads = 1
    with TemporaryDirectory() as directory:
        replay(Path(directory), TRIAL)
