"""Sieve all 8,847,360 primorial Proth labels at primes between 2^20 and 2^21."""

from hashlib import sha256
from math import isqrt, prod
from pathlib import Path
from resource import RUSAGE_CHILDREN, getrusage
from subprocess import run
from tempfile import TemporaryDirectory
from time import process_time

from flint import fmpz
import numpy as np

from principal_factorial_bases import (
    COUNT, FACTORS, FACTOR_FLAG, M, T, W, bases_above_cutoff, divisor, divisor_list, select,
)


def cpu():
    children = getrusage(RUSAGE_CHILDREN)
    return process_time()+children.ru_utime+children.ru_stime


def primes():
    bound = 2*T
    flags = bytearray([1])*(bound+1)
    flags[:2] = bytes(2)
    for q in range(2, isqrt(bound)+1):
        if flags[q]:
            flags[q*q::q] = bytes(len(flags[q*q::q]))
    primes = np.flatnonzero(np.frombuffer(flags, dtype=np.uint8))
    small = primes[(primes > 2) & (primes <= T)]
    trial = primes[primes > T]
    assert len(small) == 82024 and len(trial) == 73586
    return small, trial


def remainder_tree(primes, primorial, include_power=False):
    """Reduce one shared value at all leaves, expanding the tree in reverse."""
    level = [fmpz(int(q)) for q in primes]
    levels = []
    while len(level) > 1:
        if len(level) % 2:
            level.append(fmpz(1))
        levels.append(level)
        level = [a*b for a, b in zip(level[::2], level[1::2])]
    modulus = level[0]
    root = primorial % modulus
    if include_power:
        root = root*pow(fmpz(2), M, modulus) % modulus
    values = [root]
    while levels:
        level = levels.pop()
        values = [values[i//2] % q for i, q in enumerate(level)]
    return np.array([int(x) for x in values[:len(primes)]], dtype=np.int64)


def match(executable, trial):
    low = divisor_list(FACTORS[:6])
    high = divisor_list(FACTORS[6:])
    assert len(low) == 2160 and len(high) == 4096
    assert len(low)*len(high) == COUNT and int(low[-1])*int(high[-1]) == W
    assert int(low[-1])*2*T < 2**64
    assert np.all(high*high[::-1] == high[-1])

    odd = fmpz.primorial_ui(T)//2
    residues = remainder_tree(trial, odd)
    powers = np.array([pow(2, M, int(q)) for q in trial], dtype=np.int64)
    coefficient = -((high[-1] % trial)*powers % trial)*residues % trial
    rows = np.column_stack((trial, coefficient)).astype(np.uint32)
    packet = low.tobytes()+high.tobytes()+rows.tobytes()
    result = run([executable], input=packet, capture_output=True, check=True)
    return np.frombuffer(result.stdout, dtype=np.uint32).reshape(-1, 2)


def dense_count(executable, order, coefficients):
    """Count the full intersection by dense multiplicities of -1/(B*high)."""
    width = prod(e+1 for _, e in FACTORS[:7])
    assert width == 4320 and width*2048 == COUNT
    assert len(FACTORS[7:]) == 11 and all(e == 1 for _, e in FACTORS[7:])
    low = np.array([divisor(i) for i in range(width)], dtype=np.uint64)
    high_primes = np.array([q for q, _ in FACTORS[7:]], dtype=np.uint32)
    rows = np.column_stack((order, coefficients)).astype(np.uint32)
    packet = low.tobytes()+high_primes.tobytes()+rows.tobytes()
    result = run([executable, "count"], input=packet, capture_output=True, check=True)
    return int(result.stdout)


def verify(executable, hits, small, trial):
    """Recompute B using different prime groups and directly check each match."""
    checked = [q for q in range(T+1, 2*T, 2) if fmpz(q).is_prime()]
    assert np.array_equal(checked, trial)
    odd = prod(fmpz(prod(map(int, small[i:i+512]))) for i in range(0, len(small), 512))
    assert odd == fmpz.primorial_ui(T)//2
    order = np.concatenate((trial[1::2], trial[::2]))
    values = remainder_tree(order, odd, include_power=True)
    coefficients = np.zeros(2*T, dtype=np.int64)
    coefficients[order] = values

    # Decode h as 17,280 by 512 instead of the native search's 2,160 by 4,096.
    width = 17280
    low = np.array([divisor(i) for i in range(width)], dtype=np.int64)
    high = np.array([divisor(i) for i in range(0, COUNT, width)], dtype=np.int64)
    q = hits[:, 0]
    labels = hits[:, 1]
    assert np.all((T < q) & (q < 2*T)) and np.all(labels < COUNT)
    assert np.all(q[1:] >= q[:-1])
    h = (low[labels % width] % q)*(high[labels//width] % q) % q
    assert np.all((1+coefficients[q]*h) % q == 0)
    keys = q.astype(np.int64)*COUNT+labels
    assert np.unique(keys).size == len(hits)

    bases = bases_above_cutoff()
    codes = select(bases)
    zero = np.flatnonzero(codes & FACTOR_FLAG)
    assert len(zero) == 22
    expected = np.array(bases)[(codes[zero] & 127)-1]*COUNT+zero
    assert np.isin(expected, keys).all()
    began_count = cpu()
    count = dense_count(executable, order, values)
    elapsed_count = cpu()-began_count
    assert count == len(hits) == 431890
    print("dense independent count", count)
    return len(zero), elapsed_count


def summarize(hits):
    labels, multiplicities = np.unique(hits[:, 1], return_counts=True)
    keep = np.ones(COUNT, dtype=np.uint8)
    keep[labels] = 0
    assert int(keep.sum()) == COUNT-len(labels)
    histogram = np.bincount(multiplicities)[1:].tolist()
    assert histogram == [411115, 10127, 167, 5]
    digest = sha256(keep).hexdigest()
    assert digest == "5f5f5a9db75855606758278670357ac9e0de3e8d26bc3bab16db4c8933e273c5"
    print("pairs / excluded / remaining", len(hits), len(labels), int(keep.sum()))
    print("multiplicities 1 onwards", histogram)
    print("SHA256 uint8 keep", digest)
    print("SHA256 little-bit packed keep", sha256(np.packbits(keep, bitorder="little")).hexdigest())
    print("SHA256 uint32 LE excluded", sha256(labels.astype("<u4")).hexdigest())
    return keep


def main():
    started = cpu()
    with TemporaryDirectory() as directory:
        executable = Path(directory)/"screen"
        run(["c++", "-O3", "-std=c++17", Path(__file__).with_suffix(".cpp"),
             "-o", executable], check=True)
        built = cpu()
        small, trial = primes()
        hits = match(executable, trial)
        computed = cpu()
        checked, elapsed_count = verify(executable, hits, small, trial)
    print("trial primes / Jacobi zeros confirmed", len(trial), checked)
    summarize(hits)
    print("compile / sieve / check and digest / dense count CPU seconds",
          round(built-started, 4), round(computed-built, 4),
          round(cpu()-computed-elapsed_count, 4), round(elapsed_count, 4))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for verification")
    main()
