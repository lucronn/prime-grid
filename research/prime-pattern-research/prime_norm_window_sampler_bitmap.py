"""Direct 15-bit XOR with repeated positive events and a carry-aware reference."""

from array import array
from collections import Counter
from ctypes import CDLL, c_int, c_size_t
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
from time import perf_counter

import numpy as np
from flint import fmpz

from prime_norm_window_sampler_fft import small_weights
from prime_norm_window_sampler_implicit import product
from prime_norm_window_sampler_log import counts
from prime_norm_window_sampler_panels import progression
from prime_norm_window_sampler_word import line
from prime_norm_window_turns import proof

WIDTH = 2**15-1


def native(folder):
    source = Path(__file__).with_suffix('.c')
    library = str(Path(folder)/'panel.dylib')
    run(['rtk', 'proxy', 'clang', '-O3', '-std=c11', '-Wall', '-Wextra',
         '-Werror', '-dynamiclib', str(source), '-o', library], check=True)
    update = CDLL(library).panel_xor
    update.argtypes = (np.ctypeslib.ndpointer(np.uint16, ndim=1, flags='C_CONTIGUOUS'),
                       c_size_t, np.ctypeslib.ndpointer(np.uint64, shape=(512,)))
    update.restype = c_int
    return update


def read_panel(update, stream, expected):
    seen = np.empty(512, dtype=np.uint64)
    start = perf_counter()
    answer = update(stream, len(stream), seen)
    elapsed = perf_counter()-start
    occupied = np.unpackbits(seen.astype('<u8').view(np.uint8), bitorder='little')
    assert not occupied[0] and np.array_equal(occupied[1:] == 0, expected)
    direct = int(np.bitwise_xor.reduce(np.flatnonzero(expected)+1, initial=0))
    assert answer == direct
    return answer, elapsed


def miniature(update, depth, bits):
    cutoff = 2**bits
    step, sites = progression(depth, 1, WIDTH)
    assert sites[0] > cutoff
    # Time the existing explicit all-index expansion, including empty periods.
    start = perf_counter()
    terms = line(sites[0], step, [0, 0]+[1]*(cutoff-1), Counter())
    addresses = array('H')
    for _, first, period, _ in terms:
        addresses.extend(range(first+1, WIDTH+1, period))
    stream = np.frombuffer(addresses, dtype=np.uint16)
    prepare = perf_counter()-start

    # Independent ordinary sieve through primes only. Preserve every stage.
    _, phi = small_weights(cutoff)
    live = np.ones(WIDTH, dtype=bool)
    frontier = []
    prior = 1
    for limit in (16, 256, cutoff):
        for p in range(prior+1, limit+1):
            if phi[p] == p-1 and step % p:
                first = -sites[0]*pow(step, -1, p) % p
                live[first::p] = False
        prior = limit
        frontier.append(int(live.sum()))
    answer, elapsed = read_panel(update, stream, live)
    assert read_panel(update, np.repeat(stream[::-1], 2), live)[0] == answer
    if answer:
        candidate = sites[answer-1]
        assert proof(candidate, depth) == bool(fmpz(candidate).is_prime())

    # Rebuild the signed fifth-degree coefficients and explicitly count wraps.
    start = perf_counter()
    weight = counts(cutoff, step)
    support = [0]*(cutoff+1)
    for d, *_ in terms:
        support[d] = 1
    pairs = product(support, support, 3600)
    sums = np.zeros(WIDTH, dtype=np.int64)
    for d, first, period, _ in terms:
        lower = (60-30*pairs[d]) % 3600
        upper = (weight[d]-lower) % 3600
        sums[first::period] += lower+upper
    wraps = int((sums//3600).sum())
    assert wraps > 0
    weighted = sums % 3600 == 0
    cost = perf_counter()-start
    assert np.all(weighted[live])
    direct = int(np.count_nonzero(live != weighted))
    # Naively XORing every event is incorrect at slots with repeated hits.
    raw = int(np.bitwise_xor.reduce(stream, initial=0))
    assert raw != answer
    print('depth, cutoff, active periods, hits, frontier, XOR, raw XOR, wraps, disagreements',
          depth, cutoff, len(terms), len(stream), frontier, answer, raw, wraps, direct)
    print('explicit preparation, native OR, coefficient replay ms',
          *(round(1000*t, 4) for t in (prepare, elapsed, cost)))


def stress(update):
    rng = np.random.default_rng(233)
    valid = np.ones(WIDTH, dtype=bool)
    assert read_panel(update, np.zeros(0, dtype=np.uint16), valid)[0] == 0
    seen = np.zeros(512, dtype=np.uint64)
    for invalid in (0, WIDTH+1, 65535):
        assert update(np.array([invalid], dtype=np.uint16), 1, seen) == -1
    n = 1 << 20
    for population in (1, 32766, 32767):
        addresses = rng.integers(1, population+1, n, dtype=np.uint16)
        addresses[:population] = np.arange(1, population+1, dtype=np.uint16)
        targets = np.arange(WIDTH) >= population
        samples = [read_panel(update, addresses, targets)[1] for _ in range(5)]
        print('distinct, minimum/median/maximum million updates/s', population,
              *(round(n/t/1e6, 2) for t in sorted(samples, reverse=True)[::2]))


if __name__ == '__main__':
    with TemporaryDirectory() as folder:
        update = native(folder)
        for depth, bits in ((8, 12), (9, 14), (10, 16)):
            miniature(update, depth, bits)
        stress(update)
