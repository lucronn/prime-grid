"""Sieve the paired-grid prefix, assign cubic witnesses and check split Lucas tests."""
from hashlib import sha256
from math import prod
from statistics import median
from time import process_time

from flint import arb, ctx, fmpz
import numpy as np

from grid_parallel_sqchain import cubic_pair, trace
from grid_parallel_sqjointgoldhold import CUTOFF, EXPONENT, OFFSET, POWER, screen
from grid_parallel_sqjointgoldstep import ODD_BLOCK_128
from grid_record_ternary_witness import NORMS, binary, expected, noncube, primary, witness
from grid_strip_holdout import small_primes

COUNT = 1 << 22
SPLIT = tuple(p for p in small_primes(199) if p % 3 == 1)


def strike(flags, low, high, verify=False):
    for p in small_primes(high):
        if p <= low:
            continue
        start = pow(3, -POWER, p)*pow(4, -1, p)+3*pow(2, OFFSET, p)+1
        root = (-start*pow(2, -1, p)) % p
        if verify:
            # Substitute directly using a separate modular arithmetic backend.
            assert (1+4*pow(fmpz(3), POWER, p)*(3*pow(fmpz(2), OFFSET, p)+1+2*root)) % p == 0
        flags[root::p] = 0


def screened_indices(verbose=False):
    """Return ascending indices clear of all primes up to the maximum index gap."""
    flags = np.ones(COUNT, dtype=np.uint8)
    strike(flags, 3, CUTOFF)
    if verbose:
        original, _ = screen()
        assert np.array_equal(flags, original)
        cover(np.flatnonzero(flags))
    strike(flags, CUTOFF, COUNT-1, verify=verbose)
    if verbose:
        digest = sha256(flags).hexdigest()
        assert digest == "4d2d57a8b5900fa56cb2a9f070230612c16985d7b604b187faa6781590411431"
        low = pow(3, POWER, 256)
        addresses = [(-(1+low*(1+2*i))//2) % 128 for i in range(128)]
        pattern = np.array([(ODD_BLOCK_128 >> t) & 1 for t in addresses], bool)
        highlighted = flags.reshape(-1, 128).sum(axis=0)[pattern].sum()
        print("Survivors, highlighted, expectation, flag hash",
              int(flags.sum()), int(highlighted), int(flags.sum())*63/128, digest)
    return np.flatnonzero(flags)


def cover(indices):
    """Select the first auxiliary norm at which each target is a nonzero noncube."""
    waiting = np.asarray(indices)
    counts = []
    for p in SPLIT:
        primary(p)
        cubes = {pow(x, 3, p) for x in range(p)}
        residue = np.arange(p)
        labels = (1+4*pow(3, POWER, p)*(3*pow(2, OFFSET, p)+1+2*residue)) % p
        missed = np.array([int(x) in cubes for x in labels])
        assert all(keep == noncube(int(x), p) for x, keep in zip(labels, ~missed))
        waiting = waiting[missed[waiting % p]]
        counts.append((p, len(waiting)))
        if len(waiting) == 0:
            break
    assert len(waiting) == 0
    print("Indices, (norm, still waiting)", len(indices), counts)


def seed(n, p):
    return primary(p)[2]*pow(fmpz(p), -1, n) % n


def checkpoints(t, a, offset, n):
    """First the shared 3-power, then the 3·2^offset branch."""
    short = (t*t-2) % n
    for _ in range(a-1):
        short = short*((short*short-3) % n) % n
    long = short*((short*short-3) % n) % n
    for _ in range(offset):
        long = (long*long-2) % n
    return short, long


def split_test(n, p, a, offset, i):
    """Return the test residue, zero iff prime under the stated size and seed conditions."""
    short, long = checkpoints(seed(n, p), a, offset, n)
    y = trace(short, 1+2*i, n)
    sign = 1 if expected(n, p) == n-1 else -1
    return cubic_pair(long, sign*y, n)


def batch(rows, a, offset):
    """One checkpoint pair on a product, then read each independent short branch."""
    modulus = prod(n for i, n, p in rows)
    t = fmpz(0)
    for i, n, p in rows:
        other = modulus//n
        t += other*(seed(n, p)*pow(other, -1, n) % n)
    short, long = checkpoints(t % modulus, a, offset, modulus)
    hits = []
    for i, n, p in rows:
        y = trace(short % n, 1+2*i, n)
        sign = 1 if expected(n, p) == n-1 else -1
        if cubic_pair(long % n, sign*y, n) == 0:
            hits.append(i)
    return hits


def scaled_rows(a, offset, length, norms=SPLIT):
    power = 3**a
    for i in range(length):
        u = (3 << offset)+1+2*i
        n = fmpz(1+4*power*u)
        assert n < power**2
        p = next(p for p in norms if noncube(n, p))
        yield i, n, p


def controls():
    cases = primes = retries = batches = 0
    for a in range(5, 19):
        offset = (3**a).bit_length()-6
        length = min(384, 1 << (offset-1))
        rows = list(scaled_rows(a, offset, length))
        for i, n, p in rows:
            test = split_test(n, p, a, offset, i)
            other_index = 2*3**(a-1)*((3 << offset)-1-2*i)
            other = trace(seed(n, p), other_index, n)
            endpoint = expected(n, p)
            direct = binary(n, p)
            assert test == (direct-endpoint)*(other-endpoint) % n
            prime = bool(n.is_prime())
            assert (test == 0) == prime == (direct == endpoint)
            cases += 1
            primes += prime
            retries += prime and pow(fmpz(2), (n-1)//3, n) == 1
        # Distinct labels in a block of 16 can share only primes below 16.
        for first in range(0, length, 16):
            block = [row for row in rows[first:first+16] if row[1].gcd(5*7*11*13) == 1]
            if block:
                assert batch(block, a, offset) == [i for i, n, p in block if n.is_prime()]
                batches += 1
    print("Scaled labels, primes, inconclusive base 2, CRT batches", cases, primes, retries, batches)


def timings():
    for a in (128, 512):
        offset = (3**a).bit_length()-6
        rows = list(scaled_rows(a, offset, 3, NORMS))
        times = [[], [], []]
        for round_index in range(6):
            for order in range(3):
                mode = (order+round_index) % 3
                start = process_time()
                if mode == 0:
                    result = [binary(n, p, a) == expected(n, p) for i, n, p in rows]
                elif mode == 1:
                    result = [witness(n, a, p) == expected(n, p) for i, n, p in rows]
                else:
                    result = [split_test(n, p, a, offset, i) == 0 for i, n, p in rows]
                times[mode].append(1000*(process_time()-start))
                assert result == [bool(n.is_prime()) for i, n, p in rows]
        print("Bits, three labels median CPU ms (binary, radix 5, split)",
              rows[0][1].bit_length(), *(round(median(t), 3) for t in times))


def budget(count):
    prefix_digits = (arb(6).log()+OFFSET*arb(2).log())/arb(5).log()
    digits = int(prefix_digits.ceil().unique_fmpz())
    assert (arb(6)+arb(4*COUNT)/arb(2)**OFFSET).log()+OFFSET*arb(2).log() < digits*arb(5).log()
    binary_cost = 1+2*(OFFSET+2)+2*(POWER-1)
    radix_cost = 4*(digits-1)+2*(POWER-1)
    split_cost = 1+2*POWER+OFFSET+1+2*22+2
    print("Full products (binary, radix 5, split)", binary_cost, radix_cost, split_cost)
    low = POWER*arb(3).log()/arb(2).log()+OFFSET+2
    bits = int(low.ceil().unique_fmpz())
    assert low+(1+arb(2*COUNT)/arb(2)**OFFSET).log()/arb(2).log() < bits
    print("Base-two exponent bits", bits)
    print("Product residue bytes at least", (count*(EXPONENT-1)+7)//8)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 128
    start = process_time()
    survivors = screened_indices(True)
    cover(survivors)
    budget(len(survivors))
    controls()
    timings()
    print("CPU seconds", round(process_time()-start, 3))
