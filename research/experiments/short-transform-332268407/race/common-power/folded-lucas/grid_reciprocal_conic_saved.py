"""Bound the log coordinate count for the saved first row without expanding the labels."""
from time import process_time

from flint import arb, ctx
import numpy as np

from grid_radial_walk import saved_step
from grid_reciprocal_conic_bounds import chi
from grid_reciprocal_flat import LEAVES, N
from grid_reciprocal_strip_sieve import digest, parameters
from principal_factorial_screen import remainder_tree


CUTOFF = 1_250_000
TICKET = 169_849_032


def head_log(primes, values, coefficient):
    """Log of product of 2*C_p/p, taking the full character at every small prime."""
    total = arb(0)
    for i in range(0, len(primes), 512):
        numerator = denominator = 1
        for p, value in zip(primes[i:i+512], values[i:i+512], strict=True):
            p = int(p)
            numerator *= p-chi(-coefficient, p)+1+chi(int(value), p)
            denominator *= p
        total += (arb(numerator)/denominator).log()
    return total


def tail_log(primes, coefficient):
    """Bracket each unknown character by ±1. Round 1/p down on a 52-bit grid."""
    scale = 1 << 52
    totals = [0]*8
    for i in range(0, len(primes), 65536):
        p = primes[i:i+65536].astype(np.int64)
        digits = scale//p
        for residue in (1, 3, 5, 7):
            totals[residue] += int(digits[p%8 == residue].sum())
    # Character of -c for c = 4, 2, -2 depends only on p modulo eight.
    signs = {r: chi(-coefficient, sample) for r, sample in ((1, 17), (3, 3), (5, 5), (7, 7))}
    assert all(chi(-coefficient, int(p)) == signs[int(p)%8] for p in primes[:128])
    midpoint = sum(totals[r]*(1-signs[r]) for r in signs)
    uncertainty = sum(totals)
    correction = arb(3*len(primes))/scale
    lower = arb(midpoint-uncertainty)/scale-correction-arb(5)/CUTOFF
    upper = arb(midpoint+uncertainty)/scale+correction
    return lower, upper


def run():
    primes, forbidden, slopes, draws = parameters()
    assert digest(forbidden) == "97662230c2938c26f7678c5a06cf7b491c5194cadc056cbc30e9693a395984fb"
    assert digest(slopes) == "56741346d4a8b046fced4edb8833f3f956570537e86a9e553c7e62187ea49bd3"
    assert TICKET in draws and primes[0] == 2
    for i in range(0, len(primes), 65536):
        assert not np.any(TICKET % primes[i:i+65536] == forbidden[i:i+65536])
    split = int(np.searchsorted(primes, CUTOFF, side="right"))
    head = primes[1:split].astype(np.int64)
    q = saved_step()
    q_mod = remainder_tree(head, q).astype(np.int64)
    values = q_mod*slopes[1:split] % head
    values = values*(TICKET-forbidden[1:split].astype(np.int64)) % head
    assert np.all(values > 0)
    count = len(primes)-1+LEAVES
    assert count == 8_843_347
    length_bits = N//2-3
    assert length_bits == 166_096_402
    print("Exact small characters, remaining wheel primes", len(head), len(primes)-split)
    for c in (4, 2, -2):
        small = head_log(head, values, c)
        low, high = tail_log(primes[split:], c)
        # The q-factor correction and the count discrepancy cost < 2^-480 in log.
        two = arb(2)
        left = length_bits-count+(small+low-two**-480)/two.log()
        right = length_bits-count+(small+high+two**-480)/two.log()
        assert right-left < 1
        print("c, lower and upper log2 count", c, left, right)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 128
    start = process_time()
    run()
    print("CPU seconds", process_time()-start)
