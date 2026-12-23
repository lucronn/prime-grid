"""Apply the 18 visualizer tracks and their neighbors to full-length candidates."""
from hashlib import sha256
from math import isqrt, lcm, prod
from time import process_time

from flint import arb, ctx, fmpz
import numpy as np

from grid_radial_walk import saved_step
from grid_reciprocal_ten import MOVES, read_pixels, tracks
from grid_reciprocal_wide import B, N, T, Y
from grid_strip_holdout import small_primes


def trial_primes(count):
    size = 100_000
    keep = np.ones(size, dtype=bool)
    for p in small_primes(isqrt(Y+size)):
        keep[(-Y-1) % p::p] = False
    primes = np.flatnonzero(keep)[:count]+Y+1
    assert len(primes) == count and all(fmpz(int(p)).is_prime() for p in primes)
    return primes


def positions():
    rows, flags, _ = read_pixels(tracks())
    labels = np.array([row for *_, row in rows])[:, None, :] + MOVES[:, None]
    flat = labels.ravel()
    assert np.unique(flat).size == len(flat) == 1980
    return flat, flags.ravel()


def parameters():
    q = saved_step()
    wheel = fmpz.primorial_ui(Y)*lcm(*range(1, T+1))
    base = q*wheel
    shift = N+24-base.bit_length()
    assert (q.bit_length(), T, Y, B) == (110852886, 5000, 150000000, 2**23)
    assert N*arb(2).log() > 100_000_000*arb(10).log()
    assert (N+25)*arb(2).log() < 100_000_008*arb(10).log()
    assert (wheel.bit_length(), base.bit_length(), shift) == (216394049, 327246934, 4945900)
    print("Bits of q, W0, base, then shift", q.bit_length(), wheel.bit_length(),
          base.bit_length(), shift)
    return base, shift


def strikes(pixels, base, shift, primes):
    """One residue per pixel and trial prime. A zero denominator gives no strike."""
    combined = prod(primes.tolist(), start=fmpz(1))
    inverse = pow(base % combined, -1, combined)
    negative = -pow(fmpz(2), shift, combined) % combined
    # Every modular product fits in signed 64 bits.
    assert int(primes[-1])**2 < 2**63 and primes[0] > T
    offsets = np.array([int(inverse % int(p)) for p in primes])
    targets = np.array([int(negative % int(p)) for p in primes])
    hits = []
    for start in range(0, len(primes), 32):
        section = slice(start, start+32)
        p = primes[section, None]
        values = (pixels + offsets[section, None]) % p
        # Compute (u + base^-1)^(-1) by Fermat in small blocks.
        powers = p-2
        result = np.ones_like(values)
        for bit in range(int(p[-1, 0]).bit_length()-1, -1, -1):
            result = result*result % p
            odd = ((powers[:, 0] >> bit) & 1).astype(bool)
            result[odd] = result[odd]*values[odd] % p[odd]
        d = result*targets[section, None] % p
        i, j = np.where((d > 0) & (d <= T))
        for row, col in zip(i, j, strict=True):
            hits.append((int(p[row, 0]), int(pixels[col]), int(d[row, col])))
    return hits


def check(pixels, flags, base, shift, primes, hits):
    """Check the other direction by iterating all d for sample primes."""
    span = base << shift
    assert span.bit_length() == N+24 and int(pixels.max()) < 2**29
    assert 2**shift > int(pixels.max())*T*(T-1)
    for trial in (primes[0], primes[-1], hits[0][0], hits[-1][0]):
        p = int(trial)
        inv = pow(int(base % p), -1, p)
        target = -pow(2, shift, p)
        wanted = {(target*pow(d, -1, p)-inv) % p: d for d in range(1, T+1)}
        found = [(p, u, wanted[u % p]) for u in pixels.tolist() if u % p in wanted]
        assert found == [hit for hit in hits if hit[0] == p]
    for p, u, d in (hits[0], hits[len(hits)//2], hits[-1]):
        n = span//d + base*u + 1
        assert n.bit_length() >= N+1 and n.bit_length() <= N+25
        assert n % p == 0
        print("Direct full-length division verified p, u, d, bits", p, u, d, n.bit_length())
    distinct = {(u, d) for _, u, d in hits}
    labels = dict(zip(pixels.tolist(), flags.tolist(), strict=True))
    prime_inputs = sum(labels[u] for u, _ in distinct)
    data = "".join(f"{p},{u},{d}\n" for p, u, d in hits).encode("ascii")
    digest = sha256(data).hexdigest()
    assert digest == "9ea944a11bad9093a62f9b3509455814a85820c7245d2e974b534c8286abdca8"
    assert (int(flags.sum()), len(hits), len(distinct), prime_inputs) == (316, 143, 143, 18)
    print("Prime pixels, tested primes, last prime", int(flags.sum()), len(primes), primes[-1])
    print("Strikes, distinct, from prime pixels, remaining",
          len(hits), len(distinct), prime_inputs, len(pixels)*T-len(distinct))
    print("Hit SHA-256", digest)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 120
    pixels, flags = positions()
    primes = trial_primes(2048)
    start = process_time()
    base, shift = parameters()
    ready = process_time()
    hits = strikes(pixels, base, shift, primes)
    done = process_time()
    check(pixels, flags, base, shift, primes, hits)
    print("CPU seconds to prepare, screen, check", ready-start, done-ready, process_time()-done)
