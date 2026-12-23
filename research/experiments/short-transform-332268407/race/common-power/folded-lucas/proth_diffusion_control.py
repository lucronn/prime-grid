"""Compare the four-state walk with an ordinary Lucas p+1 calculation."""

from math import gcd, prod
from statistics import median
from time import process_time

from flint import arb, ctx, fmpz

from proth_diffusion_walk import E, EXPONENT, HITS, projection, skew
from proth_eta_shift_extract import shift_mask


ODD_STAGES = (3, 3, 3, 5, 5, 7, 7, 11, 13, 17, 19, 23, 29, 31, 31, 37,
              41, 43, 47, 53, 59, 61, 10_715_897)
STAGE_BITS = tuple(bin(p)[3:-1] for p in ODD_STAGES)
assert (prod(ODD_STAGES) << 26) == E


def williams(n):
    """Compute V_E(8/5,1)-2 by composing odd-index maps and 26 doublings."""
    trace = 8 * pow(5, -1, n) % n
    for bits in STAGE_BITS:
        # Adjacent traces V_j, V_(j+1) for the current base trace.
        left, right = trace, (trace * trace - 2) % n
        for bit in bits:
            middle = (left * right - trace) % n
            if bit == "0":
                left, right = (left * left - 2) % n, middle
            else:
                left, right = middle, (right * right - 2) % n
        trace = (left * right - trace) % n
    for _ in range(26):
        trace = (trace * trace - 2) % n
    return (trace - 2) % n


def check_identity(n):
    delta = williams(n)
    s = skew(n)
    assert (pow(10, E, n) * delta + 4 * s * s) % n == 0
    assert gcd(n, delta) == gcd(n, s * s)


def verify_projection():
    mask = shift_mask()
    rows = projection()[-1]
    inert = {(t, q) for t, q in rows if q % 4 == 3}
    lucas = {(t, q) for t, q in rows if williams(q) == 0}
    walk = {(t, q) for t, q in rows if skew(q) == 0}
    assert inert <= lucas == walk
    eligible = {(t, q) for t, q in rows if mask[t // 8] >> (t % 8) & 1}
    assert eligible == set(HITS) and eligible <= inert
    for t, q in eligible:
        # Evaluate the binary digits of the exponent in the reverse order
        # to the search. Keep enough precision to check multiplicity.
        modulus = q * q
        residual = 2 + 3 * t
        power = 2
        exponent = EXPONENT
        while exponent:
            if exponent & 1:
                residual = residual * power % modulus
            power = power * power % modulus
            exponent //= 2
        assert gcd(residual + 1, modulus) == q
        check_identity(modulus)
    print("Raw pairs, inert, Williams zeros, walk zeros, eligible", len(rows),
          len(inert), len(lucas), len(walk), len(eligible))


def compare(inputs):
    samples = {skew: [], williams: []}
    results = {}
    for turn in range(6):
        order = (skew, williams) if turn % 2 == 0 else (williams, skew)
        for method in order:
            start = process_time()
            hits = [gcd(method(n), n) for n in inputs]
            samples[method].append(1000 * (process_time() - start))
            if turn:
                assert results[method] == hits
            results[method] = hits
    assert results[williams] == [gcd(n, g * g) for n, g in zip(inputs, results[skew])]
    counts = [sum(1 < g < n for n, g in zip(inputs, results[method]))
              for method in (skew, williams)]
    mismatched = sum(a != b for a, b in zip(results[skew], results[williams]))
    walk_ms = round(median(samples[skew]), 3)
    williams_ms = round(median(samples[williams]), 3)
    return len(inputs), *counts, mismatched, walk_ms, williams_ms


@ctx.workprec(112)
def shared_walk_bounds():
    """Bound the benefit of combined trial factors under the local model."""
    cutoff = arb(2) ** 34
    for h, ceiling in ((E.bit_length(), "7.494"), (1024, "38.339"), (3_155_000, "110000")):
        # Up to 2^64 signed counts, each from fewer than 2^h steps
        # with total outgoing weight at most 2^64 at each vertex.
        z_bits = h + 76
        tail = 1 / (arb(63) * z_bits)
        error = 4 / cutoff.log() + 2 / (cutoff - 1) + tail
        gain = arb(z_bits) / 34 * error.exp()
        assert gain < arb(ceiling)
        print("Step count bits, upper bound on modeled multiplier", h, gain)


if __name__ == "__main__":
    ctx.threads = 1
    startup = process_time()
    for value in range(3, 2000, 2):
        if value % 5:
            check_identity(value)
    verify_projection()
    wheel = int(fmpz.primorial_ui(1024))
    print("Powers, cases, walk proper, Williams proper, unequal GCDs, median CPU ms per batch")
    for powers, limit in (((31, 61, 127, 251), 256), ((257,), 512), ((521,), 512),
                          ((1031,), 512)):
        batch = []
        for m in powers:
            for t in range(limit):
                n = 1 + ((2 + 3 * t) << m)
                if gcd(n, wheel) == 1:
                    batch.append(n)
        print(powers, *compare(batch), flush=True)
    print("Walk, Williams modular products", 2 * E.bit_length(),
          26 + sum(2 + 2 * len(bits) for bits in STAGE_BITS))
    shared_walk_bounds()
    print("Total CPU seconds", round(process_time() - startup, 3))
