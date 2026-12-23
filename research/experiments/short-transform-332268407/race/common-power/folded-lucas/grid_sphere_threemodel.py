"""Conditional yield and decoder for the 3-power prime search."""

from math import isqrt
from time import process_time

from flint import arb, ctx, fmpz

from grid_sphere_three import fold, sweep
from grid_sphere_threeproof import COUNT, GAP, lift
from proth_diffusion_filter import PROOF, SETUP, YEAR


def model():
    """Bounds cover rounding and truncation of the assumed intensities only."""

    def chi(n):
        if n % 2 == 0 or n % 5 == 0:
            return 0
        return int(fmpz(10).jacobi(n))

    value = (
        -sum(chi(i) * (2 * (arb.pi() * i / 40).sin()).log() for i in range(1, 40))
        / arb(40).sqrt()
    )
    limit = 1 << 16
    prime = bytearray([1]) * (limit + 1)
    for j in range(2, isqrt(limit) + 1):
        if prime[j]:
            prime[j * j :: j] = bytes((limit - j * j) // j + 1)
    local = arb(9) / (2 * value)
    raw = arb(1)
    for p in range(7, limit + 1, 2):
        if prime[p]:
            c = chi(p)
            local *= 1 - arb(c) / ((p - 1) * (p - c))
            if c == 1:
                raw *= 1 + arb(2) / ((p - 2) * (p + 1))
    tail = arb(4) / (limit - 2)
    assert COUNT % 3 == 0
    low = local * (-tail).exp() * COUNT / (100000029 * arb(10).log())
    high = local * tail.exp() * COUNT / (100000020 * arb(10).log())
    false = high * (raw * tail.exp() - 1)
    assert arb("1.19018") < low < high < arb("1.19034")
    print(
        "L-value, truncated local factors, model means, charge",
        value,
        local,
        raw,
        low,
        high,
        false,
    )
    success = 1 - ((1 + (-2 * low / 3).exp()) / 2) ** 3 - false
    assert success > arb(".589708")
    probes = 3 + 2 * GAP
    print("Model selection, maximum probes", success, probes)
    print(
        "Seconds per answer for 3x and 4x proofs",
        [(YEAR - SETUP - 2 * PROOF * cost) // probes for cost in (3, 4)],
    )


def select(root, modulus, levels, lookup):
    """Three initial groups, then two queries per level using the known odd parent."""
    if levels < 1 or not 0 < root < modulus or root % 3 == 0:
        raise ValueError("Provide a nonzero unit class and at least one refinement")
    for level in range(levels):
        children = [fold(root + j * modulus, 3 * modulus) for j in range(3)]
        modulus *= 3
        for i, child in enumerate(children):
            if (level > 0 and i == 2) or lookup(modulus, child):
                root = child
                break
        else:
            return None
    return root if root % 2 else modulus - root


def controls():
    total = proposed = prime = reads = 0
    for k in range(4, 12):
        _, labels, _ = sweep(k)
        m = 5 * 9**k
        # Direct calls at the final modulus agree with all positive t because
        # sqrt(m/2) < 3^(k+1). Build parity lookups independently at every level.
        tables = {}
        for depth in range(2, k + 2):
            q = 3**depth
            odd = set()
            for t in labels.tolist():
                key = fold(t, q)
                odd.symmetric_difference_update((key,))
            tables[q] = odd
        for depth in range(1, k + 1):
            r, q = map(int, lift(depth))
            occupied = {fold(label, q) for label in tables[3 * q]}
            for root in range(1, q // 2 + 1):
                if root % 3 == 0:
                    continue
                calls = []

                def lookup(modulus, residue, tables=tables, calls=calls):
                    calls.append(residue)
                    return residue in tables[modulus]

                found = select(root, q, k + 1 - depth, lookup)
                assert len(calls) <= 3 + 2 * (k - depth)
                if found is None:
                    assert root not in occupied
                else:
                    assert (
                        fold(found, 3 ** (k + 1)) in tables[3 ** (k + 1)]
                        and fold(found, q) == root
                    )
                    n = m - 2 * found**2
                    assert n > 0 and n % 8 == 3
                    if root == fold(r, q):
                        assert n % q == 1
                    proposed += 1
                    prime += int(fmpz(n).is_prime())
                total += 1
                reads += len(calls)
    print("Reduced searches, replies, proposed, primes", total, reads, proposed, prime)


if __name__ == "__main__":
    ctx.prec = 128
    ctx.threads = 1
    started = process_time()
    model()
    controls()
    print("Total CPU", process_time() - started)
