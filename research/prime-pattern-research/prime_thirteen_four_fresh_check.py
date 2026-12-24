"""Independent residue, top-tenth and Pocklington checks for the fresh power-four panel."""

from pathlib import Path

import numpy as np

from gfn_family_four_yield_check import certify, inventory, prime


def allowed(q, n):
    """Construct every forbidden residue from a primitive (8n)-th root."""
    for a in range(2, q):
        root = pow(a, (q-1)//(8*n), q)
        if pow(root, 4*n, q) == q-1:
            break
    else:
        raise ArithmeticError(f"No root of order {8*n} modulo {q}")

    # t has order eight, so (t + 1/t)^2 = 2. The target is (sqrt(2) z)^(4n) + 1.
    t = pow(root, n, q)
    sqrt_two = (t + pow(t, -1, q)) % q
    assert sqrt_two**2 % q == 2
    z = root*pow(sqrt_two, -1, q) % q
    step = root**2 % q
    keep = np.ones(q, dtype=bool)
    for _ in range(4*n):
        assert keep[z] and pow(4*z**4, n, q) == q-1
        keep[z] = False
        z = z*step % q
    return keep


def survivors(rows, n, bits):
    # At a prime divisor, 4z^4 is a square of order 2n, hence q = 1 mod 4n.
    # This makes 2 a square, so 4z^4 is a fourth power and q = 1 mod 8n.
    for power in range((8*n).bit_length()-1, bits):
        keep = np.ones(len(rows), dtype=bool)
        for q in range((1 << power)+1, 1 << (power+1), 8*n):
            if prime(q):
                keep &= allowed(q, n)[rows % q]
        rows = rows[keep]
    return rows


def verify_panel(path: Path, z: np.ndarray, chosen: np.ndarray, keys: np.ndarray, kind: np.ndarray):
    """Check the screened products, then the quota and ranking given the scores."""
    if not __debug__:
        raise RuntimeError("Enable independent panel checks")
    source = np.asarray(inventory(path))
    eligible = np.ones(len(source), dtype=bool)
    eligible[::8] = False
    four = survivors(source[eligible], 4, 16)
    both = survivors(four, 2, 14)
    fresh = np.ones(len(four), dtype=bool)
    fresh[four.searchsorted(both)] = False
    assert np.array_equal(four[fresh], z)

    assert z.ndim == 1 and chosen.shape == keys.shape == kind.shape == z.shape
    assert chosen.dtype == np.bool_ and np.issubdtype(keys.dtype, np.signedinteger)
    assert np.isin(kind, [0, 1, 2]).all()
    # z and z-1 differ at the lowest set bit and all bits below it.
    valuation = np.bitwise_count(z ^ (z-1))-1
    height = z >> 30
    positions = np.lexsort((kind, valuation, height))
    changes = np.zeros(len(z)-1, dtype=bool)
    for coordinate in (height, valuation, kind):
        values = coordinate[positions]
        changes |= values[1:] != values[:-1]
    cuts = np.flatnonzero(changes)+1
    rng = np.random.Generator(np.random.PCG64(20261225017))
    for block in np.split(positions, cuts):
        rng.shuffle(block)

    # Stable global sorting within the shuffled strata preserves tie priorities.
    sizes = np.diff(np.r_[0, cuts, len(z)])
    groups = np.repeat(np.arange(len(sizes)), sizes)
    order = positions[np.lexsort((keys[positions], groups))]
    rank = np.arange(len(z))-np.r_[0, cuts][groups]
    assert np.array_equal(chosen[order], rank < sizes[groups]//10)
    print("Independent survivors, strata, slots", len(z), len(sizes), chosen.sum(), flush=True)


def prove(z):
    """Certify the ordered candidates independently, propagating unresolved witnesses."""
    positives = []
    for start in range(0, len(z), 250_000):
        block = memoryview(z[start:start+250_000])
        positives.extend(value for value in block if certify(value, 4))
        print("Pocklington rows, positives", start+len(block), len(positives), flush=True)
    return np.asarray(positives, dtype="<u8")
