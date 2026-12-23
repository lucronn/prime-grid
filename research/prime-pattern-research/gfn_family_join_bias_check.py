"""Rebuild the two shared inverse-root planes and check four exact decoding biases."""

from collections import Counter
from math import isqrt


R = 1 << 32
ORDER = 1 << 19


def fields():
    """Independently generate the parity grid's eligible field moduli."""
    return [q for q in range(810_024_961, 1_103_626_242, ORDER)
            if all(q % d for d in range(3, isqrt(q) + 1, 2))]


def primitive_root(q):
    """Use the first order-2^19 root selected by the transform initializer."""
    assert (q - 1) % ORDER == 0
    for candidate in range(2, q):
        root = pow(candidate, (q - 1) // ORDER, q)
        if pow(root, ORDER // 2, q) == q - 1:
            return root
    raise ValueError(f"No root of the required order for {q}")


def plane(base):
    """Map both orientations to the stored roots and prove the visit counts."""
    span = 8 * base
    uses = Counter()
    for i in range(base):
        j = base - 1 - i
        # Depth-three inverse positions 1, 2, 5, 6 use the two common
        # twin components at the direct and reflected row indices.
        uses.update((8*i + 1, 8*j + 5, 8*i + 5, 8*j + 1))
    assert set(uses) == set(range(1, span, 4)) and set(uses.values()) == {2}

    # The initializer's powers[span+j] has the 18-bit reversed exponent.
    # Sorted exponents allow one modular multiplication per subsequent root.
    exponents = sorted(int(f"{span+j:018b}"[::-1], 2) for j in uses)
    first, step = exponents[0], exponents[1] - exponents[0]
    assert exponents == list(range(first, first + step*len(uses), step))
    return first, step, len(uses)


def check_word(w, q):
    """Compare the signed-magnitude encoding to signed nearest division."""
    half = q // 2
    assert -half <= w <= half
    magnitude = (abs(w)*R + half) // q
    t = -magnitude if w < 0 else magnitude
    assert t == (w*R + half) // q and abs(t) <= R//2 - 2
    product = t*q
    error = product - R*w
    assert -half <= error <= half
    assert abs(product) + R < 1 << 63
    assert (product + R//2) >> 32 == w
    assert (product + R//4) >> 32 == w
    assert (product + (2-q) % R) >> 32 == w
    assert (product + q) >> 32 == ((t+1)*q) >> 32 == w
    return product


def endpoints(q):
    """Exercise both signed endpoints and the exact boundaries of the bias interval."""
    half = q // 2
    for w in (-half, 0, half):
        check_word(w, q)
    # A bias in [half, R-half-1] is exact for every centered word. Choose
    # words attaining each rounding error extreme to refute any wider range.
    for error in (-half, half):
        w = (-error*pow(R, -1, q) + half) % q - half
        product = check_word(w, q)
        assert product - R*w == error
        assert (product + half) >> 32 == (product + R-half-1) >> 32 == w
        damaged = half-1 if error < 0 else R-half
        assert (product + damaged) >> 32 != w


def replay():
    moduli = fields()
    assert len(moduli) == 64
    roots = {q: primitive_root(q) for q in moduli}
    for q in moduli:
        endpoints(q)
    print("Fields", len(moduli), "endpoint checks", 5*len(moduli),
          "invalid bias endpoints rejected", 2*len(moduli))
    for base in (512, 8192):
        first, step, size = plane(base)
        missing = 0
        for q, root in roots.items():
            value = pow(root, first, q)
            ratio = pow(root, step, q)
            wrong = 0
            for _ in range(size):
                w = value - q if value > q//2 else value
                product = check_word(w, q)
                wrong += (product >> 32) != w
                assert (product - q) >> 32 != w
                value = value*ratio % q
            assert 0 < wrong < size
            missing += wrong
        count = size * len(moduli)
        print("Base", base, "stored roots", count, "inverse uses", 2*count,
              "bias checks passed", 4*count, "missing bias errors", missing,
              "wrong sign errors", count)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run the root checks with assertions enabled")
    replay()
