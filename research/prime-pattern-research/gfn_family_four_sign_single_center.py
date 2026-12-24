"""Exact tree bounds for one centered sum per four-lane inverse butterfly."""

from fractions import Fraction

import numpy as np


FIELDS = (1053818881, 1056440321, 1074266113, 1083703297, 1085276161, 1091043329,
          1092616193, 1095761921, 1099431937, 1102053377, 1103626241)
LIMIT = 1 << 31
HALF = LIMIT//2


def check_uniform(q):
    assert 1_050_000_000 <= q <= 1_104_000_000
    assert 2*q < 2**32 and q % 2 == 1
    # First input sum is unsigned, all later sums are signed.
    for deviation in (abs(Fraction(q, HALF)-1), abs(Fraction(HALF, q)-1)):
        assert Fraction(1, 2)+2*deviation < Fraction(56, 100)
    # Includes the first difference (< q), the special difference
    # (< 1.12q), and the explicit quarter sum multiplier (< .56q).
    assert Fraction(1, 2)+Fraction(112, 100)*q/2**32 < Fraction(4, 5)
    assert 112*q < 100*LIMIT
    assert ((q-1) << 32)//q+1 < 2**32
    assert ((q-1)*LIMIT+q//2)//q < LIMIT
    assert LIMIT*(q//2) < 2**61


def slopes(q, m):
    """Rebuild the Plan roots and the exact rounding residual at each index."""
    assert (q-1) % (2*m) == 0
    for candidate in range(2, q):
        root = pow(candidate, (q-1)//(2*m), q)
        if pow(root, m, q) == q-1:
            break
    else:
        raise AssertionError("Missing root")
    normal = np.ones(m, dtype=np.int64)
    groups = 1
    while groups < m:
        advance = pow(root, m//(2*groups), q)
        normal[groups:2*groups] = normal[:groups]*advance % q
        groups *= 2
    assert np.all((normal > 0) & (normal < q))
    stored = (normal << 32)//q
    rounded = (stored+1) >> 1
    assert np.all(rounded == ((normal << 31)+q//2)//q)
    delta = np.abs((normal << 31)-rounded*q)
    assert delta.max() <= q//2
    return delta


def tree(q, m, delta, depth):
    """A row bounds all positions in one contiguous output group."""
    cap = (4*q+4)//5
    previous = np.full(m//2, cap, dtype=np.int64)
    first_adjusted = 2 << depth if depth else 0
    assert first_adjusted <= m//2
    largest = 0
    groups = m//4
    while groups:
        size = previous[::2]+previous[1::2]
        largest = max(largest, int(size.max()))
        assert largest < LIMIT
        # At the first preweighted join any lane may have any twiddle.
        # Subsequent special lanes descend solely from centered sums.
        slope = q//2 if groups == first_adjusted else delta[groups:2*groups][::-1]
        rotated = q//2+1+((size*slope) >> 31)
        previous = np.maximum(cap, rotated)
        assert int(previous.max()) < q
        groups //= 2
    return largest


def main():
    counts = 0
    results = {}
    for q in FIELDS:
        check_uniform(q)
        for exponent in range(6, 22):
            n = 1 << exponent
            m = n//8
            delta = slopes(q, m)
            for depth in (0, min(8, exponent-5)):
                results[q, n, bool(depth)] = tree(q, m, delta, depth)
                counts += m-1
    print("Fields, trees, group bounds", len(FIELDS), len(results), counts)
    for adjusted in (False, True):
        peak, q, n = max((s, q, n) for (q, n, mode), s in results.items() if mode == adjusted)
        print("Preweight, maximum signed input, field, n, margin",
              adjusted, peak, q, n, LIMIT-peak)
        for n in (32768, 1 << 21):
            values = [results[q, n, adjusted] for q in FIELDS]
            print("n, first five, all eleven", n, max(values[:5]), max(values))
    saved = 2*len(FIELDS)*(1 << 18)*18
    print("Center arithmetic instructions saved at 2^21", saved)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable integer checks")
    main()
