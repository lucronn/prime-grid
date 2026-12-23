"""Exclude the archived parents by quotient length, without prime characters."""

from pathlib import Path
from runpy import run_path
from time import process_time

from gmpy2 import mpz

from grid_parallel_pelldiskmiddenserectangle import SIDE, A, B


def check():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    start = process_time()
    family = run_path(
        str(Path(__file__).resolve().parents[2] / "gfn-archive" / "audit.py")
    )["family"]()
    assert len(family) == 41
    # A divisor n = 1 mod W requires N/n = N mod W when N < Wn.
    # Raw sums also cover the odd pairs with the factor of two omitted.
    assert 3**1000 > 2**1584 and A + 1584 * (B // 1000) > 332000000
    extent = 4 * (SIDE - 1)
    assert 3**1000000 < 2**1584963
    assert (332278000 - A - extent - 1) * 1000000 > (B + extent) * 1584963
    # Retain only the residue widths of the two groups.
    binary = mpz(1) << A
    full = (mpz(3) ** B) << A
    for m, modulus in [(27, binary), (28, full)]:
        bases = {x for pair, e in family.items() if e == m for x in pair}
        length = 1 << m
        terms = {}
        for x in sorted(bases):
            if m == 28 and x == 8:
                continue
            if m == 27 and x % 2 == 0:
                terms[x] = (terms[x // 2] << length) % modulus
            else:
                terms[x] = mpz(x) ** length % modulus
        if m == 28:
            # The (8,1) entry uses 4**L-2**L+1.
            assert 2 in terms and 4 in terms
        checked = 0
        worst = None
        for (x, y), exponent in family.items():
            if exponent != m:
                continue
            if (x, y) == (8, 1):
                r = (terms[4] - terms[2] + 1) % modulus
                base = 4
            else:
                r = (terms[x] + terms[y]) % modulus
                base = x
            # x**L+y**L <= 2*x**L, with an integer upper bound on log2.
            cap = (base**1024).bit_length() * (length // 1024) + 1 - 332000000
            assert cap > 0 and modulus.bit_length() > cap
            margin = r.bit_length() - 1 - cap
            if margin < 0:
                # A tiny residue c would imply a label equal to N/c.
                assert r == 1 and base**1024 >= 2 ** (332278000 // (length // 1024) + 1)
                print("unit residue", x, y)
            else:
                worst = min(worst or (margin, x, y), (margin, x, y))
            checked += 1
        print(
            "exponent index, count, minimum margin except unit residues, CPU seconds",
            m,
            checked,
            worst,
            round(process_time() - start, 3),
        )
        del terms


if __name__ == "__main__":
    check()
