"""Can a public binary-power parent contain a scalar-grid candidate?"""
from pathlib import Path
from runpy import run_path
from time import process_time

from flint import ctx, fmpz

from grid_gaussian_scalar import Layout


S = 235_387_244
GRID = Layout(15, 256, 24, 328)
WHEEL_LIMIT = 1 << 26


def archived_mersennes():
    race = Path(__file__).resolve().parents[2]
    archive = run_path(str(race / "cofactor/reuse/refresh-20261218/replay.py"))
    raw, _ = archive["restore"]()
    parents = {int(row[0]) for test in ("prp", "ll", "prpcf")
               for _, row in archive["records"](raw[f"all-{test}.csv.gz"])}
    assert len(parents) == 3_535
    assert GRID.correction < WHEEL_LIMIT
    seeds = GRID.seeds
    for p in parents:
        assert p > WHEEL_LIMIT and fmpz(p).is_prime()
        assert all(b % p for b in seeds)
        x = pow(2, GRID.digit_bits, p)
        for _ in range(GRID.r):
            assert x != p-1
            x = x*x % p
    print("PrimeNet parents, largest exponent, pairs excluded",
          len(parents), max(parents), len(parents)*GRID.rows*GRID.columns)


def binary_parents():
    wheel = fmpz.primorial_ui(WHEEL_LIMIT) // 6
    bits = wheel.bit_length()
    # u_t <= 1+R+...+R^(T-1) < 2 R^(T-1).
    upper = (bits + max(GRID.seeds).bit_length() + GRID.correction.bit_length()
             + 1 + GRID.digit_bits*(GRID.rows-1))
    assert upper == 107_553_451 and 2*upper+1 < S
    quotient_bits = 3*upper-S+1
    window = 128
    assert quotient_bits+window < bits-1
    # One integer division gives every relevant fractional window of 2^r/W.
    prefix = (fmpz(1) << (S+window)) // wheel
    assert prefix.bit_length() == S+window-bits+1
    raw = int(prefix).to_bytes((prefix.bit_length()+7)//8, "big")
    for byte in (0, 255):
        assert bytes([byte])*8 not in raw
    print("Wheel bits, quotient bit cap, reciprocal bytes", bits, quotient_bits, len(raw))
    print("Every exponent through", 5*S-1, "excluded for both signs")


def controls():
    checks = divisors = 0
    for s in range(2, 12):
        for a in range(3, 130, 2):
            n = 1+(a << s)
            prefix = (1 << (s+16)) // a
            for r in range(s):
                window = (prefix >> (s-r)) % (1 << 16)
                assert window == (pow(2, r, a) << 16) // a
            for e in range(1, 5*s):
                k, r = divmod(e, s)
                for sign in (-1, 1):
                    compressed = (-1)**k * (1 << r) + sign*a**k
                    divides = ((1 << e)+sign) % n == 0
                    assert divides == (compressed % n == 0)
                    checks += 1
                    divisors += divides
    assert divisors
    print("Reduced comparisons, actual divisibilities", checks, divisors)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    start = process_time()
    controls()
    archived_mersennes()
    binary_parents()
    print("CPU seconds", round(process_time()-start, 3))
