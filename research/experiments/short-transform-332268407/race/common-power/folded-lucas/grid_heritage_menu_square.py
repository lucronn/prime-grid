"""Verify the three-field update for the 80-bit radix grid."""
from argparse import ArgumentParser
from math import prod
from pathlib import Path
from subprocess import check_output
from tempfile import TemporaryDirectory

from flint import ctx, fmpz

from grid_heritage_menu import D, H, YEAR, compile_native, setup, survivors

FIRST = 631_959_811_537
UPPER = 1_099_188_689_243


def constants():
    rows, cols, _ = setup()
    live = survivors()
    assert live[0, 0] and int(rows[0]*cols[0]) == FIRST
    assert live[-1, -2] and int(rows[-1]*cols[-2]) == UPPER
    primes = [2**61+1-k*2**23 for k in (2, 8, 17)]
    for p in primes:
        assert fmpz(p).is_prime() and pow(3, (p-1)//2, p) == p-1
        assert (p-1) % (2*D) == 0
    q = prod(primes)
    max_coeff = 3*D*(2**79+2**63)**2
    error = sum(2**61-p for p in primes)
    assert 100*max_coeff < 38*q and error*10**9 < 2**61
    assert max(q//p for p in primes)//2**79 < 2**43 and q//2**79 < 2**104
    assert 3*2**61+2**32+2**27+1 < 2**63
    m = 2_147_483_629
    b = FIRST << H
    assert fmpz(m).is_prime() and b % m
    # The order contains this large prime, so the input does not repeat a short tile.
    assert fmpz(59_652_323).is_prime() and m-1 == 36*59_652_323
    assert pow(b, 36, m) != 1
    for d in (1 << 14, D):
        assert pow(b, d, m) != m-1
    print("Worst coefficient / Q, CRT rounding error bound", max_coeff/q, error/2**61)


def check_powers(output):
    cases = [(FIRST, 8, False), (632_773_861_841, 8, True),
             (FIRST, 16, False), (632_010_689_681, 16, True)]
    for line, (t, d, prime) in zip(output, cases, strict=True):
        tag, label, degree, hex_value = line.split()
        assert tag == "power" and int(label) == t and int(degree) == d
        n = (t << H)**d+1
        assert n % 12 == 5 and (1 << (2*H*d)) > n
        x = int(hex_value, 16)
        assert x == pow(3, (n-1)//2, n)
        assert (x == n-1) == bool(fmpz(n).is_prime()) == prime
    print("Four complete reduced powers matched, two primes and two composites")


def native(full, sanitize):
    with TemporaryDirectory() as folder:
        binary = Path(folder)/"square"
        compile_native(Path(__file__).with_suffix(".cpp"), binary, sanitize)
        lines = check_output([binary, *(["--full"] if full else [])], text=True).splitlines()
    assert lines[0] == "updates 280"
    print("Reduced checks", lines[0])
    check_powers(lines[1:-2])
    degree = D if full else 1 << 14
    assert lines[-1] == f"edge {degree} {UPPER}"
    tag, d, t, setup_time, three, one = lines[-2].split()
    assert tag == "timings" and int(d) == degree and int(t) == FIRST
    mean = (float(three)+float(one))/2
    print("Degree, setup, dense x3, dense x1, mean CPU s", degree, setup_time, three, one, mean)
    print("Upper-radix extreme digit check passed", UPPER)
    if full:
        print("Extrapolated CPU years for the shortest test", mean*332_193_245/YEAR)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    parser = ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--full", action="store_true", help="also check the full 2^22-digit kernel")
    mode.add_argument("--sanitize", action="store_true", help="instrument reduced tests with ASan and UBSan")
    args = parser.parse_args()
    ctx.threads = 1
    constants()
    native(args.full, args.sanitize)
