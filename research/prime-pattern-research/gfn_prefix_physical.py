"""Compile the bounded-memory prefix scan and cross-check the physical exponent."""

from argparse import ArgumentParser
from math import prod
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

from gfn_grid_t4 import CASES, divisor, top_bits
from gfn_prefix_lcm import first_power


def physical(binary):
    shift, core, _ = CASES["four"]
    level = 1 << 23
    primes = (11, 13, 17, 101, 271, 839)
    assert shift == 4 and prod(primes) == core
    retained = divisor("four")
    assert retained == prod(first_power(q, 37) for q in primes[1:])
    head = top_bits("four")
    data = f"{core} {level} {retained} {head}\n"
    result = run([binary, "physical"], input=data, text=True, capture_output=True, timeout=45)
    if result.stderr:
        print(result.stderr)
    result.check_returncode()
    print(result.stdout, end="")
    seen = {}
    for line in result.stdout.splitlines():
        if line.startswith("Residue "):
            _, p, value = line.split()
            modulus = int(p)
            assert int(value) == pow(core, level, modulus) * pow(retained, -1, modulus) % modulus
        if line.startswith("Prime "):
            words = line.split()
            q, power = int(words[1]), int(words[3])
            assert q not in seen and q**power < first_power(q, 64)
            seen[q] = q**power
    assert result.stdout.count("Residue ") == 2 and tuple(seen) == primes
    joint = prod(seen.values())
    assert f"LCM {joint} bits {joint.bit_length()}," in result.stdout
    full = prod(first_power(q, 37) for q in primes)
    print("Full side product", full, "bits", full.bit_length())
    print("Odd index", full * joint, "bits", (full * joint).bit_length())


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    parser = ArgumentParser()
    parser.add_argument("--physical", action="store_true")
    args = parser.parse_args()
    with TemporaryDirectory() as folder:
        binary = Path(folder) / "scan"
        source = Path(__file__).with_suffix(".cpp")
        run(["clang++", "-std=c++17", "-O2", "-Wall", "-Wextra", "-Werror",
             "-isystem", "/opt/homebrew/include", "-L/opt/homebrew/lib", source,
             "-lgmpxx", "-lgmp", "-o", binary], check=True, timeout=30)
        if args.physical:
            physical(binary)
        else:
            run([binary, "controls"], check=True, timeout=15)
