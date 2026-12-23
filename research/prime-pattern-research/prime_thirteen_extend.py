"""Can runs at the saved minimum step reach fourteen and fifteen terms?"""

from argparse import ArgumentParser
from itertools import chain
from math import isqrt
from pathlib import Path
from subprocess import PIPE, run
from tempfile import TemporaryDirectory

from flint import ctx, fmpz
from gmpy2 import is_prime
import numpy as np

from prime_line_13 import GAP, START
from structure import primes_through


def starts(binary, length, alternate, high):
    result = run([binary, str(length), str(int(alternate)), str(high)],
                 check=True, timeout=90, stdout=PIPE)
    candidates = np.frombuffer(result.stdout, dtype=np.uint64)
    assert len(candidates) == len(np.unique(candidates))
    small = primes_through(719)
    check = is_prime if alternate else lambda n: fmpz(n).is_prime()
    hits = []
    for a in chain(small, map(int, candidates)):
        if all(check(a+i*GAP) for i in range(length)):
            hits.append(a)
    print("Length, limit, through screen above 719, prime runs",
          length, high, len(candidates), len(hits))
    return sorted(hits)


def verify(hits, length):
    if not hits:
        return
    primes = primes_through(isqrt(hits[-1]+length*GAP))

    def divisor(n):
        for p in primes:
            if p*p > n:
                break
            if n % p == 0:
                return p
        return n

    for a in hits:
        assert all(divisor(n) == n for n in range(a, a+length*GAP, GAP))
        if length >= 14:
            left, right = a-GAP, a+length*GAP
            print("Length, first, end, neighbor divisors", length, a, right-GAP,
                  divisor(left), divisor(right))


def main():
    parser = ArgumentParser()
    parser.add_argument("--fifteen", action="store_true")
    args = parser.parse_args()
    ctx.threads = 1
    with TemporaryDirectory() as tmp:
        binary = Path(tmp)/"extend"
        run(["clang++", "-std=c++17", "-O3", "-Wall", "-Wextra", "-Werror",
             Path(__file__).with_suffix(".cpp"), "-o", binary], check=True, timeout=30)
        if args.fifteen:
            high = 20_000_000_000_000
            fifteen = starts(binary, 15, False, high)
            verify(fifteen, 15)
            second_limit = fifteen[0]+14*GAP if fifteen else high
            assert starts(binary, 15, True, second_limit) == fifteen[:1]
            return
        assert starts(binary, 13, False, 536_838_145) == [START]
        high = 2_000_000_000_000
        fourteen = starts(binary, 14, False, high)
        verify(fourteen, 14)
        if fourteen:
            end = fourteen[0]+13*GAP
            thirteen = starts(binary, 13, True, end)
            verify(thirteen, 13)
            print("Thirteen through first fourteen", thirteen)
            assert [a for a in thirteen if a+GAP in thirteen] == [fourteen[0]]
            assert thirteen[0] == START
        else:
            assert not starts(binary, 14, True, high)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    main()
