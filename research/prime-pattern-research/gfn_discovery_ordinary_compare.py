"""Independent short congruences and damage controls for the two GPU images."""

from pathlib import Path
from random import Random
import re
from subprocess import PIPE, run
import sys
from tempfile import TemporaryDirectory

from gfn_discovery_ordinary import constants


BASE = 574094988618953658392043778029369607617131840026
D = 538
LENGTH = 1024
REPEATS = 32

DRIVER = r"""
#include "gfn_discovery_ordinary_compare.h"
#include <chrono>
#include <iostream>
#include <vector>

int main() {
    std::size_t n;
    int valid, repeat;
    int accepted = 0, rejected = 0;
    while (std::cin >> n >> valid >> repeat) {
        std::vector<unsigned> compact(11*n), ordinary(12*n);
        std::vector<std::uint8_t> parity(n);
        for (auto& x : compact) std::cin >> x;
        for (auto& x : parity) {
            unsigned b;
            std::cin >> b;
            x = std::uint8_t(b);
        }
        for (auto& x : ordinary) std::cin >> x;
        if (!std::cin) throw std::runtime_error("incomplete test case");
        bool passed = true;
        const auto start = std::chrono::steady_clock::now();
        try {
            for (int i=0; i<repeat; ++i) {
                if (n==ordinary_constants::length)
                    ordinary_compare::check(compact.data(),parity.data(),ordinary.data());
                else
                    ordinary_compare::detail::compare(compact.data(),parity.data(),ordinary.data(),n);
            }
        } catch (const std::runtime_error&) {
            if (valid) throw;
            passed = false;
        }
        if (passed!=bool(valid)) throw std::runtime_error("missed damage");
        if (passed) ++accepted;
        else ++rejected;
        if (repeat>1) {
            const auto elapsed = std::chrono::steady_clock::now()-start;
            std::cout << std::chrono::duration<double>(elapsed).count() << '\n';
        }
    }
    std::cout << accepted << ' ' << rejected << '\n';
}
"""


def evaluate(digits):
    value = 0
    for x in reversed(digits):
        value = BASE*value+x
    return value


def expand(value, n):
    """Represent -1 separately from the n-digit unsigned range."""
    if value == BASE**n:
        return [-1]+[0]*(n-1)
    digits = []
    for _ in range(n):
        value, digit = divmod(value, BASE)
        digits.append(digit)
    assert value == 0
    return digits


def pairs():
    rng = Random(20261221801)
    c = BASE
    for n in (1, 2, 7, 32):
        modulus = c**n+1
        for digits in ([c]*n, [-c]*n, [0]*n, [rng.randint(-c, c) for _ in range(n)]):
            canonical = expand(D*evaluate(digits) % modulus, n)
            yield digits, canonical
            for seam in (-1, 1):
                ordinary = canonical.copy()
                ordinary[0] -= seam
                ordinary[-1] -= seam*c
                yield digits, ordinary
        # Exceptional ordinary value -1 and its two opposite wrap forms.
        exceptional = [0]*(n-1)+[c//D]
        yield exceptional, [-1]+[0]*(n-1)
        yield exceptional, [0]*(n-1)+[c]
    # Both extreme carries, and ordinary digits exactly at their allowed bounds.
    for sign in (-1, 1):
        yield [sign*c, 0], [-sign*2*c, sign*(D+2)]
    for length in (396, 384):
        n = 32
        modulus = c**n+1
        y = pow(3, 0x15E064A8, modulus)
        x = y*pow(D, -1, modulus) % modulus
        tail = rng.getrandbits(length) if length == 396 else 0
        for i in range(length-1, -1, -1):
            factor = 3 if (tail >> i) & 1 else 1
            x = factor*D*x*x % modulus
        y = pow(y, 1 << length, modulus)*pow(3, tail, modulus) % modulus
        yield expand(x, n), expand(y, n)
    # A longer, dense short case for timing the actual entry point.
    compact = [rng.randint(-c, c) for _ in range(LENGTH)]
    carries = [D*x//c for x in compact]
    prior = [-carries[-1]]+carries[:-1]
    yield compact, [D*x-c*u+v for x, u, v in zip(compact, carries, prior, strict=True)]


def fixtures(header):
    def array(name):
        body = re.search(rf"\b{name}\s*\[[^\]]*\]\s*=\s*\{{([^}}]*)\}}", header)[1]
        return list(map(int, re.findall(r"\d+", body)))

    fields, scales, primes = map(array, ("fields", "scales", "primes"))
    assert len(fields) == len(scales) == 11 and len(primes) == 12
    assert set(fields) & set(primes) == {985661441}

    def encode(x, z):
        words = []
        for j, (q, scale) in enumerate(zip(fields, scales, strict=True)):
            for i, digit in enumerate(x):
                w = digit*scale % q
                if w and (j+i)%2:
                    w -= q
                words.append(w % (1 << 32))
        return [*words, *(value & 1 for value in x), *(u % p for p in primes for u in z)]

    for x, z in pairs():
        n = len(x)
        assert len(z) == n and max(map(abs, x)) <= BASE and max(map(abs, z)) <= 2*BASE
        assert (D*evaluate(x)-evaluate(z)) % (BASE**n+1) == 0
        yield n, True, encode(x, z)
    # Correctly encoded but unequal images, including an incorrect seam.
    n = 7
    zeros = [0]*n
    for i in (0, n//2, n-1):
        wrong = zeros.copy()
        wrong[i] = 1
        yield n, False, encode(zeros, wrong)
    yield n, False, encode(zeros, [1]+[0]*(n-2)+[-BASE])
    # Congruent images with an out-of-bounds digit must still be rejected.
    for sign in (-1, 1):
        x = [sign*(BASE+1)]+zeros[1:]
        z = [sign*D, sign*D]+zeros[2:]
        assert D*evaluate(x) == evaluate(z)
        yield n, False, encode(x, z)
        x = zeros[:-1]+[-sign*(BASE//D)]
        z = [sign*(2*BASE+1), -2*sign]+zeros[2:]
        assert (D*evaluate(x)-evaluate(z)) % (BASE**n+1) == 0
        yield n, False, encode(x, z)
    # Every plane must contribute to validation, including the common prime.
    for plane in range(24):
        words = encode(zeros, zeros)
        words[plane*n+n//2] = 1
        yield n, False, words
    for plane, value in ((0, fields[0]), (10, (1 << 32)-fields[-1]),
                         (11, 2), (12, primes[0]), (23, primes[-1])):
        words = encode(zeros, zeros)
        words[plane*n] = value
        yield n, False, words


def main():
    header = constants(length=LENGTH)
    tests = list(fixtures(header))
    rows = [f"{n} {int(valid)} {REPEATS if n==LENGTH else 1} "+" ".join(map(str, values))
            for n, valid, values in tests]
    with TemporaryDirectory() as temp:
        work = Path(temp)
        (work/"gfn_discovery_ordinary_constants.h").write_text(header)
        binary = work/"compare"
        command = ["c++", "-std=c++17", "-O3", "-Wall", "-Wextra", "-Werror",
                   "-fsanitize=undefined", "-fno-sanitize-recover=all",
                   "-I", work, "-I", Path(__file__).resolve().parent]
        if sys.platform == "darwin":
            command.extend(["-isystem", "/opt/homebrew/include", "-L/opt/homebrew/lib"])
        run([*command, "-x", "c++", "-", "-lgmpxx", "-lgmp", "-o", binary],
            input=DRIVER, text=True, check=True, timeout=30)
        result = run([binary], input="\n".join(rows)+"\n", text=True, stdout=PIPE,
                     check=True, timeout=15)
    elapsed, accepted, rejected = result.stdout.split()
    assert int(accepted) == sum(valid for _, valid, _ in tests)
    assert int(rejected) == len(tests)-int(accepted)
    print("Valid, rejected", accepted, rejected)
    print("Timed short digits, wall seconds", LENGTH*REPEATS, elapsed)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable image checks")
    main()
