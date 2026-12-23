"""Certified prefix for the fixed-width generalized Fermat product trial."""

from decimal import Decimal, localcontext
from math import isqrt
import sys

from mersenne_guarded_replay import RACE
from structure import progression_primes

sys.path.insert(0, str(RACE/"quartets"/"proof-prefix"))
from proof_prefix import power


D = 90_999_989
L = 1 << 22
SHIFT = 53


def prefix(odd=D):
    value = power(odd, L)
    with localcontext() as ctx:
        ctx.prec = 200
        two = Decimal(2).ln()
        bits = L*Decimal(odd).ln()/two
        expected = int(((bits-int(bits)+412)*two).exp())
        if int(bits)+1 != value.bits() or value.head(413) != expected:
            raise ArithmeticError("exponent prefix disagrees with the independent logarithm")
    return value.head(413)


def schedule(odd=D):
    return render_schedule(odd, prefix(odd))


def render_schedule(odd, bits):
    if bits.bit_length() != 413:
        raise ValueError("expected a 413-bit exponent prefix")
    words = [(bits >> (64*i)) & ((1 << 64)-1) for i in reversed(range(6))]
    blocks = ", ".join(f"0x{word:016X}ULL" for word in words)
    return f"""#pragma once
#include "quartet_radix.h"
namespace quartet_schedule {{
static_assert(quartet_radix::D == {odd}u, "proth prefix for wrong radix");
struct Prefix {{
    uint32_t first;
    uint64_t blocks[6];
}};
constexpr Prefix prefix = {{0x{bits >> 384:08X}u, {{{blocks}}}}};
constexpr unsigned multiplier = prefix.first & 1 ? 3 : 1;
}}
"""


if __name__ == "__main__":
    assert D % 6 in (1, 5) and all(D % p for p in range(3, isqrt(D)+1, 2))
    primes = progression_primes(2*L, 1 << 40)
    assert all(pow(D << SHIFT, L, p) != p-1 for p in primes)
    print("Trial primes", len(primes), "digits", int(Decimal(D << SHIFT).log10()*L)+1)
    print(schedule())
    bits = f"{prefix():0413b}"[29:]
    print("chunks", [bits[i:i+16] for i in range(0, 128, 16)])
