"""Prove primality from the last part of a Lucas–Lehmer or Pépin chain."""

import argparse
from math import gcd
from pathlib import Path
import struct

import gmpy2

from ll_prefix import calculate, read_checkpoint


def ll_boundary(p):
    """Last allowed iteration of the untrusted checkpoint for M_p."""
    if not 13 <= p < 2**64 or gcd(p, 6) != 1:
        raise ValueError("expected a 64-bit exponent >= 13 coprime to 6")
    return p - (p + 3) // 4


def verify_ll(p, checkpoint):
    last = ll_boundary(p)
    start, seed = read_checkpoint(checkpoint, p)
    if start > last:
        raise ValueError(f"certificate must start at or before iteration {last}")
    # A zero at this depth forces 2^ceil(p/4) to divide q-1 or q+1
    # for each prime q dividing M_p, regardless of the supplied seed.
    return calculate(p, p - 2, start, seed) == 0


def verify_pepin(p, checkpoint):
    """Check a canonical big-endian witness for 2^p + 1, p a power of two."""
    if not 16 <= p < 2**64 or p & (p - 1):
        raise ValueError("expected a power of two in [16, 2^64)")
    width = p // 8 + 1
    with checkpoint.open("rb") as source:
        data = source.read(width + 1)
    if len(data) != width:
        raise ValueError(f"expected a {width}-byte Pépin witness")
    x = gmpy2.mpz.from_bytes(data, "big")
    modulus = (gmpy2.mpz(1) << p) + 1
    if x >= modulus:
        raise ValueError("noncanonical Pépin witness")
    for _ in range(p // 4 - 1):
        x = gmpy2.square(x) % modulus
    return x == modulus - 1


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("exponent", type=int, help="binary exponent p in 2^p ± 1")
    parser.add_argument("checkpoint", type=Path, help="LLGMP01 checkpoint from ll_prefix.py")
    parser.add_argument("--fermat", action="store_true",
                        help="use 2^p + 1 and a raw big-endian witness of p/8 + 1 bytes")
    args = parser.parse_args()
    verify = verify_pepin if args.fermat else verify_ll
    try:
        success = verify(args.exponent, args.checkpoint)
    except (ValueError, OSError, struct.error) as exc:
        parser.error(str(exc))
    if not success:
        parser.exit(1, "Witness failed. Primality is undetermined.\n")
    sign = "+" if args.fermat else "-"
    print(f"Proved prime: 2^{args.exponent} {sign} 1")


if __name__ == "__main__":
    main()
