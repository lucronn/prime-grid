"""Cross-check a fresh PrMers B1=10,000 .save against a verified Mlucas export.

Run on either host with gmpy2 installed. Only the small trusted export.json
from the independent Mlucas calculation needs to travel to the PrMers host.
"""

import argparse
import hashlib
import json
from pathlib import Path
import re
import time

import gmpy2 as g


BOUND = 10000
MULTIPLIER = 2 * 10007 * 10009 * 10037
CHECKSUM_MODULUS = 4294967291


def prmers_value(path, p):
    if path.stat().st_size > (p + 3) // 4 + 2048:
        raise ValueError("PrMers .save is too large for this exponent")
    fields = {}
    for part in path.read_bytes().strip().split(b";"):
        if not part.strip():
            continue
        key, separator, value = part.strip().partition(b"=")
        if not separator or key in fields:
            raise ValueError("Malformed or duplicate PrMers field")
        fields[key] = value
    required = {b"METHOD": b"P-1", b"N": f"2^{p}-1".encode(), b"B1": str(BOUND).encode(),
                b"PROGRAM": b"PrMers", b"X0": b"0x3"}
    if any(fields.get(key) != value for key, value in required.items()):
        raise ValueError("Unexpected PrMers candidate, bound, base or program")
    encoded = fields[b"X"]
    if re.fullmatch(rb"0x[0-9a-fA-F]+", encoded) is None:
        raise ValueError("Invalid PrMers residue encoding")
    residue = g.mpz(encoded[2:], 16)
    modulus = (g.mpz(1) << p) - 1
    checksum = BOUND * (modulus % CHECKSUM_MODULUS) * (residue % CHECKSUM_MODULUS) % CHECKSUM_MODULUS
    if not 0 < residue < modulus or fields.get(b"CHECKSUM") != str(checksum).encode():
        raise ValueError("PrMers canonical range or GMP-ECM checksum failed")
    return residue, modulus


def compare(path, p, reference):
    width = (p + 7) // 8
    if (reference["residue_bytes"] != width or reference["mlucas_exponent_over_fresh_prmers"] != MULTIPLIER
            or re.fullmatch(r"[0-9a-f]{64}", reference["residue_sha256_be"]) is None):
        raise ValueError("Invalid Mlucas reference size, exponent ratio or SHA-256")
    start = time.monotonic()
    residue, modulus = prmers_value(path, p)
    # Mlucas includes 4p and three primes beyond B1 in its exponent. PrMers
    # includes 2p and exactly the prime powers through B1 in a fresh run.
    lifted = g.powmod(residue, MULTIPLIER, modulus)
    actual = hashlib.sha256(lifted.to_bytes(width, "big")).hexdigest()
    if actual != reference["residue_sha256_be"]:
        raise ArithmeticError("PrMers residue after exponent adjustment differs from the independent Mlucas run")
    return {"exponent": p, "B1": BOUND, "multiplier": MULTIPLIER,
            "prmers_sha256_be": hashlib.sha256(residue.to_bytes(width, "big")).hexdigest(),
            "adjusted_sha256_be": actual, "residue_bytes": width,
            "seconds": round(time.monotonic() - start, 3), "status": "matched"}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("prmers_save", type=Path)
    parser.add_argument("mlucas_export_json", type=Path)
    args = parser.parse_args()
    reference = json.loads(args.mlucas_export_json.read_bytes())
    p = reference["exponent"]
    if type(p) is not int or not 3 <= p <= 0xffffffff or p % 2 == 0 or reference["B1"] != BOUND:
        raise ValueError("Expected a B1=10,000 Mlucas export with an odd Mersenne exponent")
    print(json.dumps(compare(args.prmers_save, p, reference), indent=2))


if __name__ == "__main__":
    main()
