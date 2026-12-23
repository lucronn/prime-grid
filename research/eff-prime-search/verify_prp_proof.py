"""Independently verify a GIMPS v2 base-3 PRP proof for the complete Mersenne number."""
import argparse
import hashlib
import json
import os
from pathlib import Path

import gmpy2 as g


def verify(path, exponent):
    if not 3 <= exponent <= 0xffffffff or exponent % 2 == 0:
        raise ValueError("expected an odd Mersenne exponent fitting a native 32-bit field")
    width = (exponent + 7) // 8
    file_hash = hashlib.sha256()
    with path.open("rb") as src:
        def line():
            raw = src.readline(128)
            file_hash.update(raw)
            return raw.rstrip(b"\r\n")

        if [line(), line(), line()] != [b"PRP PROOF", b"VERSION=2", b"HASHSIZE=64"]:
            raise ValueError("expected a version 2 PRP proof with 64-bit challenges")
        power_line = line()
        key, _, power_text = power_line.partition(b"=")
        if key != b"POWER" or not power_text.isdigit() or not 1 <= (power := int(power_text)) <= 12:
            raise ValueError("invalid proof power")
        if line() != f"NUMBER=M{exponent}".encode():
            raise ValueError("proof does not identify the expected full Mersenne number")
        if os.fstat(src.fileno()).st_size - src.tell() != width * (power + 1):
            raise ValueError("proof payload size disagrees with the exponent and power")
        modulus = (g.mpz(1) << exponent) - 1

        def read_residue():
            raw = src.read(width)
            file_hash.update(raw)
            x = g.mpz.from_bytes(raw, "little")
            if len(raw) != width or not 0 < x < modulus or g.gcd(x, modulus) != 1:
                raise ValueError("malformed or nonunit PRP proof residue")
            return raw, x

        raw, final_residue = read_residue()
        digest = hashlib.sha3_256(raw).digest()
        left, right, span = g.mpz(3), final_residue, exponent
        for _ in range(power):
            raw, midpoint = read_residue()
            challenge_hash = hashlib.sha3_256(digest)
            challenge_hash.update(raw)
            digest = challenge_hash.digest()
            challenge = int.from_bytes(digest[:8], "little")
            if span % 2:
                right = (right * right) % modulus
            right = g.powmod(midpoint, challenge, modulus) * right % modulus
            left = g.powmod(left, challenge, modulus) * midpoint % modulus
            span = (span + 1) // 2
        if src.read(1):
            raise ValueError("unexpected trailing proof data")
    for _ in range(span):
        square = left * left
        left = (square & modulus) + (square >> exponent)
        if left >= modulus:
            left -= modulus
    if left != right:
        raise ValueError("proof failed its final repeated-squaring identity")
    normalized = final_residue * g.invert(9, modulus) % modulus
    return {"exponent": exponent, "proof_power": power, "sha256": file_hash.hexdigest(), "proof_verified": True,
            "final_verifier_squarings": span, "base3_fermat_test_passed": final_residue == 9,
            "normalized_res64": f"{int(normalized % (1 << 64)):016X}",
            "normalized_res2048": f"{int(normalized % (1 << 2048)):0512X}"}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("exponent", type=int)
    parser.add_argument("proof", type=Path)
    args = parser.parse_args()
    print(json.dumps(verify(args.proof, args.exponent)))
