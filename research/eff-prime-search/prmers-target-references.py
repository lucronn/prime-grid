"""Generate independent M344700023 Lucas–Lehmer reference files in a scratch directory."""

import argparse
import hashlib
from pathlib import Path

import gmpy2


P = 344700023
HASHES = {
    32: "c9c9369953578339fc7ed0d01e97ac8a1864977c82175763105133f30e6083fb",
    40: "16ff22b9fc78b6f0e1a7ddcc731eeab31755d0cf61c78ec6418fe52254abdba9",
    48: "630b365a63f58e0d9928874a3e395d34997a06266f0f6f118987e57595a9ee75",
    49: "00a6975b1fb942897bb91edd2d95778ce262131df5c426d9388f2a9bceffd766",
    50: "9a1ba088f3a0631da695b81822f0d71c8ca5d3bfab7dccc83557a57926f27c27",
    51: "cf1e1582b45e74a942b56714f37b9f0e13af765c3605ae907f5093cb812bde76",
    52: "b7e044271fb46299c5c61252f77a129ec2b4c89b978a2bb65020f9d76ba8d963",
}


def generate(directory):
    directory.mkdir(parents=True, exist_ok=True)
    modulus = (gmpy2.mpz(1) << P) - 1
    value = gmpy2.mpz(4)
    for step in range(1, 53):
        square = gmpy2.square(value)
        value = ((square & modulus) + (square >> P)) - 2
        if value < 0:
            value += modulus
        elif value >= modulus:
            value -= modulus
        if step != 24 and step not in HASHES:
            continue
        length = (value.bit_length() + 7) // 8 if step == 24 else (P + 7) // 8
        data = value.to_bytes(length, "big")
        digest = hashlib.sha256(data).hexdigest()
        if step in HASHES and digest != HASHES[step]:
            raise ValueError(f"reference SHA-256 mismatch at iteration {step}")
        (directory / f"expected-{step}.bin").write_bytes(data)
        print(step, digest, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    generate(parser.parse_args().directory)
