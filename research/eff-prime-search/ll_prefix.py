"""Cross-check and checkpoint standard, unshifted Lucas–Lehmer iterations."""

import argparse
import hashlib
import os
import struct
import tempfile
from math import isqrt
from pathlib import Path
from time import monotonic

import gmpy2


HEADER = struct.Struct(">8sQQ")
MAGIC = b"LLGMP01\n"


def read_checkpoint(path, p):
    with path.open("rb") as source:
        header = source.read(HEADER.size)
        magic, exponent, iteration = HEADER.unpack(header)
        if magic != MAGIC or exponent != p or iteration > p - 2:
            raise ValueError(f"Unexpected checkpoint header in {path}")
        recorded = source.read(32)
        width = (p + 7) // 8
        data = source.read(width + 1)
    digest = hashlib.sha256(header)
    digest.update(data)
    if len(data) != width or digest.digest() != recorded:
        raise ValueError(f"Checkpoint length or SHA-256 mismatch in {path}")
    residue = gmpy2.mpz.from_bytes(data, "big")
    if residue >= (gmpy2.mpz(1) << p) - 1:
        raise ValueError(f"Noncanonical residue in {path}")
    return iteration, residue


def publish_checkpoint(folder, p, iteration, residue):
    folder.mkdir(parents=True, exist_ok=True)
    path = folder / f"M{p}-LL-{iteration}.bin"
    header = HEADER.pack(MAGIC, p, iteration)
    data = residue.to_bytes((p + 7) // 8, "big")
    digest = hashlib.sha256(header)
    digest.update(data)
    with tempfile.NamedTemporaryFile(dir=folder) as staged:
        staged.write(header)
        staged.write(digest.digest())
        staged.write(data)
        staged.flush()
        os.fsync(staged.fileno())
        try:
            os.link(staged.name, path)
        except FileExistsError:
            if read_checkpoint(path, p) != (iteration, residue):
                raise ValueError(f"Existing checkpoint disagrees at {path}")
    return path, digest.hexdigest()


def calculate(p, stop, start=0, seed=4, report=False):
    modulus = (gmpy2.mpz(1) << p) - 1
    folded = reference = gmpy2.mpz(seed)
    clock = monotonic()
    for n in range(start + 1, stop + 1):
        square = gmpy2.square(folded)
        folded = (square & modulus) + (square >> p)
        if folded >= modulus:
            folded -= modulus
        folded -= 2
        if folded < 0:
            folded += modulus

        reference = (reference * reference) % modulus - 2
        if reference < 0:
            reference += modulus
        if folded != reference:
            raise ArithmeticError(f"Reductions disagree on M{p} at iteration {n}")
        if report and (n % 8 == 0 or n == stop):
            print(f"M{p} step={n} bits={folded.bit_length()} "
                  f"low64={int(folded & 0xffffffffffffffff):016X} "
                  f"elapsed={monotonic()-clock:.2f}s", flush=True)
    return folded


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("exponent", type=int)
    parser.add_argument("stop", type=int, help="number of completed iterations")
    parser.add_argument("checkpoint_directory", type=Path)
    parser.add_argument("--resume", type=Path)
    args = parser.parse_args()
    p = args.exponent
    if not 3 <= p < 2**64 or p % 2 == 0 or any(p % d == 0 for d in range(3, isqrt(p)+1, 2)):
        parser.error("the exponent must be an odd prime fitting in 64 bits")
    if not 0 <= args.stop <= p - 2:
        parser.error("stop must be between zero and p-2, inclusive")
    for exponent, expected in [(67, 0x2677D24EE8AE3B2C2), (127, 0)]:
        if calculate(exponent, exponent - 2) != expected:
            raise ArithmeticError(f"Known-answer check failed for M{exponent}")

    iteration, seed = read_checkpoint(args.resume, p) if args.resume else (0, 4)
    if iteration > args.stop:
        parser.error("the checkpoint is beyond the requested iteration")
    result = calculate(p, args.stop, iteration, seed, report=True)
    path, digest = publish_checkpoint(args.checkpoint_directory, p, args.stop, result)
    if read_checkpoint(path, p) != (args.stop, result):
        raise ArithmeticError("Published checkpoint failed read-back")
    print(f"checkpoint={path}\nheader_and_residue_sha256={digest}")
    if args.stop == p - 2:
        print("Lucas–Lehmer result:", "prime" if result == 0 else "composite")
    else:
        print(f"Partial Lucas–Lehmer test: {args.stop} of {p-2} steps")


if __name__ == "__main__":
    main()
