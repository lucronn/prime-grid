"""Independent small-exponent screens and Pocklington proofs on the public 40-bit list."""
from argparse import ArgumentParser
from array import array
from hashlib import sha256
from math import isqrt, prod
from pathlib import Path
from struct import pack
from sys import byteorder
from time import perf_counter, process_time

from gmpy2 import gcd, mpz, powmod, remove


COUNT = 4_093_353
LIVE = "ec6b21b0d6198ca82ab34bc21aa6dfbe4373159a76f505e37976b96b2fabc04c"
CUTS = (11, 12, 14)


def prime(q):
    return q >= 2 and all(q % d for d in range(2, isqrt(q)+1))


FACTORS = tuple(q for q in range(431, 1, -1) if prime(q))
BASES = (2, *range(5, 130))


def inventory(path):
    rows = array("Q")
    if byteorder != "little" or rows.itemsize != 8:
        raise RuntimeError("Expected little-endian uint64")
    with path.open("rb") as stream:
        rows.fromfile(stream, COUNT)
        if stream.read(1) or sha256(rows).hexdigest() != LIVE:
            raise ValueError("Unexpected 40-bit inventory")
    previous = 0
    for z in rows:
        if z <= previous:
            raise ValueError("Unordered or duplicate product")
        previous = z
    return memoryview(rows)


def target(z, n):
    return (mpz(z)**(4*n) << (2*n)) + 1


def screen(rows, n):
    # For n=2,4 the square 4z^4 has order 2n at any prime divisor q.
    # Thus 4n divides q-1, so 2 is a square and 4z^4 is a fourth power.
    # This strengthens the necessary progression to q = 1 mod 8n.
    divisors = [q for q in range(1+8*n, 1 << CUTS[-1], 8*n) if prime(q)]
    blocks = []
    low = 0
    for bits in CUTS:
        high = 1 << bits
        blocks.append(prod((q for q in divisors if low <= q < high), start=mpz(1)))
        low = high
    hashes = [sha256() for _ in CUTS]
    counts = [0]*len(CUTS)
    survivors = array("Q")
    for z in rows:
        m = target(z, n)
        for i, block in enumerate(blocks):
            if gcd(m, block) != 1:
                break
            if i == 0:
                raw = pack("<Q", z)
            hashes[i].update(raw)
            counts[i] += 1
        else:
            survivors.append(z)
    for bits, count, digest in zip(CUTS, counts, hashes, strict=True):
        print("Screen n, bits, count, SHA-256", n, bits, count, digest.hexdigest())
    return survivors


def certify(z, n):
    m = target(z, n)
    period = m-1
    if powmod(2, period//2, m) != 1:  # Euler's criterion, m = 1 mod 8
        return False

    # A successful witness forces q^v_q(m-1) to divide r-1 for every
    # prime r dividing m. Stop as soon as their product exceeds sqrt(m).
    known = 1
    for q in FACTORS:
        if q != 2 and z % q:
            continue
        exponent = period//q
        for base in BASES:
            x = powmod(base, exponent, m)
            if x == 1:
                continue
            if powmod(x, q, m) != 1 or gcd(x-1, m) != 1:
                return False
            break
        else:
            raise ArithmeticError(f"Unresolved Pocklington witness for {n=}, {z=}, {q=}")
        known *= q**remove(period, q)[1]
        if known*known > m:
            return True
    raise ArithmeticError(f"Insufficient certified prime powers for {n=}, {z=}")


def main(path, labels):
    cpu, wall = process_time(), perf_counter()
    rows = inventory(path)
    print("Verified 40-bit count, SHA-256", len(rows), LIVE)
    for n, step in ((2, 1), (4, 8)):
        start, begin = process_time(), perf_counter()
        survivors = screen(rows[::step], n)
        print("Screen n, CPU and wall seconds", n, process_time()-start, perf_counter()-begin)
        if labels:
            start, begin = process_time(), perf_counter()
            primes = array("Q", (z for z in survivors if certify(z, n)))
            print("Primes n, count, SHA-256", n, len(primes), sha256(primes).hexdigest())
            print("Proofs n, CPU and wall seconds", n, process_time()-start, perf_counter()-begin)
    print("Total CPU and wall seconds", process_time()-cpu, perf_counter()-wall)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("live", type=Path)
    parser.add_argument("--labels", action="store_true", help="Prove the reduced targets after screening")
    args = parser.parse_args()
    main(args.live, args.labels)
