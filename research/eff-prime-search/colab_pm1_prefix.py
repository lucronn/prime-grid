"""CPU reference for the first exponent bits of a fresh single-chunk PrMers P−1 run.

Requires Python 3 and gmpy2. Run without arguments to replay the saved reference.
Use --write to create the JSON after both arithmetic paths agree.
"""

import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import sys
import tempfile
import time

import gmpy2


P = 344700023
B1 = 500000
ENDPOINTS = (30, 32, 40)
REFERENCE = Path(__file__).with_suffix(".json")
SOURCE = "https://github.com/cherubrock-seb/PrMers/blob/aa48ff32564597ce6b1f0e48a0b0dabf43c1835a/"


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def exponent(p, bound):
    primes = bytearray(b"\x01") * (bound + 1)
    primes[:2] = b"\x00\x00"
    for n in range(2, math.isqrt(bound) + 1):
        if primes[n]:
            primes[n*n::n] = bytes((bound - n*n)//n + 1)
    product = gmpy2.mpz(2*p)
    for q in range(2, bound+1):
        if primes[q]:
            power = q
            while power <= bound//q:
                power *= q
            product *= power

    # A second construction uses every integer, with no sieve or prime powers.
    # A balanced LCM tree keeps intermediate divisibility checks inexpensive.
    parts = []
    for low in range(1, bound+1, 256):
        part = gmpy2.mpz(1)
        for n in range(low, min(bound+1, low+256)):
            part = gmpy2.lcm(part, n)
        parts.append(part)
    while len(parts) > 1:
        next_parts = [gmpy2.lcm(parts[i], parts[i+1]) for i in range(0, len(parts)-1, 2)]
        if len(parts) % 2:
            next_parts.append(parts[-1])
        parts = next_parts
    require(product == 2*p*parts[0], "LCM and prime-power exponent constructions disagree")
    return product, primes.count(1)


def fold_step(value, bit, p, modulus):
    product = gmpy2.square(value)
    if bit:
        product *= 3
    # Two end-around carries handle 0 <= product < 3*M^2.
    value = (product & modulus) + (product >> p)
    value = (value & modulus) + (value >> p)
    return value - modulus if value >= modulus else value


def ordinary_block(value, suffix, count, modulus):
    # Evaluating a block multiplies by 3^suffix once, using ordinary GMP remainders.
    for _ in range(count):
        value = (value * value) % modulus
    return (value * 3**suffix) % modulus


def crosscheck(p, e, endpoints):
    modulus = (gmpy2.mpz(1) << p) - 1
    total = e.bit_length()
    require(0 < endpoints[0] <= endpoints[-1] <= total, "prefix outside exponent")
    bits = format(int(e >> (total-endpoints[-1])), f"0{endpoints[-1]}b")
    folded = ordinary = gmpy2.mpz(1)
    done = 0
    for end in endpoints:
        require(end > done, "endpoints must increase")
        for bit in bits[done:end]:
            folded = fold_step(folded, bit == "1", p, modulus)
        while done < end:
            count = min(5, end-done)
            done += count
            suffix = int((e >> (total-done)) & ((1 << count)-1))
            ordinary = ordinary_block(ordinary, suffix, count, modulus)
        require(folded == ordinary and 0 <= folded < modulus, f"residue mismatch at bit {end}")
        yield end, int(e >> (total-end)), folded


def digest(integer, width, order):
    return hashlib.sha256(integer.to_bytes(width, order)).hexdigest()


def generate():
    # 2^29−1 = 233 * 1103 * 2089. This bound recovers exactly the first factor.
    ce, _ = exponent(29, 5)
    require(ce == 3480, "wrong known-factor control exponent")
    for _, prefix, residue in crosscheck(29, ce, range(1, ce.bit_length()+1)):
        require(residue == pow(3, prefix, 2**29-1), "control disagrees with Python pow")
    factor = math.gcd(int(residue)-1, 2**29-1)
    require(factor == 233 and int(residue) == 93479834 and pow(2,29,factor) == 1,
            "known-factor control failed")
    started = time.monotonic()
    e, prime_count = exponent(P, B1)
    secs = time.monotonic()-started
    print(f"Stage-one exponent verified twice in {secs:.2f} s", file=sys.stderr, flush=True)
    ew = (e.bit_length()+7)//8
    width = (P+7)//8
    result = {
        "schema_version": 1, "mersenne_exponent": P, "B1": B1, "base": 3,
        "operation": "Fresh single chunk, RSTATE=1, read exponent MSB first including its leading 1",
        "upstream": [SOURCE+"include/core/AlgoUtils.hpp#L334", SOURCE+"src/modes/RunPM1.cpp#L8096",
                     SOURCE+"src/modes/RunPM1.cpp#L8196", SOURCE+"src/modes/RunPM1.cpp#L8262"],
        "exponent": {"formula": "2*p*lcm(1,...,B1)", "bit_length": e.bit_length(),
                     "bytes_minimal": ew, "prime_count_through_B1": prime_count,
                     "sha256_be": digest(e, ew, "big"), "sha256_le": digest(e, ew, "little")},
        "known_factor_control": {"mersenne_exponent": 29, "B1": 5, "full_exponent": int(ce),
                                 "residue": int(residue), "gcd": factor},
        "residue_encoding": "Canonical nonnegative unshifted integer, zero padded to residue_bytes",
        "residue_bytes": width, "endpoints": [],
    }
    timings = {"exponent_seconds": round(secs, 3), "endpoints_cumulative_seconds": {}}
    calc = time.monotonic()
    for count, prefix, value in crosscheck(P, e, ENDPOINTS):
        row = {"bits_processed": count, "prefix_exponent": prefix, "prefix_binary": format(prefix,"b"),
               "residue_bit_length": value.bit_length(), "low64": f"{int(value & (2**64-1)):016X}",
               "sha256_be": digest(value, width, "big"), "sha256_le": digest(value, width, "little")}
        result["endpoints"].append(row)
        elapsed = time.monotonic() - calc
        timings["endpoints_cumulative_seconds"][str(count)] = round(elapsed, 3)
        print(f"Bit {count}, low64={row['low64']}, both methods and hashes in {elapsed:.2f} s",
              file=sys.stderr, flush=True)
    return result, timings


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="publish the first generated reference")
    args = parser.parse_args()
    result, timings = generate()
    if args.write and not REFERENCE.exists():
        payload = dict(result, generation={"gmpy2": gmpy2.version(), "gmp": gmpy2.mp_version(),
                                          "cpu_wall_clock": timings})
        with tempfile.NamedTemporaryFile(dir=REFERENCE.parent, mode="w") as tmp:
            json.dump(payload, tmp, indent=2)
            tmp.write("\n")
            tmp.flush()
            os.fsync(tmp.fileno())
            os.link(tmp.name, REFERENCE)
    saved = json.loads(REFERENCE.read_text())
    saved.pop("generation")
    require(saved == result, "replay differs from saved reference")
    print(f"Verified {REFERENCE.name}")


if __name__ == "__main__":
    main()
