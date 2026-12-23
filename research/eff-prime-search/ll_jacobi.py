"""Test the two Jacobi-symbol invariants of an unshifted Lucas–Lehmer checkpoint."""

import argparse
import hashlib
import json
from pathlib import Path
import time

import gmpy2 as g


def check_symbols(p, step, residue):
    modulus = (g.mpz(1) << p) - 1
    if p < 3 or p % 2 == 0 or not 1 <= step <= p - 2 or not 0 <= residue < modulus:
        raise ValueError("expected an odd exponent and a canonical LL residue at step 1..p-2")
    for offset, expected in ((-2, -1), (2, 1)):
        started = time.monotonic()
        argument = residue + offset
        symbol = int(g.jacobi(argument, modulus))
        item = {"offset": offset, "jacobi": symbol, "expected_for_unit": expected}
        if symbol == 0:
            factor = g.gcd(argument, modulus)
            if 1 < factor < modulus:
                if g.powmod(2, p, factor) != 1:
                    raise ArithmeticError("factor failed independent modular verification")
                item["factor_hex"] = factor.digits(16)
                item["status"] = "verified_factor"
            elif factor == modulus:
                item["status"] = "residue_is_2_or_minus_2"
            else:
                raise ArithmeticError("inconsistent GMP symbol and gcd")
        else:
            item["status"] = "passed" if symbol == expected else "inconsistent_residue"
        item["seconds"] = round(time.monotonic() - started, 3)
        yield item


def controls():
    # Compare against explicit prime factorization and the Legendre symbol,
    # for every LL step, including prime Mersenne moduli and composite M11.
    for p, primes in [(3, [7]), (5, [31]), (7, [127]), (11, [23, 89]), (13, [8191])]:
        m = (1 << p) - 1
        s = 4
        for i in range(1, p - 1):
            s = (s*s - 2) % m
            for item in check_symbols(p, i, s):
                z = 1
                for q in primes:
                    leg = pow(s+item["offset"], (q-1)//2, q)
                    z *= -1 if leg == q-1 else leg
                if item["jacobi"] != z or (z and item["status"] != "passed"):
                    raise AssertionError((p, i, s, item))
    factor = list(check_symbols(11, 1, 25))[0]
    if factor.get("status") != "verified_factor" or int(factor["factor_hex"], 16) != 23:
        raise AssertionError("factor extraction control failed")
    if list(check_symbols(7, 1, 3))[0]["status"] != "inconsistent_residue":
        raise AssertionError("wrong-sign control failed")
    if list(check_symbols(7, 1, 2))[0]["status"] != "residue_is_2_or_minus_2":
        raise AssertionError("whole-modulus gcd control failed")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("residue", type=Path, help="raw unshifted little-endian residue")
    ap.add_argument("receipt", type=Path, help="Colab endpoint or continuation receipt JSON")
    args = ap.parse_args()
    controls()
    manifest = json.loads(args.receipt.read_text())
    item = manifest.get("endpoint", manifest)
    p, step = manifest["exponent"], item["step"]
    if (p != 344700023 or manifest.get("shift", 0) != 0 or
            item["bytes"] != (p+7)//8):
        raise ValueError("unexpected exponent, shift or byte width")
    raw = args.residue.read_bytes()
    hashes = hashlib.sha256(raw).hexdigest(), hashlib.sha256(raw[::-1]).hexdigest()
    if len(raw) != item["bytes"] or hashes != (item["little_sha256"], item["canonical_sha256"]):
        raise ValueError("checkpoint payload disagrees with receipt")
    s = g.mpz.from_bytes(raw, "little")
    print(json.dumps({"exponent": p, "step": step, "little_sha256": hashes[0],
                      "canonical_sha256": hashes[1], "gmp": g.mp_version()}), flush=True)
    for check in check_symbols(p, step, s):
        print(json.dumps(check), flush=True)


if __name__ == "__main__":
    main()
