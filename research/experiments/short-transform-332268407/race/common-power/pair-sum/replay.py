"""Rebuild both full masks using Euler powers and different nonsquare witnesses."""
from hashlib import sha256
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent


def verify():
    old = json.loads((HERE/"sieve.json").read_bytes())["full"]
    with TemporaryDirectory(dir=HERE) as directory:
        exe = Path(directory)/"replay"
        subprocess.run(["clang++", "-std=c++17", "-Wall", "-Wextra", "-O3",
                        str(HERE/"replay.cpp"), "-o", str(exe)], check=True)
        result = subprocess.run([str(exe)], check=True, capture_output=True)
    length = 1 << 24
    primes, certificates = map(int, result.stderr.split())
    if len(result.stdout) != 2*length or primes != old["odd_primes"]:
        raise ArithmeticError("prime count or length")
    weights = []
    for label, bitmap in zip(("possible", "rough"), (result.stdout[:length], result.stdout[length:])):
        weight = int.from_bytes(bitmap, "little").bit_count()
        if sha256(bitmap).hexdigest() != old[label]["sha256"] or weight != old[label]["kept"]:
            raise ArithmeticError(label)
        weights.append(weight)
    if certificates+weights[0] != 1 << 27:
        raise ArithmeticError("incorrect number of witnesses")
    print(dict(odd_primes=primes, certified_zeros=certificates, possible=weights[0],
               rough=weights[1], known_composite_survivors=weights[0]-weights[1]))


if __name__ == "__main__":
    verify()
