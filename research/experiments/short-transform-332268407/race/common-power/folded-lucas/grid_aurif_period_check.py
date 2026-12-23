"""Check every joint grid period up to 8267 with an independent h-sieve.

At prime q = 6250 k + 1, both 2^6250 and 5^3125 have order dividing k.
The first assertion follows from Fermat's theorem. For the second, 5 is
a quadratic residue since q = 1 modulo 5. Thus it suffices to enumerate
all h dividing k up to the cap and take the first simultaneous return.
The wheel only skips multiples of primes below the lower bound.
"""

from hashlib import sha256
from pathlib import Path
from subprocess import check_output, run
from sys import argv
from tempfile import TemporaryDirectory

from flint import ctx, fmpz

LOWER = 536_838_145
UPPER = 10**12
CAP = 8267


def verify(raw, upper):
    previous = LOWER
    hits = []
    for line in raw.splitlines():
        q, h = map(int, line.split())
        assert previous < q <= upper and (q - 1) % 6250 == 0
        assert 1 <= h <= CAP and (q - 1) % (6250 * h) == 0
        previous = q
        a = pow(2, 6250, q)
        b = pow(5, 3125, q)
        x = y = 1
        for i in range(1, h + 1):
            x = x * a % q
            y = y * b % q
            assert (x == y == 1) == (i == h)
        if fmpz(q).is_prime():
            hits.append((q, h))
    return hits


def main(upper):
    source = Path(__file__).with_suffix(".cpp")
    with TemporaryDirectory() as directory:
        binary = Path(directory) / "periods"
        run(["rtk", "proxy", "clang++", "-O3", "-std=c++17", str(source), "-o", str(binary)], check=True)
        raw = check_output([str(binary), str(upper)])
    hits = verify(raw, upper)
    canonical = "".join(f"{q} {h}\n" for q, h in hits).encode("ascii")
    print("Upper bound, primes with short joint periods", upper, len(hits))
    print("Sorted pairs SHA-256", sha256(canonical).hexdigest())
    if upper == UPPER:
        assert len(hits) == 60
        assert sha256(canonical).hexdigest() == "a276ad3548f810718092075c435d823f7ad23cb74ecf8e37cae9f74107f260d5"
    print("Smallest periods", sorted(hits, key=lambda pair: (pair[1], pair[0]))[:8])
    if hits:
        print("First and last pairs", hits[0], hits[-1])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    main(int(argv[1]) if len(argv) > 1 else UPPER)
