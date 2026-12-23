"""Check the warmed-image verifier with direct integer powers at short lengths."""

from hashlib import sha256
from pathlib import Path
from random import Random
from subprocess import PIPE, run
import sys
from tempfile import TemporaryDirectory

from gfn_discovery_parity_kernel import plan


def hashes(value, base, n):
    digits = bytearray()
    for _ in range(n):
        value, x = divmod(value, base)
        digits.extend(x.to_bytes(20, "little"))
    assert value == 0
    mid = len(digits)//2
    return sha256(digits[:mid]).hexdigest(), sha256(digits[mid:]).hexdigest()


def cases(p):
    c = p.radix
    n = 32
    modulus = c**n+1
    x = pow(3, 0x15E064A8, modulus)*pow(484, -1, modulus) % modulus
    expected = hashes(x, c, n)
    ordinary = [x//c**i % c for i in range(n)]
    rng = Random(20261221336)
    for seam in (0, 1):
        carries = [rng.randrange(2) for _ in range(n-1)]+[seam]
        signed = [u-c*h+prev for u, h, prev in
                  zip(ordinary, carries, [-seam]+carries[:-1], strict=True)]
        assert sum(v*c**i for i, v in enumerate(signed)) % modulus == x
        yield signed, expected, ""
        if seam:
            wrong = signed.copy()
            wrong[0] += 2
            yield wrong, expected, "warm low digits"
            wrong = signed.copy()
            wrong[-1] += 2
            yield wrong, expected, "warm high digits"
    for failure in ("compact residue", "stale compact parity", "warm image overlap"):
        yield ordinary, expected, failure
    for digits in ([0, 0, 0, -c], [-1, 0, 0, -c], [-c]*4, [c]*4, [0]*4):
        value = sum(v*c**i for i, v in enumerate(digits)) % (c**4+1)
        yield digits, hashes(value, c, 4), ""
    for digits in ([-1, 0, 0, 0], [0, 0, 0, c]):
        yield digits, expected, "warm exceptional residue"
    # Carry through the entire low half and cross a partial final strip.
    n = 4098
    yield [c-1]*(n-1)+[-c], hashes(c**(n-1), c, n), ""


def encode(p, digits, expected, failure, alternate):
    assert all(abs(x) <= p.radix for x in digits)
    words = []
    for j, (q, _, _, scale) in enumerate(p.fields):
        for i, digit in enumerate(digits):
            w = digit*scale % q
            if w and (i+j+alternate) % 2:
                w -= q
            words.append(w)
    bits = [v & 1 for v in digits]
    if failure == "compact residue":
        if alternate:
            words[-1] ^= 1
        else:
            # Preserve the residue but force a representative outside (-q,q).
            q = p.fields[0][0]
            words[0] = (words[0]+q//2) % q-q//2
            words[0] += q if words[0] >= 0 else -q
    if failure == "stale compact parity":
        bits[-1] = 2 if alternate else bits[-1] ^ 1
    low, high = expected
    header = f'{len(digits)} {low} {high} "{failure}"'
    return "\n".join((header, " ".join(str(w % 2**32) for w in words), " ".join(map(str, bits))))


def main():
    p = plan()
    trials = [encode(p, digits, expected, failure, alternate)
              for digits, expected, failure in cases(p) for alternate in (0, 1)]
    with TemporaryDirectory() as temp:
        binary = Path(temp)/"match"
        command = ["c++", "-std=c++17", "-O2", "-Wall", "-Wextra", "-Werror",
                   "-fsanitize=undefined", "-fno-sanitize-recover=all"]
        if sys.platform == "darwin":
            command.extend(["-isystem", "/opt/homebrew/include", "-L/opt/homebrew/lib"])
        command.extend([str(Path(__file__).with_suffix(".cpp")), "-lgmpxx", "-lgmp",
                        "-ldl", "-o", str(binary)])
        run(command, check=True, timeout=45)
        result = run([binary], input="\n".join(trials)+"\n", text=True,
                     stdout=PIPE, check=True, timeout=15)
        assert int(result.stdout) == len(trials)
    print("Warmed state checks including damaged controls", len(trials))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable arithmetic checks")
    main()
