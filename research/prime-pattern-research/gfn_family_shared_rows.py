"""Check frozen record storage and fixed correction words under Clang UBSan."""

from pathlib import Path
from random import Random
from subprocess import run
from tempfile import TemporaryDirectory

from gmpy2 import mpz

from gfn_family_shared_check import CHECK, FIRST, INSIDE, SIZE, WIDTH, prior
from gfn_family_spacing import SPAN


def inputs():
    top = prior.exponent(prior.plan().radix, SIZE)
    full = (1 << SPAN)-1
    yield "public", [int(top[(SIZE-i-1)*SPAN:(SIZE-i)*SPAN]) for i in range(SIZE)]
    yield "maximum", [full]*SIZE
    yield "zero", [0]*SIZE
    # Put the leading bit of the combined correction around each injection head.
    for bit in (31, 32, 63, 64, 437, 438, 439, 3029, 3030, 3031, 3101, 3102, 3438, 3439, 3440):
        # A single bit in the first full chunk can reach 3101+337.
        # The next two positions require carries across two and four records.
        per_record = min(bit, WIDTH-1+INSIDE-1)
        count = 1 << (bit-per_record)
        cut = max(0, per_record-WIDTH+1)
        assert cut < INSIDE and count <= SIZE
        value = 1 << (cut*WIDTH+per_record-cut)
        yield f"bit {bit}", [value]*count+[0]*(SIZE-count)
    rng = Random(202612234)
    yield "random", [rng.getrandbits(SPAN) for _ in range(SIZE)]


def main():
    cases = list(inputs())
    stream = b"".join(word.to_bytes(SPAN//8, "big") for _, data in cases for word in data)
    with TemporaryDirectory() as folder:
        binary = Path(folder)/"replay"
        run(["clang++", "-std=c++17", "-O2", "-Wall", "-Wextra", "-Werror",
             "-fsanitize=undefined", "-fno-sanitize-recover=all", "-isystem", "/opt/homebrew/include",
             "-L/opt/homebrew/lib", Path(__file__).with_suffix(".cpp"),
             "-lgmpxx", "-lgmp", "-o", binary], check=True, timeout=25)
        output = run([binary], input=stream, capture_output=True, check=True, timeout=25)
    for line, (name, data) in zip(output.stdout.splitlines(), cases, strict=True):
        terms = line.split()
        expected = []
        for bits in data:
            widths, words = prior.chunks(mpz(bits), CHECK)
            assert widths == [FIRST]+[WIDTH]*INSIDE
            expected.extend((sum(words), sum(v << i for i, v in enumerate(reversed(words)))))
        assert [int(v, 16) for v in terms[:8]] == expected
        total = sum(expected[1::2])
        if name.startswith("bit"):
            assert total == (1 << int(name.split()[-1]))
        s, p, copies = map(int, terms[8:])
        assert s == 93+max(3030, total.bit_length()-1)
        assert p == 77+int(total.bit_length() > 3030)
        assert copies == 11
        if name in ("public", "maximum", "zero"):
            print(name, "squares, products, copies, correction bits", s, p, copies, total.bit_length())
    print("Layouts, interruptions, protected input and mutable MiB", len(cases),
          9*len(cases), 9*96, 6*96)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable storage checks")
    main()
