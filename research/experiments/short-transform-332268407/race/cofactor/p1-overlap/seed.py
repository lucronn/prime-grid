"""Replay the two native P-1 prefix checks with nice -n 18 python3.13 -B seed.py."""

from hashlib import sha256
import json
from math import lcm
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "wide/b75"))
sys.path.insert(0, str(HERE.parents[3] / "prmers-handoff/vendor"))
sys.path.insert(0, str(Path.home() / "Projects/eff-prime-search"))

import colab_pm1_prefix as ref
from opportunities import parents, read, require, stage_one

B1, B2 = 10_000, 160_000
TARGETS = (340124137, 340125937)
ENDPOINTS = (27, 28, 29, 30)


def evaluate(p, word, smooth):
    exponent, count = ref.exponent(p, B1)
    require(exponent == 2 * p * smooth, "stage-one exponent mismatch")
    bits = format(int(exponent), "b")
    seed = stage_one(p, smooth, B2)
    # At these bounds, bit 28 is the last prefix before modular reduction.
    start = len(bits) - seed["suffix_length"]
    require(start == 28 and int(bits[:start], 2) == seed["prefix"]
            and sha256(bits[start:].encode()).hexdigest() == seed["suffix_sha256"],
            "incorrect stage-one schedule")
    width = (p + 7) // 8
    checks = []
    for i, head, value in ref.crosscheck(p, exponent, ENDPOINTS):
        low = f"{int(value & (2**64 - 1)):016X}"
        if i == start:
            require(low == seed["seed_low64"] and value.bit_length() < p, "seed mismatch")
        checks.append(dict(bits=i, prefix=head, low64=low, sha256_be=ref.digest(value, width, "big")))
    return dict(p=p, base=3, b1=B1, b2=B2, prime_count=count, exponent_bits=len(bits),
                prp_word=word, bytes_per_residue=width, checks=checks)


def generate():
    limit = read(HERE.parent / "wide/b75/opportunities.json")["max_p"]
    words = {p: word for p, tf, word in parents(limit) if tf == 76}
    smooth = lcm(*range(1, B1 + 1))
    return [evaluate(p, words[p], smooth) for p in TARGETS]


if __name__ == "__main__":
    require(sys.argv[1:] in ([], ["--record"]), "usage: seed.py [--record]")
    result = generate()
    path = HERE / "seed.json"
    if sys.argv[1:]:
        with path.open("x") as output:
            json.dump(result, output, indent=2)
            output.write("\n")
    require(result == read(path), "prefix references differ")
    print(f"Verified {len(result)} P-1 prefixes at bits {ENDPOINTS}")
