"""Prove the mirror boundaries for all scaled sign pairs in the public Pell panel."""

from base64 import b64decode
from collections import Counter
import json
from pathlib import Path
from struct import iter_unpack


def boundaries(x, y):
    # Coordinates after dividing the base by 1,000. Compare repeated squaring
    # against the conjugate trace recurrence over a different modulus.
    a, b = x, y
    trace, norm, radical = 2*x, x*x-2*y*y, y
    for _ in range(22):
        a, b = (a*a+2*b*b) % 10**12, 2*a*b % 10**12
        radical = trace*radical % 10**16
        trace, norm = (trace*trace-2*norm) % 10**16, norm*norm % 10**16
    assert b != 0 and b == radical % 10**12
    extra = 0
    while b % 10 == 0:
        extra += 1
        b //= 10
    assert (8*b) % 10 and (16*b*b) % 10
    # Independent closed form. The two coordinates are never both zero mod 5.
    assert x*y and (x % 5 or y % 5)
    assert max(abs(x), abs(y)) < 40000
    assert extra == sum(x*y % 5**i == 0 for i in range(1, 8))
    return extra


def census():
    path = Path(__file__).with_name("gfn_family_four_sign_pell24_data.js")
    data = json.loads(path.read_text().removeprefix("const sieveData = ").rstrip(";\n"))
    words = b64decode(data["words"])
    index = 0
    counts, outcomes, phases = Counter(), Counter(), Counter()
    for a, b, first, length in iter_unpack("<4H", b64decode(data["groups"])):
        for step in range(length):
            index += 1
            s = first + step*(1+a%2)
            if s % 1000:
                continue
            mask = int.from_bytes(words[3*index-3:3*index], "little")
            x, y = a*(s//1000), b*(s//1000)
            x, y = 17*x-24*y, 17*y-12*x
            extensions = []
            for column in range(9):
                extra = boundaries(x, y)
                extensions.append(extra)
                counts[extra] += 1
                outcomes[(mask >> (2*column)) & 3] += 1
                x, y = x+2*y, x+y
            lit = [i for i, e in enumerate(extensions) if e]
            assert lit == [lit[0], lit[0]+3, lit[0]+6]
            phases[lit[0]-4] += 1
            if index == 23458 or max(extensions) == 5:
                print("Group", index, extensions)
    assert index == 311037 and counts.total() == outcomes.total() == 5625
    print("Extra tail places", sorted(counts.items()))
    print("Open signs (minus=1, plus=2)", sorted(outcomes.items()))
    print("First extended shift", sorted(phases.items()))
    print("Columns summing to nine", sum((3*2**22+e-1)*n for e, n in counts.items()))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    census()
