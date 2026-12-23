"""Independent matched Mersenne compositeness checks on the saved prime lines."""

from collections import Counter
from csv import DictReader
from hashlib import sha256
from pathlib import Path

from flint import ctx, fmpz
from gmpy2 import powmod


LOW, HIGH = 332_192_807, 536_838_145
WIDTH = 8192


def lines():
    members, centers = set(), set()
    count = 0
    with Path(__file__).with_name("prime_thirteen.csv").open(newline="") as source:
        for row in DictReader(source):
            start, stop, step = int(row["first"]), int(row["last"]), int(row["step"])
            run = range(start, stop+1, step)
            assert len(run) == int(row["length"]) >= 13 and run[-1] == stop <= HIGH
            # A maximal run contributes one window for every possible middle.
            members.update(run)
            centers.update(run[6:-6])
            count += len(run)-12
    assert count == 596 and all(fmpz(x).is_prime() for x in members)
    return members, centers


def excluded(p):
    if p % 4 == 3 and fmpz(2*p+1).is_prime():
        assert pow(2, p, 2*p+1) == 1
        return True
    return False


def control(p, unavailable):
    block = p//WIDTH
    for gap in range(4, WIDTH, 4):
        for x in (p-gap, p+gap):
            if LOW <= x <= HIGH and x//WIDTH == block and x not in unavailable:
                if fmpz(x).is_prime() and not excluded(x):
                    return x
    raise ArithmeticError(f"No matching control for {p}")


def first_hit(p):
    for k in range(2, 4097):
        q = 2*k*p+1
        # 2^p = 1 implies 2 is a square since p is odd.
        if q % 8 in (1, 7) and powmod(2, p, q) == 1 and fmpz(q).is_prime():
            assert pow(2, p, q) == 1 and q.bit_length() < p
            return k
    return 0


def main():
    ctx.threads = 1
    members, centers = lines()
    eligible = {x for x in members if LOW <= x <= HIGH}
    retained = sorted(x for x in eligible if not excluded(x))
    print("Eligible and retained", len(eligible), len(retained),
          "middles", len(centers & eligible), len(centers.intersection(retained)))
    unavailable = members.copy()
    pairs = []
    for p in retained:
        c = control(p, unavailable)
        unavailable.add(c)
        pairs.append((p, c))

    result = sha256()
    all_pairs, middle_pairs = Counter(), Counter()
    for p, c in pairs:
        k, j = first_hit(p), first_hit(c)
        result.update(f"{p},{c},{k},{j}\n".encode("ascii"))
        key = (bool(k), bool(j))
        all_pairs[key] += 1
        if p in centers:
            middle_pairs[key] += 1
    for label, counts in (("All", all_pairs), ("Middles", middle_pairs)):
        both = counts[True, True]
        print(label, "pairs, hits on line, hits on control, both, neither",
              counts.total(), both+counts[True, False], both+counts[False, True],
              both, counts[False, False])
    print("Paired digest", result.hexdigest())


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable verification checks")
    main()
