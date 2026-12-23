"""Build the independent lattice census and digest each live board in order."""

from hashlib import sha256
from math import isqrt
from pathlib import Path
from subprocess import PIPE, Popen, run
from sys import argv
from tempfile import TemporaryDirectory


def eligible(values):
    """List simple prime divisors by visiting ordinary integer multiples."""
    first, last = min(values), max(values)
    limit = isqrt(last)
    composite = bytearray(limit + 1)
    cofactor = {a: a for a in values}
    simple = {a: [] for a in values}
    for p in range(2, limit + 1):
        if composite[p]:
            continue
        for b in range(p*p, limit + 1, p):
            composite[b] = 1
        for a in range(first + (-first) % p, last + 1, p):
            if a not in cofactor:
                continue
            if a % (p*p):
                simple[a].append(p)
            while cofactor[a] % p == 0:
                cofactor[a] //= p
    for a, p in cofactor.items():
        if p > 1:
            assert p > limit and a % p == 0 and a % (p*p)
            simple[a].append(p)
    return simple


def certificate(values):
    simple = eligible(values)
    first, last = min(values), max(values)
    active = set(values)
    rounds = []
    order = []
    while active:
        remove = {}
        for a in sorted(active):
            for p in reversed(simple[a]):
                multiples = range(a - (a-first)//p*p, last+1, p)
                if all(b == a or b not in active for b in multiples):
                    remove[a] = p
                    break
        if not remove:
            break
        rounds.append(len(remove))
        order.extend(remove.items())
        active.difference_update(remove)
    return order, rounds, active


def pivots():
    assert certificate([7, 7*11, 11*13])[1] == [1, 1, 1]
    bad = [7, 11, 7*13, 11*13, 17**2]
    assert certificate(bad)[2] == set(bad)
    values = [282601092121 + 30*i for i in range(2053)]
    values.extend(282601092127 + 30*j for j in range(2970))
    order, rounds, active = certificate(values)
    assert not active and len(order) == len(set(values)) == 5023
    assert len({p for a, p in order}) == 5023
    suffix = set()
    digest = sha256()
    first, last = min(values), max(values)
    for a, p in reversed(order):
        assert a % p == 0 and a % (p*p) != 0 and p > 5
        assert suffix.isdisjoint(range((first+p-1)//p*p, last+1, p))
        suffix.add(a)
        digest.update(f"{a} {p}\n".encode("ascii"))
    assert suffix == set(values)
    print("rounds", rounds, "reverse certificate sha256", digest.hexdigest())


def census(binary):
    bitmap = bytearray(2053 * 2970)
    with Popen([binary], stdout=PIPE) as proc:
        print("bits primes hits first live x_min x_max x_over x_excess "
              "y_min y_max y_over y_excess sha256")
        for bits in (32, 36, 38, 39, 40):
            line = proc.stdout.readline().decode().strip()
            row = [int(field) for field in line.split()]
            assert len(row) == 13 and row[0] == bits
            if bits == 40:
                assert row[1] == 19588
            count = proc.stdout.readinto(bitmap)
            assert count == len(bitmap)
            assert bitmap.count(0) == row[3] and bitmap.count(1) == row[4]
            print(line, sha256(bitmap).hexdigest())
        assert proc.stdout.read(1) == b"" and proc.wait() == 0


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable census assertions")
    if argv[1:] == ["--pivots"]:
        pivots()
        raise SystemExit
    with TemporaryDirectory() as directory:
        target = Path(directory) / "lattice"
        run(["clang++", "-std=c++17", "-O3", "-mcpu=native", "-ffp-contract=off",
             "-fno-math-errno", Path(__file__).with_suffix(".cpp"), "-o", target],
            check=True)
        census(target)
