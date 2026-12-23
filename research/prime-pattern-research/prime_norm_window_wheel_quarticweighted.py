"""Cross-check preweighted CRT and time equally sized input-residue batches."""

from collections import Counter
from itertools import product
from math import prod
from pathlib import Path
from random import Random
from statistics import median
from subprocess import run

from flint import nmod_mat

from prime_norm_window_wheel_quartictriple import ROWS, WORD, q


PROGRAM = Path("/tmp")/Path(__file__).stem


def words(x, size):
    return [(x >> (64*i)) % WORD for i in range(size)]


def weighted_square(fields, v, rng):
    n, a = 4, 321
    e = [(a*j+n-1)//n for j in range(8*n)]
    d = [rng.randrange(-2**78, 2**78) for _ in range(4*n)]
    raw = q.old.raw(d, e)
    t = q.high_sign(v, a%2)
    expected = [q.dot(q.row(w, t, v), raw[i::n]) for w in q.IDENTITY for i in range(n)]
    capacity = prod(p for p, *_ in fields)
    results = []
    for p, order, root, values in fields:
        roots = [t*x%p for x in values]
        channels = [q.mini_channel(p, root, order, n, a, x, d, e) for x in roots]
        matrix = nmod_mat([[x**j%p for j in range(4)] for x in roots], p)
        weight = pow(capacity//p, -1, p)
        scaled = nmod_mat([[(int(z)*weight)%p for z in row] for row in matrix.inv().tolist()], p)
        images = [int(z) for z in (scaled*nmod_mat(channels, p)).entries()]
        assert images == [value*weight%p for value in expected]
        results.append(images)
    return list(zip(expected, zip(*results)))


def cases(fields, v, rng, stats):
    primes = [p for p, *_ in fields]
    triple = len(primes) == 3
    modulus = prod(primes)
    weights = [pow(modulus//p, -1, p) for p in primes]
    bound = 2**189-1 if triple else modulus-1
    correction = 2**91-1 if triple else 2**67-1
    incoming = 2**113-1 if triple else 2**87-1
    bits = (79, 80, 81) if triple else (52, 53, 54)
    rows = []
    truth = []

    def add(value, w, scale, top, carry, supplied=None):
        c = [value*weight%p for p, weight in zip(primes, weights)]
        if supplied is not None:
            assert tuple(c) == supplied
        numerator = sum(y*(modulus//p) for y, p in zip(c, primes))
        assert numerator%modulus == value%modulus
        rank = (numerator-value)//modulus
        if triple:
            short = (sum(c)+WORD//2)//WORD
            assert short == rank
            stats["triple rank "+str(rank)] += 1
            stats["bad weights"] += any(y != value%p for y, p in zip(c, primes))
        else:
            assert (sum(c)-rank)%2 == value%2
            stats["pair rank "+str(rank)] += 1
        z = scale*(value+top)+carry
        next_carry, digit = divmod(z+(1 << (w-1)), 1 << w)
        digit -= 1 << (w-1)
        out = [digit%p for p in primes]
        if not triple:
            c.append(0)
            out.append(0)
        rows.append(c+[w, scale, value%2]+words(top, 2)+words(carry, 2))
        truth.append(words(value, 3)+words(digit, 2)+words(next_carry, 2)+out)

    for i in range(192//len(primes)):
        add(rng.randint(-bound, bound), bits[i%3], 1, rng.randint(-correction, correction),
            rng.randint(-incoming, incoming))
    for i, (w, scale, sign) in enumerate(product(bits, (1, 3, 6), (-1, 1))):
        add(sign*bound, w, scale, (-1)**i*correction, sign*incoming)
        add(0, w, scale, 0, sign*(1 << (w-1)))
    if triple:
        for x, weights_at_x in weighted_square(fields, v, rng):
            add(x, 80, 1, 0, 0, weights_at_x)
            stats["interpolated"] += 1
        x = -(modulus//2)
        c = [x*y%p for y, p in zip(weights, primes)]
        estimated = (sum(c)+WORD//2)//WORD
        lifted = sum(y*(modulus//p) for y, p in zip(c, primes))-estimated*modulus
        assert lifted == x+modulus
        stats["out-of-range failure"] += 1
    header = [len(primes)]+primes+([] if triple else [0])+[len(rows)]
    return [header]+rows, truth


def run_checks():
    rng = Random(20261220381)
    stats = Counter()
    pair = q.split_catalog(27, ROWS)
    triple = q.split_catalog(64, ROWS, count=3, attempts=12000, limit=512)
    payload, expected = [], []
    for v in ROWS:
        for fields in (pair[v], triple[v]):
            rows, answers = cases(fields, v, rng, stats)
            payload.extend(" ".join(map(str, row)) for row in rows)
            expected.extend(answers)
    data = "\n".join(payload)+"\n"
    print("cases", len(expected), dict(stats))
    for args in ([str(PROGRAM)+"-ub"], [str(PROGRAM), "paired"]):
        process = run(args, input=data, text=True, capture_output=True, timeout=15)
        if process.returncode:
            print(process.stderr[:1200])
            process.check_returncode()
        lines = process.stdout.splitlines()
        assert len(lines) == len(expected)+(12 if len(args) == 2 else 0)
        for index, answer in enumerate(expected):
            assert list(map(int, lines[index].split())) == answer, (index, lines[index], answer)
        print("matched", args[0], len(expected))
    timings = []
    for line in lines[len(expected):]:
        tag, passes, a, b, check_a, check_b = line.split()
        assert tag == "timing" and check_a != check_b
        # 192 field words per sample versus 12,582,912 per full square.
        factor = (65536/int(passes))/1e6
        timings.append((int(a)*factor, int(b)*factor))
    for subset in (timings, timings[::2], timings[1::2]):
        first, second = zip(*subset)
        delta = [b-a for a, b in subset]
        print("pairs, pair ms, triple ms, median delta, min, max, wins", len(subset),
              *(round(x, 6) for x in (median(first), median(second), median(delta),
                                       min(delta), max(delta))), sum(d < 0 for d in delta))


if __name__ == "__main__":
    run_checks()
