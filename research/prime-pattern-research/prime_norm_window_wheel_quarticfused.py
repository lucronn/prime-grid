"""Verify two grouped CRT sums and the bounded fused five-field implementation."""

from collections import Counter
from itertools import product
from math import prod
from pathlib import Path
from random import Random
from statistics import median
from subprocess import run

from prime_norm_window_wheel_quarticnine import ORDER, ROWS, WORD, q, scan
from prime_norm_window_wheel_quarticweighted import cases, words


PROGRAM = Path("/tmp")/Path(__file__).stem
BASE = WORD-1-(4 << 32)
STEP = 18 << 32
MASK = 2**320-1


def parameters(row):
    primes = [p for p, roots in row]
    nodes = [(BASE-p)//STEP for p in primes]
    assert all(BASE-STEP*j == p for j, p in zip(nodes, primes))
    assert 0 <= min(nodes) and max(nodes) <= 41448 and nodes == sorted(nodes)
    i, j, k, a, b = nodes
    pair = a+b, a*b
    triple = i+j+k, i*j+i*k+j*k, i*j*k
    assert pair[1] < 2**31 and triple[1] < 2**33 and triple[2] < 2**47
    qa = BASE**2-BASE*STEP*pair[0]+STEP**2*pair[1]
    qc = BASE**3-BASE**2*STEP*triple[0]+BASE*STEP**2*triple[1]-STEP**3*triple[2]
    assert qa == prod(primes[3:]) and qc == prod(primes[:3])
    table = {}
    for h, g, d in product(range(2), range(3), range(3)):
        table[h, g, d] = (h*WORD**2*qc+g*WORD**3*qa-(h+g+d)*qa*qc) & MASK
    return nodes, pair, triple, table


def grouped(c, rank, params, stats, desired=None):
    nodes, pair, triple, table = params
    i, j, k, a, b = nodes
    s = sum(c[:3])
    t = (j+k)*c[0]+(i+k)*c[1]+(i+j)*c[2]
    u = j*k*c[0]+i*k*c[1]+i*j*c[2]
    triple_sum = s*BASE**2-BASE*STEP*t+STEP**2*u
    pair_sum = BASE*(c[3]+c[4])-STEP*(b*c[3]+a*c[4])
    h, low_a = divmod(pair_sum, WORD**2)
    g, low_c = divmod(triple_sum, WORD**3)
    state = h, g, rank-h-g
    if desired is not None:
        assert state == desired
    stats["table", state] += 1
    x = low_a*BASE**3-(low_a*triple[0])*BASE**2*STEP
    x += (low_a*triple[1])*BASE*STEP**2-(low_a*triple[2])*STEP**3
    x += low_c*BASE**2-(low_c*pair[0])*BASE*STEP+(low_c*pair[1])*STEP**2
    x = (x+table[state]) & MASK
    return x-2**320 if x >= 2**319 else x


def channel(row, v, t, rng):
    p, roots = row[-1]
    x = t*roots[0]%p
    root = q.exact_root(p, ORDER, (2, 3))
    n, a = 18, 2557
    e = [(i*a+n-1)//n for i in range(8*n)]
    digits = [rng.randrange(-2**141, 2**141) for _ in range(4*n)]
    baseline = q.mini_channel(p, root, ORDER, n, a, x, digits, e)
    reduced = [d*pow(WORD, -1, p)%p for d in digits]
    shifted = q.mini_channel(p, root, ORDER, n, a, x, reduced, e)
    assert baseline == [z*WORD**2%p for z in shifted] and baseline != shifted
    raw = q.old.raw(digits, e)
    assert baseline == [sum(c*pow(x, j-2, p) for j, c in enumerate(raw[i::n]))%p
                        for i in range(n)]
    assert (x**4+t*x**3+v*x*x+1)%p == 0


def fixtures(row, rng, stats):
    params = parameters(row)
    stats["high E2"] += params[2][1] >= 2**32
    stats["short E3"] += params[2][2] < 2**32
    primes = [p for p, roots in row]
    capacity = prod(primes)
    weights = [pow(capacity//p, -1, p) for p in primes]
    inv = [pow(WORD, -1, p) for p in primes]
    limit, correction, incoming = 2**313-1, 2**152-1, 2**176-1
    records, answers = [], []

    def add(value, w, scale, top, carry, desired=None, supplied=None):
        c = [value*weight%p for p, weight in zip(primes, weights)]
        if supplied is not None:
            assert c == supplied
        rank = (sum(c)+WORD//2)//WORD
        assert sum(y*(capacity//p) for y, p in zip(c, primes))-rank*capacity == value
        assert grouped(c, rank, params, stats, desired) == value
        stats["rank", rank] += 1
        z = scale*(value+top)+carry
        nxt, digit = divmod(z+2**(w-1), 2**w)
        digit -= 2**(w-1)
        assert abs(nxt) < 2**176
        images = [digit*u%p for p, u in zip(primes, inv)]
        records.append(c+words(top, 3)+words(carry, 3)+[w, scale])
        answers.append(words(value, 5)+words(digit, 3)+words(nxt, 3)+images)

    for i in range(36):
        add(rng.randint(-limit, limit), 140+i%4, 1, rng.randint(-correction, correction),
            rng.randint(-incoming, incoming))
    for w, scale, sign in product(range(140, 144), (1, 3, 6), (-1, 1)):
        add(sign*limit, w, scale, sign*correction, sign*incoming)
        add(sign*correction, w, scale, -sign*correction, sign*2**(w-1))
    for sign in (-1, 1):
        for z in (0, 1, WORD-1, WORD, WORD**2-1, WORD**2, 2**142-1, 2**142):
            add(sign*z, 143, 1, 0, 0)
    for h, g, d in product(range(2), range(3), range(3)):
        delta = (1, 256, 511)[d]
        c = [p*(512*g+delta)//1536 for p in primes[:3]]
        c.extend(p*(512*h+delta)//1024 for p in primes[3:])
        value = sum(y*(capacity//p) for y, p in zip(c, primes))-(h+g+d)*capacity
        assert abs(value) <= limit
        add(value, 143, 1, 0, 0, (h, g, d), c)
    outside = -(capacity//2)
    c = [outside*u%p for p, u in zip(primes, weights)]
    bad = sum(y*(capacity//p) for y, p in zip(c, primes))-((sum(c)+WORD//2)//WORD)*capacity
    assert bad == outside+capacity
    stats["outside"] += 1
    header = [5]+primes[:3]+[len(records)]+primes[3:]
    return [header]+records, answers


def process(payload, expected, timed, *, program=PROGRAM, groups=False):
    data = "\n".join(" ".join(map(str, row)) for row in payload)+"\n"
    for instrument in (True, False):
        command = [str(program)+("-ub" if instrument else "")]
        if groups:
            command.append("groups")
        timing = timed and not instrument
        if timing:
            command.append("compare")
        result = run(command, input=data, text=True, capture_output=True, timeout=12)
        if result.returncode:
            print(result.stderr[:600])
            result.check_returncode()
        lines = result.stdout.splitlines()
        assert len(lines) == len(expected)+(12 if timing else 0)
        for i, truth in enumerate(expected):
            assert list(map(int, lines[i].split())) == truth, (instrument, i, lines[i], truth)
        if timing:
            timings = []
            for line in lines[len(expected):]:
                tag, passes, *values = line.split()
                assert tag == "threeway" and len(values) == 6
                assert len(set(values[3:])) == (1 if groups else 3)
                timings.append([int(t)*65536/(1e6*int(passes)) for t in values[:3]])
            if groups:
                return timings
            print("estimated loop ms, pair triple five")
            for row in timings:
                print(*(round(x, 4) for x in row))
            for control in (0, 1):
                diff = [row[2]-row[control] for row in timings]
                print("control, median, pooled, min/max delta, five wins", control,
                      *(round(x, 5) for x in (median(diff), sum(diff)/12, min(diff), max(diff))),
                      sum(x < 0 for x in diff))


def run_checks(rows):
    rng = Random(20261220384)
    stats = Counter()
    fields = scan(ORDER, rows, 5, -1, range(80000))
    assert len(fields) == 2*len(rows)
    controls, control_truth = [], []
    payload, expected = [], []
    count = 0
    v = max(rows)
    for w, size in ((27, 2), (64, 3)):
        control = q.split_catalog(w, [v], count=size, attempts=12000, limit=512)[v]
        data, answers = cases(control, v, rng, Counter())
        controls.extend(data)
        control_truth.extend(answers)
    for index, ((v, t), row) in enumerate(sorted(fields.items()), 1):
        channel(row, v, t, rng)
        data, answers = fixtures(row, rng, stats)
        payload.extend(data)
        expected.extend(answers)
        count += len(answers)
        if index == len(fields):
            payload.extend(controls)
            expected.extend(control_truth)
        if index == len(fields) or index%40 == 0:
            process(payload, expected, index == len(fields))
            payload.clear()
            expected.clear()
    tables = {key[1]: value for key, value in stats.items()
              if isinstance(key, tuple) and key[0] == "table"}
    assert len(tables) == 18
    print("five cases per build, shifted coefficients, table states", count, len(fields)*18, len(tables))
    print("rank counts", [stats["rank", i] for i in range(6)])
    print("high E2, short E3, bad lifts", stats["high E2"], stats["short E3"], stats["outside"])


if __name__ == "__main__":
    run_checks(ROWS)
