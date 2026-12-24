"""Replay the signed carry on complete reduced Euler tests and target bit streams."""

from argparse import ArgumentParser
from hashlib import sha256
from math import gcd
from pathlib import Path
from tempfile import TemporaryDirectory
from time import perf_counter, process_time

from gmpy2 import mpz, powmod

from gfn_family_four_sign_connected import TARGET, extract
from gfn_family_four_sign_host import FIELDS, invoke
from gfn_family_four_sign_interval import U, grid, power, programs, unit, verify_bounds
from gfn_family_four_sign_match import targets


WIDTH = 1584
SPAN = 1 << 20
SOURCE = Path(__file__).with_name("gfn_family_four_sign_connected.cpp")


def prepare(case, n, prefix):
    x, y, k, sign = case
    generator = power.components(x, y, 2*n)[power.SIGNS.index(-sign)]
    u, v, modulus = generator
    assert gcd(u, v) == gcd(3*U, modulus) == 1 and modulus % 12 == 5
    if prefix:
        shift, exponent = extract(case, TARGET, SPAN+192, SPAN, WIDTH)
        assert (shift, exponent) == extract(case, TARGET, SPAN+320, SPAN, WIDTH)
        assert shift > SPAN and exponent.bit_length() == SPAN+1
    else:
        exponent = (modulus-1)//2
    bits = bin(exponent)[3:]
    count, first = divmod(len(bits), WIDTH)
    assert 0 < first < WIDTH and 2 <= count < WIDTH-1
    if prefix:
        assert (count, first) == (661, 1552)
    text, check, (ops,) = programs((*case, n), first, WIDTH, count, bits, styles=("decorated",))
    assert check == exponent
    print("Prepared n, k, updates, first, interiors, checks, bits digest",
          n, k, len(bits), first, count, ops, sha256(bits.encode()).hexdigest(), flush=True)
    return text, (case, n, generator, exponent, bits, first, ops)


def scaled_value(digits, radix, k):
    """Evaluate consecutive pairs first, then repeatedly square the radix."""
    a, b = map(mpz, radix)
    values = [(mpz(x), 0) for x in power.shift(digits, 1)]
    while len(values) > 1:
        values = [(l+a*r+2*b*s, m+b*r+a*s)
                  for (l, m), (r, s) in zip(values[::2], values[1::2], strict=True)]
        a, b = a*a+2*b*b, 2*a*b
    (c, d), = values
    h, j = unit(k)
    return c*h+2*d*j, c*j+d*h


def decode(digits, case, generator):
    x, y, k, _ = case
    value = scaled_value(digits, grid.eighth(x, y), k)
    u, v, modulus = generator
    # gcd(u,v) = 1 identifies S with -u/v modulo the norm here.
    residue = (value[0]-value[1]*u*powmod(v, -1, modulus))*powmod(U, -1, modulus) % modulus
    assert power.agrees(value, generator, U*residue)
    return residue


def verify(samples, experiment, euler):
    case, n, generator, exponent, bits, first, _ = experiment
    p = mpz(generator[2])
    values = [decode(row, case, generator) for row in samples]
    chunks = [int(bits[:first], 2)]
    chunks.extend(int(bits[i:i+WIDTH], 2) for i in range(first, len(bits), WIDTH))
    assert len(values) == len(chunks) and all(len(row) == n for row in samples)
    assert values[0] == powmod(3, (1 << first)+chunks[0], p)
    assert values[-1] == powmod(values[-2], 1 << WIDTH, p)*powmod(3, chunks[-1], p) % p
    # A third direct equation, independent of the two compiled row programs.
    acc, correction = mpz(1), chunks[0]
    for sample, chunk in zip(values[:-1], chunks[1:], strict=True):
        acc = powmod(acc, 4, p)*sample % p
        correction = 4*correction+chunk
    seed = (1 << (first+2*(len(chunks)-1)))+correction
    extra = powmod(3, seed, p)
    power_of_acc = (1 << WIDTH)-4
    assert powmod(acc, power_of_acc, p)*extra % p == values[-1]
    # Triple the final interior sample, leaving the intended bits alone.
    assert powmod(3*acc % p, power_of_acc, p)*extra % p != values[-1]
    if len(bits) < SPAN:
        assert values[-1] == powmod(3, mpz(exponent), p)
        assert euler == int(values[-1] == p-1)
    else:
        assert euler is None
    print("Verified n, k, samples, full Euler result (1 pass, 0 reject, None prefix), residue digest",
          n, case[2], len(values), euler, sha256(values[-1].digits(16).encode()).hexdigest())


def report(samples, clocks, ticks, experiment):
    case, n, _, _, bits, first, _ = experiment
    passed = True
    for col, name, scale in ((0, "CPU", ticks), (1, "wall", 10**9)):
        init, plan, warmup, draws, checks, decode_time, verdict, r0, r1 = clocks[col::2]
        assert warmup == 0
        common = init+plan+draws+checks+decode_time+verdict
        pairs = [row[col::2] for row in samples]
        old, new = map(sum, zip(*pairs, strict=True))
        visits = old+common+r0, new+common+r1
        wins = sum(b < a for a, b in pairs)
        orders = []
        for offset in (case[2]-1, 2-case[2]):
            a, b = map(sum, zip(*pairs[offset::2], strict=True))
            orders.append(100*(1-b/a))
        saving = 100*(1-visits[1]/visits[0])
        passed &= 10*wins >= 9*len(pairs) and min(orders) > 0 and saving >= 10
        assert len(bits) == first+WIDTH*(len(pairs)-1)
        print(name, n, case[2], "chunks, wins, primary times, charged times, savings %, both orders, charged %",
              len(pairs), wins, *(f"{x/scale:.9f}" for x in (old, new, *visits)),
              *(f"{x:.6f}" for x in (100*(1-new/old), *orders, saving)))
        print(name, "setup plan draws checks decode verdict restores",
              *(f"{x/scale:.9f}" for x in (init, plan, draws, checks, decode_time, verdict, r0, r1)))
    return passed


def collect(lines, ticks, experiment):
    case, n, _, _, bits, first, ops = experiment
    k = case[2]
    tag, size, weight, active = next(lines).split()
    # The initial uncarried seed is scaled by U, a multiple of the first field.
    assert tag == "start" and (int(size), int(weight), int(active)) == (n, k, 0)
    samples, timings = [], []
    for i, pos in enumerate(range(first, len(bits)+1, WIDTH)):
        if pos < len(bits):
            tag, at, *digits = next(lines).split()
            assert tag == "sample" and int(at) == pos and len(digits) == n
            samples.append(list(map(int, digits)))
        tag, index, lead, other, *data = next(lines).split()
        expected = (i+k-1) % 2
        assert tag == "block" and int(index) == i and (int(lead), int(other)) == (expected, 1-expected)
        timings.append(list(map(int, data)))
        assert len(data) == 4 and min(timings[-1]) > 0
    euler = None
    if len(bits) < SPAN:
        tag, value = next(lines).split()
        assert tag == "euler" and value in ("0", "1")
        euler = int(value)
    tag, *digits = next(lines).split()
    assert tag == "endpoint" and len(digits) == n
    samples.append(list(map(int, digits)))
    tag, squares, products, *times = next(lines).split()
    assert tag == "checked" and (int(squares), int(products)) == ops and len(times) == 18
    passed = report(timings, list(map(int, times)), ticks, experiment)
    before = process_time()
    verify(samples, experiment, euler)
    print("Independent integer verification CPU", round(process_time()-before, 6), flush=True)
    return passed


def run(binary, jobs, check=False, prefix=False):
    prepared = []
    for case, n in jobs:
        start, wall = process_time(), perf_counter()
        prepared.append(prepare(case, n, prefix))
        print("Preparation CPU, wall", round(process_time()-start, 6), round(perf_counter()-wall, 6))
    data = " ".join(map(str, FIELDS))+f"\n0 {len(prepared)}\n"+"".join(t for t, _ in prepared)
    lines = iter(invoke(SOURCE, binary, data, check, ("--carry", "--span")))
    tag, ticks = next(lines).split()
    assert tag == "clock"
    outcomes = [collect(lines, int(ticks), exp) for _, exp in prepared]
    assert list(lines) == ["controls 0 0 0"]
    if not check:
        print("Timing gate", outcomes)
    return all(outcomes)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic checks")
    cli = ArgumentParser(description=__doc__)
    mode = cli.add_mutually_exclusive_group()
    mode.add_argument("--check-only", action="store_true", help="64-word controls only")
    mode.add_argument("--prefix", type=int, choices=(1, 2), help="Run one full target stream on a reduced ring")
    args = cli.parse_args()
    verify_bounds()
    one, two = list(targets())[1:]
    assert one[2] == 1 and two[2] == 2
    with TemporaryDirectory() as folder:
        binary = Path(folder)/"span"
        if args.prefix:
            job = (one, 512) if args.prefix == 1 else (two, 1024)
            if not run(binary, [job], prefix=True):
                raise SystemExit("The target-stream comparison missed its timing threshold")
        else:
            run(binary, [(one, 64), (two, 64)], check=True)
            if not args.check_only:
                jobs = [(one, 128), (two, 128), (one, 256), (two, 256), (one, 512)]
                if not run(binary, jobs):
                    raise SystemExit("A complete reduced test missed its timing threshold")
