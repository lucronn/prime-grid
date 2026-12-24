"""Run an actual mixed interval on a reduced ring and compare both row schedules."""

import argparse
from collections import Counter
from pathlib import Path
from random import Random
from tempfile import TemporaryDirectory
from time import process_time

from gmpy2 import mpz, powmod

from gfn_family_four_sign_host import FIELDS, invoke
from gfn_family_four_sign_match import targets
from gfn_family_four_sign_restart import U, verify_bounds
from gfn_family_four_sign_schedule import bit, cached, direct, plan
from gfn_family_four_sign_units import grid, power, unit


class Program:
    """Input zero is the encoded constant three, followed by seed and interiors."""

    def __init__(self, count):
        self.three = 0
        self.fixed = count+2
        self.steps = []

    def product(self, left, right):
        self.steps.append((left, right, 2))
        return self.fixed+len(self.steps)-1

    def square(self, left, triple):
        self.steps.append((left, -1, int(triple)))
        return self.fixed+len(self.steps)-1

    def compile(self, output):
        """Fuse adjacent operations and keep only simultaneously live temporaries."""
        assert output == self.fixed+len(self.steps)-1
        refs = Counter(src for a, b, _ in self.steps for src in (a, b) if src >= self.fixed)
        slots = {i: i for i in range(self.fixed)}
        slots[-1] = -1
        free = []
        end = self.fixed
        code = []
        for i, (a, b, kind) in enumerate(self.steps):
            value = i+self.fixed
            left, right = slots[a], slots[b]
            assert right >= 0 or kind != 2
            for src in (a, b):
                if src >= self.fixed:
                    refs[src] -= 1
                    if not refs[src] and slots[src] >= 0:
                        free.append(slots[src])
            if value == output or (refs[value] == 1 and self.steps[i+1][0] == value):
                dest = -1
            elif free:
                dest = free.pop()
            else:
                dest = end
                end += 1
            slots[value] = dest
            code.append(f"{left} {right} {kind} {dest}")
        assert sum(refs.values()) == 0
        return f"{end-self.fixed} {len(code)}\n"+"\n".join(code)+"\n"


def reference(ops, samples, correction, row, width, first, count, run):
    """Original direct-row scan, including its undecorated repeated run of ones."""
    seed, acc, *remaining = samples
    for sample in remaining:
        if row:
            acc = ops.square(acc, 0)
        acc = ops.product(acc, sample)
    block = cached(ops, acc, run, 0)
    shift = first+row*count
    copies, tail = divmod(width-row, run)
    factors = {shift: [seed]}
    for i in range(1, copies+1):
        factors.setdefault(width-i*run, []).append(block)
    for j in range(row, row+tail):
        factors.setdefault(j, []).append(acc)
    top = max(max(factors), correction.bit_length()-1)
    value = ops.three if bit(correction, top) else None
    for j in range(top, -1, -1):
        if j < top:
            value = ops.square(value, bit(correction, j))
        for factor in factors.get(j, ()):
            value = factor if value is None else ops.product(value, factor)
    return value


def prepare(case, first, width, count, seed):
    bits = Random(seed).getrandbits(first+count*width)
    stream = format(bits, f"0{first+count*width}b")
    return programs(case, first, width, count, stream)


def programs(case, first, width, count, stream, styles=("reference", "decorated")):
    """Compile the selected checker schedules for the binary exponent suffix."""
    assert len(stream) == first+count*width and set(stream) <= {"0", "1"}
    text = [" ".join(map(str, (*case, first, width, count))), stream]
    chunks = [int(stream[:first], 2)]
    chunks.extend(int(stream[j:j+width], 2) for j in range(first, len(stream), width))
    totals = []
    for style in styles:
        assert style in ("reference", "decorated")
        squares = products = 0
        for row in (0, 1):
            correction = sum(c << (row*(count-i)) for i, c in enumerate(chunks))
            run, s, p = plan(width, first, count, row, style)
            ops = Program(count)
            args = (ops, range(1, count+2), correction, row, width, first, count, run)
            value = reference(*args) if style == "reference" else direct(*args, True)
            code = ops.compile(value)
            actual = sum(kind == 2 for _, _, kind in ops.steps)
            assert actual <= p and len(ops.steps)-actual <= s
            squares += len(ops.steps)-actual
            products += actual
            text.append(code)
        totals.append((squares, products))
    return "\n".join(text)+"\n", (1 << len(stream))+int(stream, 2), totals


def check(case, exponent, digits):
    x, y, k, sign = case
    assert len(digits) == 64
    generator = power.components(x, y, 128)[power.SIGNS.index(-sign)]
    if exponent.bit_length() == (1 << 20)+1:
        value = int(powmod(3, mpz(exponent), generator[2]))*U
    else:
        leading = 1 << (exponent.bit_length()-1)
        seed = powmod(5, mpz(leading), generator[2])
        value = int(seed*powmod(3, mpz(exponent-leading), generator[2]) % generator[2])*U
    a, b = grid.eighth(x, y)
    c, d = power.project(power.shift(digits, 1), [0]*64, a, b)
    u, v = unit(k)
    restored = c*u+2*d*v, c*v+d*u
    assert power.agrees(restored, generator, value)
    assert not power.agrees(restored, generator, value+1)


def run(cases, binary, short, lanes=False, carry=False):
    start = process_time()
    experiments = [prepare(case, 49, 65, 63, 2026122360+i) for i, case in enumerate(cases)]
    if not short:
        experiments.append(prepare(cases[1], 1552, 1584, 661, 2026122367))
    source = Path(__file__).with_suffix(".cpp")
    data = " ".join(map(str, FIELDS))+f"\n{len(experiments)}\n"+"".join(e[0] for e in experiments)
    print("Python preparation CPU", round(process_time()-start, 6))
    flags = ("--lanes",) if lanes else ()
    if carry:
        flags = ("--carry",)
    head, *rows = invoke(source, binary, data, short, flags)
    ticks = int(head.split()[1])
    checks = set()
    before = process_time()
    results = {}
    for line in rows:
        name, idx, *fields = line.split()
        index = int(idx)
        _, exponent, counts = experiments[index]
        if name == "endpoint":
            check(cases[1 if index == 3 else index], exponent, list(map(int, fields)))
            checks.add(index)
        elif name == "primary":
            print("Bits, live interval CPU/wall, included restart and checks CPU/wall",
                  exponent.bit_length()-1, *(round(int(value)/scale, 7)
                  for value, scale in zip(fields, (ticks, 1e9)*3, strict=True)))
        else:
            assert name == "verified"
            trial, mode, s, p, cpu, wall = map(int, fields)
            assert (s, p) == counts[mode]
            if index == 3 and trial:
                results[trial, mode] = cpu/ticks, wall/1e9
    assert checks == set(range(len(experiments)))
    print("Confirmed integer endpoints, short damage controls", len(checks), 18)
    print("Independent integer reference CPU", round(process_time()-before, 6))
    if short:
        return
    assert len(results) == 12
    print("Full row squares and products", experiments[-1][2])
    for clock, label in enumerate(("CPU", "wall")):
        old, new = ([results[t, mode][clock] for t in range(1, 7)] for mode in (0, 1))
        wins = sum(a > b for a, b in zip(old, new, strict=True))
        print(label, "six check pairs, total reference, decorated, saving %, wins",
              *(round(x, 7) for x in (sum(old), sum(new), 100*(1-sum(new)/sum(old)))), wins)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable checks")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check-only", action="store_true")
    primary = parser.add_mutually_exclusive_group()
    primary.add_argument("--lanes", action="store_true", help="Use four signed octets for primary squares")
    primary.add_argument("--carry", action="store_true", help="Use four signed octets and four-column carry")
    args = parser.parse_args()
    verify_bounds()
    cases = list(targets())
    assert len(cases) == 3
    with TemporaryDirectory() as work:
        binary = Path(work)/"interval"
        run(cases, binary, True, args.lanes, args.carry)
        if not args.check_only:
            run(cases, binary, False, args.lanes, args.carry)
