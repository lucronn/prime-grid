"""Time public slices and check entire small wheel populations independently."""

from math import gcd, isqrt, prod
from random import Random
from subprocess import PIPE, run
from sys import argv
from time import process_time

from flint import fmpz


def tape(rows, seed):
    rng = Random(seed)
    shifts = []
    trials = 0
    for _ in range(rows-1):
        while True:
            trials += 1
            q = (1<<60) + 2*rng.getrandbits(59)+1
            if fmpz(q).is_prime():
                break
        u = rng.getrandbits(192) % q
        shifts.append((q, u, rng.getrandbits(48)))
    assert trials <= 80*rows
    return shifts, trials


def pilot(binary, rows, seed, *args):
    start = process_time()
    shifts, trials = tape(rows, seed)
    words = "".join(f"{q} {u} {v}\n" for q, u, v in shifts)
    print("rows, trials, tape generation seconds", rows, trials, process_time()-start)
    tests = {}
    if not args:
        tests, probes = reference(shifts)
        words += probes
    output = run([binary, *map(str, args)], input=words, text=True, check=True,
                 stdout=PIPE)
    return tests, output.stdout


def reference(shifts):
    # A direct full-integer check on the toy population. One prime product
    # per band, no modular row updates, approximation of carries or truncation.
    flags = bytearray([1])*(2**20+1)
    flags[0:2] = bytes(2)
    for p in range(2, isqrt(len(flags)-1)+1):
        if flags[p]:
            flags[p*p::p] = bytes((len(flags)-1-p*p)//p+1)
    wheel = prod(i for i in range(2, 33) if flags[i])
    assert wheel == 200_560_490_130
    limit = 2**128
    starts = [limit//2+37]
    for q, u, jitter in shifts:
        starts.append((starts[-1]+limit*u//q+jitter) % limit)
    values = [1+wheel*(start+2*j*limit+i)
              for j, start in enumerate(starts) for i in range(32)]
    assert len(values) == len(set(values)) == 512
    result = {}
    bottom = 32
    mask = 0
    for exponent in (8, 12, 16, 20):
        top = 2**exponent
        primes = [p for p in range(bottom+1, top) if flags[p]]
        while len(primes) > 1:
            primes = [a*b for a, b in zip(primes[::2], primes[1::2])] + (
                primes[-1:] if len(primes) % 2 else [])
        marked = sum(1<<i for i, value in enumerate(values) if gcd(value, primes[0]) > 1)
        result[exponent] = ((marked & ~mask).bit_count(), mask | marked)
        mask |= marked
        bottom = top
    # Move the origin of the toy grid to put a public strike on each row.
    # Compare all output bits, including the first and last column.
    probes = []
    for bits in (32, 35, 36, 39, 40):
        p = 1 << bits
        for j in range(len(starts)):
            p -= 1
            while not fmpz(p).is_prime():
                p -= 1
            target = 32*j+(31 if j % 2 else 0)
            anchor = (values[0]-values[target]) % p
            mask = sum(1<<i for i, value in enumerate(values) if (value-values[target]) % p == 0)
            result[p] = (mask.bit_count(), mask)
            probes.append(f"{p} {anchor}\n")
    return result, "".join(probes)


def checks(binary):
    for seed in (11, 73):
        expected, out = pilot(binary, 16, seed)
        rows = {}
        for line in out.splitlines():
            label, exponent, count, packed = line.split()
            assert label == ("mini" if int(exponent) < 32 else "slice")
            rows[int(exponent)] = (int(count), int.from_bytes(bytes.fromhex(packed), "little"))
        assert rows == expected
        print("seed, mask bits checked, new marks in four bands", seed, 512*len(rows),
              [rows[k][0] for k in (8, 12, 16, 20)])


if __name__ == "__main__":
    if len(argv) == 2:
        checks(argv[1])
    else:
        bits, rows, width, sample = map(int, argv[2:])
        assert rows*width == 25_165_824
        _, out = pilot(argv[1], rows, 20261220, bits, rows, width, sample)
        print(out, end="")
