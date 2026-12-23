"""Exhaust all primitive power-of-two slopes across the sieved exponent window."""
from math import isqrt
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
from time import monotonic

from flint import fmpz

from principal_window import FIRST, FINAL_CUTOFF, prime_table, progression


LAST = 3*FIRST-2
MAX_SHIFT = 48_105
BLOCK = 24


def denominator(j, high):
    return (high << j) + 6-high


def order_limit(j, high):
    return LAST-j if high == 5 else LAST+j


def candidate_shifts(primes):
    assert 5**100_000 < (1 << 232_193)
    first_impossible = MAX_SHIFT+2
    assert first_impossible*(first_impossible-1)*100_000 > 232_193*(LAST+2*first_impossible)
    size = (MAX_SHIFT+1)//2
    masks = {high: bytearray([1])*size for high in (1, 5)}
    for q in primes[3:]:
        hit = progression(1, q)
        if not hit:
            continue
        first, period = hit
        for high, offset in ((5, first), (1, (-first-1) % period)):
            if offset < size:
                assert denominator(2*offset+1, high) % q == 0
                masks[high][offset::period] = bytes(1+(size-1-offset)//period)
    return [(2*i+1, high) for high, mask in masks.items() for i, live in enumerate(mask) if live]


def short_order(d, bound):
    """Independent baby steps and giant steps on the small shifts."""
    width = isqrt(bound)+1
    babies = {}
    x = 1
    for i in range(width):
        if i and x == 1:
            return i
        babies[x] = i
        x = (2*x) % d
    inverse = pow(x, -1, d)
    y = inverse
    for k in range(1, bound//width+1):
        if y in babies:
            answer = k*width+babies[y]
            return answer if answer <= bound else 0
        y = y*inverse % d
    return 0


def native(shifts):
    flags = subprocess.check_output(["pkg-config", "--cflags", "--libs", "gmpxx"],
                                    text=True).split()
    with TemporaryDirectory() as tmp:
        executable = str(Path(tmp)/"order")
        source = Path(__file__).with_suffix(".cpp")
        args = ["c++", "-std=c++17", "-O3", "-Wall", "-Wextra"]
        for flag in flags:
            if flag.startswith("-I"):
                args.extend(["-isystem", flag[2:]])
            else:
                args.append(flag)
        subprocess.run([*args, str(source), "-o", executable], check=True)
        data = "".join(f"{j} {high} {order_limit(j, high)}\n" for j, high in shifts)
        start = monotonic()
        result = subprocess.check_output([executable], input=data, text=True)
        print("native seconds", round(monotonic()-start, 3), flush=True)
    blocks = replays = 0
    found = {}
    for row, (j, high) in zip(result.splitlines(), shifts, strict=True):
        shift, top, multiple, steps, lifted, low = map(int, row.split())
        assert (shift, top) == (j, high)
        blocks += steps
        replays += lifted
        d = fmpz(denominator(j, high))
        # Check every final native residue independently by binary exponentiation.
        assert int(pow(fmpz(5), BLOCK*steps, d) % (1 << 64)) == low
        limit = order_limit(j, high)
        if multiple:
            assert 1 <= multiple <= limit and pow(fmpz(2), multiple, d) == 1
            order = multiple
            for p, _ in fmpz(multiple).factor():
                while order % int(p) == 0 and pow(fmpz(2), order//int(p), d) == 1:
                    order //= int(p)
            found[j, high] = order
        else:
            last_b = limit//j if high == 5 else (limit+j-1)//j
            assert (steps-1)*BLOCK < last_b <= steps*BLOCK
    print("macro steps, low-limb lifts", blocks, replays)
    return found


def main():
    primes = prime_table(FINAL_CUTOFF)
    shifts = candidate_shifts(primes)
    print("denominators surviving the small-prime screen",
          {h: sum(high == h for _, high in shifts) for h in (1, 5)}, flush=True)
    large = [(j, high) for j, high in shifts if j >= 128]
    found = native(large)
    for j, high in shifts:
        if j < 128:
            order = short_order(denominator(j, high), order_limit(j, high))
            if order:
                found[j, high] = order
    print("bounded orders (j, high), order", found)
    accepted = []
    for (j, high), period in sorted(found.items()):
        d = denominator(j, high)
        residue = j if high == 5 else -j
        first = FIRST + (residue-FIRST) % period
        if first % 2 == 0:
            first += period
        step = period if period % 2 == 0 else 2*period
        assert first % 2 and step % 2 == 0
        matches = 0
        for m in range(first, LAST+1, step):
            assert (1+5*pow(2, m, d)) % d == 0
            matches += 1
            if all((1+5*pow(2, m, p)) % p for p in primes):
                accepted.append((m, d))
        print("divisor bits, matches", d.bit_length(), matches)
    print("new survivors with a factor", accepted)


if __name__ == "__main__":
    main()
