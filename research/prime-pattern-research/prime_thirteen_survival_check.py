"""Independent scalar screens, selections and partial N−1 proofs for the 13-row trial."""

from argparse import ArgumentParser
from hashlib import sha256
from math import isqrt, prod

from flint import ctx, fmpz
from gmpy2 import gcd, mpz, next_prime, powmod
import numpy as np


PANELS = ((8, 49_000_000, 51_322_423, 213), (16, 92_000_000, 94_407_283, 440))
FOLLOWUP = (
    (8, 40_000_000, 42_298_687, 211),
    (8, 44_000_000, 46_308_419, 212),
    (8, 52_000_000, 54_334_151, 214),
    (8, 57_000_000, 59_344_067, 215),
)
POLICIES = ("uniform", "rank", "direct")
OFFSETS = tuple(30_030*r for r in range(-6, 7) if r)
BLOCKS = 128
WIDTH = 1_024


def digest(xs):
    """Hash the selected x values in numerical order, independently of rank."""
    return sha256(np.asarray(sorted(xs), dtype="<u8").tobytes()).hexdigest()


def products(depths):
    primes = [q for q in range(2, max(depths)+1) if all(q % t for t in range(2, isqrt(q)+1))]
    return {limit: mpz(prod(q for q in primes if q <= limit)) for limit in depths}


def freeze(power, start, last, bits, screens):
    depths = tuple(screens)
    followup = 8192 in screens
    region = bits if followup else power
    seed = 202612231830+bits if followup else 202612231810+power
    rng = np.random.Generator(np.random.PCG64(seed))
    raw = []
    survivors = {d: [] for d in depths}
    scores = {d: bytearray() for d in depths[:-1]}
    picks = {d: {name: [] for name in POLICIES} for d in depths[:-1]}
    x = start
    previous = 0
    for _ in range(BLOCKS):
        priorities = {}
        points = {}
        block = {d: [] for d in depths}
        for _ in range(WIDTH):
            x = int(next_prime(x))
            assert fmpz(x).is_prime()
            raw.append(x)
            priority = rng.random()
            n = mpz(2*x)**power + 1
            assert n.bit_length() == bits and n-previous > 2*max(OFFSETS)
            previous = n
            if gcd(n, screens[719]) != 1:
                continue
            block[719].append(x)
            priorities[x] = priority
            points[x] = sum(gcd(n+offset, screens[719]) == 1 for offset in OFFSETS)
            for depth in depths[1:]:
                if gcd(n, screens[depth]) != 1:
                    break
                block[depth].append(x)
        assert len(set(priorities.values())) == len(priorities)
        for depth in depths:
            survivors[depth].extend(block[depth])
        for depth, deeper in zip(depths[:-1], depths[1:], strict=True):
            scores[depth].extend(points[p] for p in block[depth])
            quota = len(block[depth])//4
            uniform = sorted(block[depth], key=priorities.get)
            ranked = sorted(uniform, key=points.get, reverse=True)
            direct = sorted(block[deeper], key=priorities.get)
            picks[depth]["uniform"].extend(uniform[:quota])
            picks[depth]["rank"].extend(ranked[:quota])
            picks[depth]["direct"].extend(direct[:quota])
    assert x == last and len(set(raw)) == BLOCKS*WIDTH
    for name, values in (("raw", raw), *survivors.items()):
        print(region, name, len(values), digest(values))
    selected = {}
    for depth, policies in picks.items():
        prefix = f"{depth}-" if followup else ""
        for name, values in policies.items():
            selected[prefix+name] = values
            print(region, prefix+name, len(values), digest(values))
        print(region, prefix+"scores", len(scores[depth]), sha256(scores[depth]).hexdigest(), flush=True)
    return region, power, survivors[719], set(survivors[depths[-1]]), selected


def prime(x, power):
    """Prove primality using just x^power, or reject by a failed Fermat test or gcd."""
    part = mpz(x)**power
    n = (part << power)+1
    assert part*part > n
    # If t has order x at each prime divisor of n, the order of a there
    # is divisible by x^power. Hence every such divisor exceeds sqrt(n).
    quotient = (n-1)//x
    for a in (2, 5, 7, 11, 13):
        t = powmod(a, quotient, n)
        if powmod(t, x, n) != 1:
            return False
        if t != 1:
            return gcd(t-1, n) == 1
    raise ArithmeticError(f"Missing order witness at x={x}, L={power}")


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--followup", action="store_true", help="Verify only the four fresh L=8 regions.")
    args = parser.parse_args()
    ctx.threads = 1
    screens = products((719, 4096, 8192) if args.followup else (719, 4096))
    panels = FOLLOWUP if args.followup else PANELS
    frozen = [freeze(*panel, screens) for panel in panels]
    for region, power, survivors, extended, picks in frozen:
        positives = {x for x in survivors if prime(x, power)}
        assert positives <= extended
        print(region, "proved", len(positives), digest(positives))
        for name, values in picks.items():
            print(region, name, "hits", len(positives.intersection(values)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable verification checks")
    main()
