"""Independent arithmetic replay for the 64-bit wrapped-sieve dispatch kernel."""

from collections import Counter
from pathlib import Path
from random import Random
from statistics import median
from subprocess import run
from tempfile import TemporaryDirectory

from flint import fmpz

from prime_near_affine_trials import R, WORD, enumerate_hits, minimum, wrap_line
from quadratic_line_stride import strikes


def panels():
    for seed in (2041, 2042):
        rng = Random(seed)
        start, step = rng.randrange(R), rng.randrange(R) | 1
        for j in (50, 58, 60, 62, 16):
            n = 3966000 if j > 16 else 4096
            p, direction = (3*2**(j-2)+1, 2) if seed == 2041 else (2**j-1, -2)
            primes = []
            while len(primes) < 512:
                if p % 8 in (1, 7) and fmpz(p).is_prime():
                    primes.append(p)
                p += direction
            yield seed, j, n, start, step, primes


def call_c(inputs):
    data = []
    for _, _, n, start, step, primes in inputs:
        data.append(str(n))
        for j in range(32):
            a = (start >> (64*j)) % WORD
            b = (step >> (64*j)) % WORD
            data.append(f"{a} {b}")
        data.extend(map(str, primes))
    source = Path(__file__).with_suffix(".c")
    with TemporaryDirectory() as folder:
        binary = str(Path(folder)/"affine")
        run(["clang", "-std=c11", "-O3", "-Wall", "-Wextra", "-Werror",
             str(source), "-o", binary], check=True)
        result = run([binary], text=True, input="\n".join(data)+"\n",
                     capture_output=True, check=True)
    return iter(result.stdout.splitlines())


def verify(line, n, start, step, p, reduced, stats):
    a, b, q = reduced
    values = list(map(int, line.split()))
    assert len(values) == 16 and values[0] != values[1]
    inverse = pow(p, -1, R)
    lift = pow(R, -1, p)
    slope = step*inverse % R
    assert values[6] == slope >> 1976 and values[7] == step*lift % p
    h = values[6] | 1
    shift = n-1 if values[6] & 1 else 0
    i, left, j, right = values[8:12]
    assert (i, left) == minimum(h, h, WORD, n-1)
    assert (j, right) == minimum(-h, -h, WORD, n-1)
    spacing = i+1, j+1, left, right
    scale = pow(2, 166094356, p)
    for k, root in enumerate(values[:2]):
        assert 0 <= root < p
        assert pow(1+(7*2**2045+3+6*root)*scale, 2, p) == 2
        offset = (start-root)*inverse % R
        z, c = values[2+2*k:4+2*k]
        assert z == offset >> 1976 and c == (start-root)*lift % p
        stats["missing byte"] += z != z & ~255
        index, small = values[12+2*k:14+2*k]
        assert (index, small) == minimum(z+shift, h, WORD, n)
        threshold = n-1+(WORD+p-1)//p
        proposals = set()
        if small < threshold:
            proposals = set(strikes(z+shift, h, WORD, n, threshold, spacing))
            assert index in proposals
        verified = {i for i in proposals if (c+i*values[7]-(a+i*b)//q) % p == 0}
        reference = enumerate_hits(offset, slope, R, n, (R-1-root)//p+1)
        assert reference == verified
        assert all((start+i*step) % R % p == root for i in verified)
        stats["verified"] += len(verified)
        stats["excess"] += len(proposals)-len(verified)
        stats["roots"] += 1


if __name__ == "__main__":
    counts = Counter()
    samples = list(panels())
    output = call_c(samples)
    for seed, bits, length, origin, stride, panel in samples:
        prices = list(map(float, next(output).split()))
        assert len(prices) == 7
        short = wrap_line(origin, stride, R, length)
        for prime in panel:
            verify(next(output), length, origin, stride, prime, short, counts)
        print("seed, depth, median us", seed, bits, median(prices), "range", min(prices), max(prices))
    assert next(output, None) is None
    assert counts["missing byte"] and counts["verified"]
    print(dict(counts))
