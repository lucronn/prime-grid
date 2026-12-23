"""Independent progression sieve, centered FMA replay, and convergent checks."""
from array import array
from hashlib import sha256
import json
from math import isqrt
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

from flint import arb, ctx, fmpz
from band import BOUND, D, HERE, M, START, check, inputs
from blocks import mul, prefix

SCALE = 1 << 72
PHI = 4*D


def progression():
    # Sieve the whole progression, explicitly retaining primes that would
    # otherwise be removed as their own multiples near the beginning.
    last = (BOUND-1)//M
    small = bytearray([1])*(isqrt(BOUND)+1)
    alive = bytearray([1])*(last+1)
    alive[0] = 0
    for p in range(2, len(small)):
        if not small[p]:
            continue
        if p*p < len(small):
            small[p*p::p] = bytes(len(small[p*p::p]))
        if p <= 3:
            continue
        start = pow(-M,-1,p)
        if start*M+1 == p:
            start += p
        if start <= last:
            alive[start::p] = bytes(1+(last-start)//p)
    left = (START-1)//M+1
    check(alive.count(1, 1, left) == 1278, "old enumeration")
    result = array("Q", (j*M+1 for j in range(left, last+1) if alive[j]))
    check(all(fmpz(q).is_prime() for q in result), "composite in progression")
    return result


def gain_interval(primes):
    # For 0<z<1 use z+z²/2 <= -log(1-z) <= z+z²/(2(1-z)).
    lower = upper = 0
    for q in primes:
        linear = SCALE*PHI//q
        lower += linear + SCALE*PHI**2//(2*q*q)
        upper += linear + 2 + SCALE*PHI**2//(2*q*(q-PHI))
    low = (arb(lower)/SCALE).exp()
    high = (arb(upper)/SCALE).exp()
    return [int((low*10**9).floor().unique_fmpz()), int((high*10**9).ceil().unique_fmpz())]


def replay(chosen, primes):
    check(max(chosen) < 2**41 and primes.itemsize == 8, "FMA precision assumptions")
    with TemporaryDirectory() as temp:
        binary = Path(temp)/"recheck"
        subprocess.run(["rtk", "proxy", "c++", "-std=c++17", "-O3", "-ffp-contract=off",
                        str(HERE/"recheck.cpp"), "-o", str(binary)], check=True)
        data = array("Q", chosen).tobytes() + primes.tobytes()
        raw = subprocess.check_output([str(binary)], input=data)
    return [tuple(map(int, line.split())) for line in raw.splitlines()]


def convergent(index, x, q):
    j, phase = divmod(index, 3)
    block = prefix(x, 1, j, q)
    p = pow(3,j,q)
    if phase:
        block = mul(block, (2*p-1, 1, 1, 0), q)
    if phase == 2:
        block = mul(block, (1, 1, 1, 0), q)
    return block[0], block[2]


def columns(factors):
    rows = json.loads((HERE/"witness.json").read_bytes())
    check(len(rows) == len(factors), "missing witness")
    for (w, q), row in zip(factors, rows):
        check(w == row["w"] and q == row["gcd"], "factor mismatch")
        length = 149*D
        u = w
        while u % 3 == 0:
            u //= 3
            length += 2*D
        first, second = 3*row["i"]+1, 3*row["j"]+row["phase"]
        check(0 <= first < 3*length and 0 <= second <= 3*length and first != second, "index")
        x = pow(pow(3,149,q)*w*w,D,q)
        a, b = convergent(first, x, q)
        h, t = convergent(second, x, q)
        check((a*t-b*h) % q == 0, "independent matrix collision")
    return len(rows)


def verify():
    ctx.prec = 128
    ctx.threads = 1
    chosen = inputs()
    record = json.loads((HERE/"band.json").read_bytes())
    primes = progression()
    check(len(primes) == record["primes"], "count mismatch")
    factors = replay(chosen, primes)
    check(factors == [(t["w"], t["q"]) for t in record["factors"]], "different factors")
    removed = {w for w, q in factors}
    check(record["survivors"] == [w for w in chosen if w not in removed], "survivors")
    return dict(count=len(primes), smallest=primes[0], largest=primes[-1],
                prime_sha256=sha256(primes.tobytes()).hexdigest(),
                evaluations=len(primes)*len(chosen), factors=len(factors),
                columns_verified=columns(factors), rejected=len(removed),
                gain_times_billion=gain_interval(primes))


if __name__ == "__main__":
    report = verify()
    path = HERE/"verify.json"
    if sys.argv[1:] == ["--record"]:
        with path.open("x") as stream:
            json.dump(report, stream, indent=2)
            stream.write("\n")
    check(json.loads(path.read_bytes()) == report, "replay record changed")
    print(report)
