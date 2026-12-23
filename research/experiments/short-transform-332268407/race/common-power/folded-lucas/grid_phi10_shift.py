"""Screen the fixed-shift family, check the mask and compare the cost of discovery."""

from hashlib import sha256
import json
from math import ceil, exp, expm1, log, log1p, prod
from pathlib import Path
from random import Random
from subprocess import run
import sys
from tempfile import TemporaryDirectory

from flint import arb, ctx, fmpz
import numpy as np

from grid_phi10_supply import HERE, M, PHI, packed, progression

LO, HI = 1_234_208_654, 1_267_207_312
SIZE = HI-LO+1
MASK = HERE/"grid_phi10_shift35.bits"
BOUND = 1 << 35
SHIFT = 49
CLASSES = (3, 5, 6, 8)


def eligible(d):
    return d % 11 in CLASSES


def setup():
    assert LO == -((-912987**4) >> SHIFT)
    assert HI << SHIFT == min(packed.RADICES)
    for d in range(11):
        x = pow(d << SHIFT, M, 11)
        n = (1+x*(x-1)*(x*x+1)) % 11
        assert eligible(d) == (fmpz(n).jacobi(11) == -1)
        if eligible(d):
            assert n in (6, 7)
    for d in (LO, HI):
        b = d << SHIFT
        bits = 4*M*arb(b).log()
        digit = ((bits+arb(0,arb(2)**-160))/arb(10).log()).floor().unique_fmpz()
        assert digit+1 >= 10**8 and 2*packed.bound(b, M) < packed.Q
        print("Endpoint d, digits, coefficient bound/Q", d, digit+1, packed.bound(b, M)/packed.Q)
    primes = progression(BOUND, 10*M)
    direct = [q for q in range(10*M+1, BOUND, 10*M) if fmpz(q).is_prime()]
    assert primes == direct and len(primes) == 343 and min(primes) > SIZE
    return primes


def trial(primes):
    with TemporaryDirectory() as tmp:
        exe = Path(tmp)/"trial"
        run(["rtk", "proxy", "clang++", "-std=c++20", "-O3", "-Wall", "-Wextra",
             "-Werror", HERE/"grid_phi10_shift.cpp", "-o", exe], check=True)
        payload = " ".join(map(str, primes)).encode()
        return run(["rtk", "proxy", exe], input=payload, stdout=-1, check=True).stdout


def excluded_powers():
    # If B=A^p with p prime to 10 then Phi_10(A^M) is a proper divisor.
    excluded = set()
    for p in range(3, 80, 2):
        if p == 5 or not fmpz(p).is_prime():
            continue
        first = int(fmpz((LO << SHIFT)-1).root(p))+1
        last = int(fmpz(HI << SHIFT).root(p))
        stride = 1 << ceil(SHIFT/p)
        for a in range(-(-first//stride)*stride, last+1, stride):
            d = a**p >> SHIFT
            assert a**p == d << SHIFT and LO <= d <= HI
            if eligible(d):
                excluded.add(d)
    return sorted(excluded)


def audit(primes, raw):
    flags = np.unpackbits(np.frombuffer(raw, np.uint8), bitorder="little")
    assert len(raw) == (SIZE+7)//8 and not flags[SIZE:].any()
    flags = flags[:SIZE]
    initial = final = 0
    for odd in (True, False):
        for multiple in (False, True):
            start = remaining = 0
            for r in range(66):
                if eligible(r) and (r%2 == odd) and (r%3 == 0) == multiple:
                    row = flags[(r-LO)%66::66]
                    start += len(row)
                    remaining += int(row.sum())
            initial += start
            final += remaining
            print("Odd d, 3 divides d, starts, survivors", odd, multiple, start, remaining)
    assert initial == 11_999_513 and final == flags.sum()
    print("Expected remaining under uniform local residues", initial*prod(1-4*M/(q-1) for q in primes))
    print("Mask bytes and digest", len(raw), sha256(raw).hexdigest())
    excluded = excluded_powers()
    live_powers = [d for d in excluded if flags[d-LO]]
    print("Algebraic exclusions, additional exclusions", excluded, live_powers)

    # Check sampled positions without the generator, orbit step or root mapping.
    rng = Random(42910)
    sample = [*range(LO, LO+33), *range(HI-32, HI+1), *excluded]
    while len(sample) < 1200:
        d = rng.randrange(LO, HI+1)
        if eligible(d):
            sample.append(d)
    for d in sample:
        keep = eligible(d)
        if keep:
            for q in primes:
                x = pow(d << SHIFT, M, q)
                if (x**4-x**3+x*x-x+1) % q == 0:
                    keep = False
                    break
        assert keep == flags[d-LO], d
    flags[np.array(excluded)-LO] = 0
    print("Direct comparisons, usable count, first d, last d", len(sample), flags.sum(),
          LO+int(flags.argmax()), HI-int(flags[::-1].argmax()))
    return int(flags.sum())


def model(total):
    bits = 4*M*log(HI << SHIFT, 2)
    p = 35*exp(0.5772156649015329)/bits
    n = ceil(log(.5)/log1p(-p))
    seconds = 365*86400
    print("Independent model odds over usable list, tests for 50%, one year seconds per test",
          -expm1(total*log1p(-p)), n, seconds/n)
    for target in (165_479, 156_987):
        print("Target T4-years and required ms per step", target, 1000*target*seconds/(ceil(bits)*n))
    previous = json.loads((PHI/"cuda/summary.json").read_bytes())["methods"]["compressed"]
    profile = previous["profile"]
    transform = sum(profile[key] for key in ("forward", "middle", "inverse"))
    # Even d extends the final plain portion. Use the longest possible
    # suffix in this interval for the timing proxy.
    suffix = max(v for v in range(31) if HI >> v > (LO-1) >> v)
    k = (SHIFT+suffix)*M-1
    proxy = previous["mixed_ms"] + k/ceil(bits)*(previous["plain_ms"]-previous["mixed_ms"])
    for label, ms in (("Transform only", transform), ("Old arithmetic proxy", proxy)):
        each = ceil(bits)*ms/1000
        print(label, "ms, days per screen, screens per year, years at 50%",
              ms, each/86400, int(seconds/each), n*each/seconds)
    print("One year nanoseconds per step", 1e9*seconds/(ceil(bits)*n))


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Run with assertions and optional --record to create the mask")
    ctx.threads = 1
    ctx.prec = 130
    primes = setup()
    raw = trial(primes)
    model(audit(primes, raw))
    if sys.argv[1:]:
        with TemporaryDirectory(dir=HERE) as tmp:
            out = Path(tmp)/"verified"
            out.write_bytes(raw)
            MASK.hardlink_to(out)
    assert raw == MASK.read_bytes()
