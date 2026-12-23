"""Direct polynomial-root replay of the full quartic sieve, with primorial checks."""

from collections import Counter
from hashlib import sha256
from math import isqrt
from pathlib import Path
import json
import sys

from flint import ctx, fmpz, nmod_poly


K = 83_048_208
BOUND = 1 << 20
LENGTH = 1 << 27
BLOCK = 1 << 23


def require(ok, reason):
    if not ok:
        raise ArithmeticError(reason)


def primes():
    live = bytearray([1])*(BOUND+1)
    for p in range(2, isqrt(BOUND)+1):
        if live[p]:
            live[p*p::p] = bytes((BOUND-p*p)//p+1)
    return [p for p in range(2, BOUND+1) if live[p]]


def progressions(trial):
    counts = Counter()
    classes = []
    for p in trial:
        d = pow(2, K, p)
        c = nmod_poly([1+65*d, 390*d], p)
        form = c**4 + (2*d*d)*c**2 + 4*pow(d, 4, p)
        require(form.degree() >= 0, f"zero polynomial at {p}")
        roots = sorted(int(a) for a, _ in form.roots())
        if form.degree() > 0:
            # X^p-X has exactly the field elements as simple roots.
            x = nmod_poly([0, 1], p)
            expected = (pow(x, p, form)-x).gcd(form).degree()
            require(expected == len(set(roots)), f"incomplete roots at {p}")
        for j in roots:
            value = (1+(390*j+65)*d) % p
            require((value**4+2*value**2*d**2+4*d**4) % p == 0,
                    f"invalid root at {p}, {j}")
        counts[len(roots)] += 1
        if roots:
            classes.append((p, roots))
    return classes, dict(sorted((str(k), v) for k, v in counts.items()))


def sieve(classes):
    fingerprint = sha256()
    total = 0
    first = None
    last = None
    samples = {}
    positions = (0, 1, BLOCK-1, BLOCK, LENGTH//2-1, LENGTH//2,
                 LENGTH-BLOCK, LENGTH-2, LENGTH-1)
    for start in range(0, LENGTH, BLOCK):
        block = bytearray([1])*BLOCK
        for p, roots in classes:
            offset = start % p
            for root in roots:
                begin = (root-offset) % p
                block[begin::p] = bytes(1+(BLOCK-1-begin)//p)
        fingerprint.update(block)
        count = block.count(1)
        total += count
        if count:
            if first is None:
                first = start+block.find(b"\x01")
            last = start+block.rfind(b"\x01")
        for j in positions:
            if start <= j < start+BLOCK:
                samples[j] = block[j-start]
    require(first is not None and last is not None, "empty sieve")
    samples[first] = 1
    samples[last] = 1
    return total, first, last, fingerprint.hexdigest(), samples


def primorial_checks(samples):
    # Evaluate the original quartic at each index in the primorial ring.
    modulus = fmpz.primorial_ui(BOUND)
    d = pow(fmpz(2), K, modulus)
    d2 = d*d % modulus
    d4 = d2*d2 % modulus
    report = []
    for j, flag in sorted(samples.items()):
        c = (1+(390*j+65)*d) % modulus
        c2 = c*c % modulus
        residue = (c2*c2+2*c2*d2+4*d4) % modulus
        divisor = residue.gcd(modulus)
        require((divisor == 1) == bool(flag), f"primorial mismatch at {j}")
        report.append({"j": j, "gcd": str(divisor)})
    return report


def verify():
    ctx.threads = 1
    trial = primes()
    classes, counts = progressions(trial)
    total, first, last, digest, samples = sieve(classes)
    checked = primorial_checks(samples)
    return dict(k=K, length=LENGTH, bound=BOUND, block=BLOCK, primes=len(trial),
                primes_by_distinct_root_count=counts,
                progressions=sum(len(roots) for _, roots in classes),
                survivors=total, first=first, last=last,
                survivor_byte_sha256=digest, primorial_checks=checked)


if __name__ == "__main__":
    report = verify()
    path = Path(__file__).with_suffix(".json")
    if sys.argv[1:] == ["--record"]:
        with path.open("x") as stream:
            json.dump(report, stream, indent=2)
            stream.write("\n")
    require(report == json.loads(path.read_text()), "sieve record changed")
    print(report)
