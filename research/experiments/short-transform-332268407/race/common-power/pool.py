"""Generate the two Proth masks. The default rechecks a saved mask offline."""
from hashlib import sha256
import json
from math import ceil, exp, expm1, isqrt, log, log1p, prod
from pathlib import Path
import struct
import subprocess
import sys
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
M = 332_192_752
A = 5**24
COUNT = 1 << 27
LIMIT = 1 << 20
MASK = HERE/"candidates.bits"
REPORT = HERE/"pool.json"


def check(ok, why):
    if not ok:
        raise ValueError(why)


def primes(limit):
    flags = bytearray([1])*(limit+1)
    for p in range(2, isqrt(limit)+1):
        if flags[p]:
            flags[p*p::p] = bytes(1+(limit-p*p)//p)
    return (p for p in range(2, limit+1) if flags[p])


def product(values):
    while len(values) > 1:
        values = [prod(values[i:i+2]) for i in range(0, len(values), 2)]
    return values[0]


def common(limit):
    powers = [A]
    for p in primes(limit):
        if p <= 3:
            continue
        d = p
        while d*p <= limit:
            d *= p
        powers.append(d)
    return product(powers)


def run(count, limit):
    job = subprocess.run([HERE/"pool", str(count), str(limit)], capture_output=True,
                         check=True, timeout=90)
    data = job.stderr.decode().split()
    check(len(data) == 7 and len(job.stdout) == count//4, "bad native results")
    summary = dict(zip(("primes","trial_primes","eligible","kept","sum"), map(int, data[:5]), strict=True))
    names = ("eligible", "kept")
    parts = (job.stdout[:count//8], job.stdout[count//8:])
    for name, part in zip(names, parts, strict=True):
        check(summary[name] == int.from_bytes(part, "little").bit_count(), "count mismatch")
        summary[name+"_sha256"] = sha256(part).hexdigest()
    check(int.from_bytes(parts[1],"little") & ~int.from_bytes(parts[0],"little") == 0,
          "ineligible survivor")
    return job.stdout, summary, list(map(float, data[5:]))


def verify_small():
    tests = 0
    for count, bound in [(64,5), (512,41), (2048,128), (8192,1024)]:
        data, summary, _ = run(count, bound)
        h = common(bound)
        residues = [(p, A*pow(2,M,p)%p) for p in primes(count)]
        total = 0
        for j in range(count):
            u = 6*j+1
            ok = h % (A*u) == 0
            kept = ok and all((r*u+1)%p for p,r in residues)
            check(int(ok) == (data[j//8]>>(j%8))&1, "multiplier test")
            check(int(kept) == (data[count//8+j//8]>>(j%8))&1, "trial test")
            if kept:
                total += u
            tests += 1
        check(total == summary["sum"] and len(residues) == summary["trial_primes"]
              and sum(1 for p in primes(6*count-5)) == summary["primes"], "small summary")
    return tests


def analyze(data, summary):
    from decimal import Decimal, localcontext
    check(sys.byteorder == "little", "bit order")
    check(A > 3*COUNT**2-2*COUNT and 6*COUNT*A < 1<<100 and M >= 100 and M%2==0, "batch range")
    h = common(LIMIT)
    first = last = None
    u_sum = 0
    marks = {0,1,2,3,summary["kept"]-1}
    marks.update(i*summary["kept"]//128 for i in range(1,128))
    seen = 0
    for block, (word,) in enumerate(struct.iter_unpack("<Q", memoryview(data)[COUNT//8:])):
        while word:
            i = (word & -word).bit_length()-1
            u = 6*(64*block+i)+1
            if seen in marks:
                check(h%(A*u)==0 and u%6==1, "bad sampled multiplier")
            if first is None:
                first = u
            last = u
            u_sum += u
            word &= word-1
            seen += 1
    check(seen == summary["kept"] and u_sum == summary["sum"] and first and last,
          "missing survivors")
    with localcontext() as ctx:
        ctx.prec = 60
        edges = [Decimal(A*u).log10()+M*Decimal(2).log10() for u in [first,last]]
        # log10(1+1/(N-1)) < 2^-M, so the extra 1 cannot cross a boundary here.
        check(all(Decimal("1e-10") < x-int(x) < 1-Decimal("1e-10") for x in edges),
              "uncertain digit boundary")
        digits = [int(x)+1 for x in edges]
    check(min(digits) >= 100_000_000 and summary["sum"] < A, "insufficient precision")
    x = M + (A*first).bit_length() - 1
    bits = x*seen
    # Conditional rough-number estimate, ignoring large-prime and family effects.
    prob = exp(0.5772156649015329)*log(COUNT)/(x*log(2))
    needed = ceil(log(.5)/log1p(-prob))
    year = 365*86400
    return dict(m=M, a=A, count=COUNT, bound=LIMIT, first_u=first, last_u=last, digits=digits,
                H_bits=h.bit_length(), E_bits=M-1+h.bit_length(),
                H_sha256=sha256(h.to_bytes((h.bit_length()+7)//8,"little")).hexdigest(),
                gcd_projection_bits=(A*A).bit_length(), dense_bits_lower=bits,
                minimum_bytes=(bits+7)//8, read_write_bytes_per_second=bits*2*(M-1)/(8*year),
                dense_years_at_320GB_s=bits*2*(M-1)/(8*year*320e9),
                model=dict(one_in=1/prob, half=needed, any_prime=-expm1(seen*log1p(-prob)),
                           seconds_per_survivor_for_half=year/needed))


if __name__ == "__main__":
    check(sys.argv[1:] in ([], ["--record"]), "use --record or no options")
    check(sys.byteorder=="little", "requires little-endian")
    controls = verify_small()
    raw, native, times = run(COUNT, LIMIT)
    report = dict(controls=controls, native=native, design=analyze(raw,native),
                  cpp_sha256=sha256((HERE/"pool.cpp").read_bytes()).hexdigest())
    if sys.argv[1:]:
        check(not MASK.exists() and not REPORT.exists(), "previous run present")
        with TemporaryDirectory(dir=HERE) as temp:
            tmp = Path(temp)/"pool"
            tmp.write_bytes(raw)
            tmp.replace(MASK)
        with REPORT.open("x") as out:
            json.dump(dict(**report,seconds=times), out, indent=2)
            out.write("\n")
    saved = json.loads(REPORT.read_bytes())
    saved.pop("seconds")
    check(raw==MASK.read_bytes() and report==saved, "changed family")
    print(json.dumps(dict(**report, seconds=times), indent=2))
