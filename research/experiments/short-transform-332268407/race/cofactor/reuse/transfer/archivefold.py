"""Audit information in ordinary v2 PRP records for exact quotient powering."""

from collections import Counter
import gzip
from hashlib import sha256, sha3_256
import json
from pathlib import Path
import sys

from flint import fmpz
import fold
import phase

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[4]


def material(p):
    if p == 786433:
        return HERE.parents[2]/"metal-upstream/test/786433-10.proof"
    power = 7 if p == 2203 else 1
    return ROOT/f"prp-proof-controls/{p}/proof/{p}-{power}.proof"


def decode(p):
    path = material(p)
    raw = path.read_bytes()
    header = raw.split(b"\n", 5)
    assert header[:3] == [b"PRP PROOF", b"VERSION=2", b"HASHSIZE=64"]
    assert header[4] == f"NUMBER=M{p}".encode()
    count = int(header[3].removeprefix(b"POWER="))
    data = header[5]
    width = (p+7)//8
    assert len(data) == (count+1)*width
    assert fmpz(p).is_prime()
    q = 224919839 if p == 786433 else (1 << p)-1
    assert pow(2, p, q) == 1
    if p == 786433:
        assert fmpz(q).is_prime()
    # Verify each advertised midpoint exponent by direct powers. On the
    # largest control this is a projection at a known prime divisor.
    digest = b""
    span = p
    left = 1
    challenges = []
    for j in range(count+1):
        record = data[j*width:(j+1)*width]
        x = int.from_bytes(record, "little")
        assert 0 < x < (1 << p)-1
        exponent = left << span
        assert x % q == pow(3, exponent, q)
        digest = sha3_256(digest + record).digest()
        if j == 0:
            endpoint = x
        else:
            c = int.from_bytes(digest[:8], "little")
            challenges.append(c)
            if j == 1:
                midpoint = x
            else:
                assert exponent % ((1 << ((p+1)//2))+challenges[0]) == 0
            left *= (1 << span) + c
        span = (span+1)//2
    h = (p+1)//2
    c = challenges[0]
    assert (c*c-4) % p
    # The true exponent-only reconstruction bound uses the exact first
    # challenge. This is a conservative integer lower bound on depth.
    factor = 2*p*max(2, 2*c, c*c)
    required = ((1 << h)+c-abs(c*c-4)+factor-1)//factor
    depth = (required-1).bit_length()
    assert depth >= h-p.bit_length()-132
    e = ((1 << p)-2)//(2*p)
    high, low = divmod(e, 1 << h)
    if p != 786433:
        y = pow(midpoint, high, q)*pow(3, low, q) % q
        assert y == pow(3, e, q)
        assert 9*pow(y, 2*p, q) % q == endpoint
        for d in (1, 3, 5):
            check, end, points, _ = fold.control(p, d)
            assert end == endpoint and check == y and dict(points)[h] == midpoint
    else:
        y = pow(midpoint % q, high % (q-1), q)*pow(3, low % (q-1), q) % q
        assert y == phase.projection(p, q)
        assert (y+pow(2, phase.phase(p), q)) % q
    return dict(p=p, checksum=sha256(raw).hexdigest(), records=count+1,
                projection=q if p == 786433 else None, first_challenge=c,
                c_squared_mod_p=c*c % p, depth_floor=depth,
                midpoint_split_bits=max(high.bit_length(), low.bit_length()))


def layouts():
    root = HERE.parents[1]/"projections"
    sources = json.loads((root/"audit.json").read_bytes())["sources"]
    counts = Counter()
    seen = set()
    for name, source in sources.items():
        if not name.startswith("proof-"):
            continue
        blob = gzip.decompress((root/(name+".gz")).read_bytes())
        assert sha256(blob).hexdigest() == source["sha256"]
        for key, record in json.loads(blob)["results"].items():
            p = int(key)
            assert p not in seen
            seen.add(p)
            width = (p+7)//8
            groups = set()
            for result in record["prp"]:
                if result["prp_prp_base"] != "3":
                    continue
                for cert in result["certs"]:
                    if cert["num_known_factors"] != "0" or cert["proof_partial_power"] is not None:
                        continue
                    power = int(cert["proof_power"] or 0)
                    size = int(cert["proof_filesize"] or 0)
                    n, header = divmod(size, (power+1)*width)
                    if 1 <= power <= 12 and n in (1,2) and 0 < header < 128:
                        groups.add(n)
            counts[tuple(sorted(groups))] += 1
    return dict(distinct=len(seen), single_only=counts[1,], double_only=counts[2,],
                both=counts[1,2], neither=counts[()])


def model_controls():
    """Check the carry identities for signed coefficients on adjacent groups."""
    from random import Random
    rng = Random(2663)
    cases = 0
    for p in (521, 607, 1279, 2203):
        for groups in (1,2,3):
            lengths = [(p+j)//groups for j in range(groups)]
            assert sum(lengths) == p
            # Split the exact exponent into its raw positional coefficients.
            remaining = ((1 << p)-2)//(2*p)
            carry = 2
            for length in lengths:
                h = (length+1)//2
                b = 1 << (length % 2)
                x = 1 << h
                width = 1 << length
                remaining, coeff = divmod(remaining, width)
                new, rem = divmod(2*p*coeff+carry, width)
                assert rem == 0 and new % p != 0
                for _ in range(30):
                    c = rng.getrandbits(64)
                    w, u = rng.randint(-10,10), rng.randint(-10,10)
                    high, low = divmod(coeff-u*width-w*(x+c), x)
                    residual = c*c*new-b*carry-2*p*(b*(low-c*high)+u*c*c)
                    assert residual % (x+c) == 0
                    assert residual % p == (c*c-x*x)*new % p
                    cases += 1
                carry = new
            assert carry == 1 and remaining == 0
    return cases


def main():
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    result = dict(proofs=[decode(p) for p in (1279, 1283, 2203, 786433)],
                  layouts=layouts(), signed_controls=model_controls())
    path = HERE/"archivefold.json"
    if sys.argv[1:] == ["--record"]:
        with path.open("x") as out:
            json.dump(result, out, indent=2)
            out.write("\n")
    assert json.loads(path.read_bytes()) == result
    print(result["layouts"], result["signed_controls"], result["proofs"][-1])


if __name__ == "__main__":
    main()
