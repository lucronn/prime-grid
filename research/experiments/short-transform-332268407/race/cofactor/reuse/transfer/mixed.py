"""Check paired GIMPS report layouts and the two-layout carry obstruction."""

from fractions import Fraction
import gzip
from hashlib import sha256
import json
from math import isqrt
from pathlib import Path
from random import Random


HERE = Path(__file__).resolve().parent
PAGES = HERE.parents[1]/"projections"
MIXED = (332_192_897, 332_195_837, 332_730_043)
SAME = (332_826_083, 335_003_243, 384_989_999)


def check_prefix():
    root = HERE.parents[4]/"prp-proof-controls"
    payloads = []
    for path in root.rglob("*2203*.proof"):
        header = path.read_bytes().split(b"\n", 5)
        assert header[:3] == [b"PRP PROOF", b"VERSION=2", b"HASHSIZE=64"]
        assert header[4] == b"NUMBER=M2203"
        power = int(header[3].removeprefix(b"POWER="))
        assert len(header[5]) == (power+1)*276
        payloads.append(header[5])
    short, *longer = sorted(payloads, key=len)
    assert len(short) == 7*276 and len(longer) == 3
    assert len(set(longer)) == 1 and len(longer[0]) == 8*276
    assert longer[0].startswith(short)
    print("Seven-record payload SHA-256", sha256(short).hexdigest())


def paired_reports():
    sources = json.loads((PAGES/"audit.json").read_bytes())["sources"]
    seen, multiple, paired = set(), set(), {}
    for name, source in sources.items():
        if not name.startswith("proof-"):
            continue
        raw = gzip.decompress((PAGES/(name+".gz")).read_bytes())
        assert sha256(raw).hexdigest() == source["sha256"]
        for key, item in json.loads(raw)["results"].items():
            p = int(key)
            assert p not in seen
            seen.add(p)
            rows = [c for test in item["prp"] if test["prp_prp_base"] == "3"
                    for c in test["certs"] if c["num_known_factors"] == "0"]
            if len({r["proof_filehash"] for r in rows}) < 2:
                continue
            multiple.add(p)
            valid = {r["proof_filehash"]: r for r in rows
                     if r["prp_result_state"] == r["cert_result_state"] == "1"
                     and r["proof_result_state"] == "3"
                     and r["proof_sha3_hash"] == r["cert_sha3_hash"]
                     and r["proof_sha3_hash"] and r["proof_partial_power"] is None}
            if len(valid) > 1:
                paired[p] = list(valid.values())
    assert len(seen) == 2661 and len(multiple) == 13
    assert sorted(paired) == sorted(MIXED+SAME)
    print("Exponents, multiple file hashes, certified pairs",
          len(seen), len(multiple), len(paired))
    return paired


def reports():
    risk = Fraction()
    for p, rows in sorted(paired_reports().items()):
        assert len(rows) == 2 and all(p % q for q in range(2, isqrt(p)+1))
        layouts = []
        for row in rows:
            power = int(row["proof_power"])
            groups, header = divmod(int(row["proof_filesize"]), (power+1)*((p+7)//8))
            assert groups in (1, 2) and 0 < header < 128 and 1 <= power <= 12
            length = p//groups
            terminal = (length+(1 << power)-1) >> power
            assert terminal == int(row["proof_num_squarings"])
            layouts.append((groups, power, terminal))
        layouts.sort()
        if p in SAME:
            assert [g for g, _, _ in layouts] == [1, 1]
            print("Same group count", p, layouts)
            continue
        assert [g for g, _, _ in layouts] == [1, 2]
        assert all(r["prp_PRP_result64_type"] == "1" for r in rows)
        standard, = {int(r["proof_type5_res64"], 16) for r in rows}
        endpoint, = {int(r["proof_type3_res64"], 16) for r in rows}
        assert all(int(r["prp_PRP_result64"], 16) == standard for r in rows)
        carry = (endpoint-9*standard) % 2**64
        assert 0 <= carry <= 8
        b = (p+1)//4
        assert min(x[2] for x in layouts) >= 64
        weak = min(x[2] for x in layouts)-p.bit_length()-3
        strong = b-p.bit_length()-354
        print("Mixed", p, layouts, "carry", carry, "bounds", weak, strong)
        risk += 3*(Fraction(1, p)+Fraction(1, 2**64))
    assert risk < Fraction(2708, 10**11)
    print("Uniform independent challenge model, union bound", float(risk))


def tail(length, prefix, rng):
    """One downstream verifier exponent after removing the early weights."""
    spans = [(length+(1 << j)-1) >> j for j in range(9)]
    assert spans[-1] >= 64
    rounds = rng.randrange(prefix, 9)
    left = 1
    for span in spans[prefix+1:rounds+1]:
        left *= (1 << span)+rng.getrandbits(64)
    return left << rng.randrange(spans[rounds]+1)


def carry_case(p, rng, exceptional):
    b = (p+1)//4
    B = 1 << b
    alpha = 2 if p % 4 == 1 else 1
    A = alpha*B**2
    assert A == 1 << ((p+1)//2) and 2*(1 << p) == alpha**2*B**4
    c, d, e, f = [rng.getrandbits(64) for _ in range(4)]
    if exceptional:
        e = f = B % p
        d = 0
    X = (c*d, alpha*c, alpha*d, alpha**2)
    Y = (2*e, 2, 0, 0)
    Z = (0, 0, alpha*f, alpha)
    a = alpha*(d-alpha*f)
    g = -c*(d-alpha*e)
    relation = (a, -e*a, g, -f*g)
    assert max(map(abs, relation)) < 2**194
    for vector in (X, Y, Z):
        assert sum(x*y for x, y in zip(relation, vector)) == 0
    test = sum(x*pow(B, -j, p) for j, x in enumerate(relation)) % p
    assert (test == 0) == exceptional

    # Make an exact expression by adding signed weighted states, then
    # filling the remainder with four raw mixed-radix checkpoints.
    E = ((1 << p)-2)//(2*p)
    tails = [tail(p, 2, rng), tail(p//2, 1, rng), tail(p//2, 1, rng)]
    assert max(tails) <= 2**24*B
    weights = [rng.randrange(-31, 32) for _ in tails]
    y, z, w = [v*k for v, k in zip(tails, weights)]
    weighted = (A+c)*(alpha*B+d)*y+2*(B+e)*z+A*(B+f)*w
    remaining = E-weighted
    raw = {}
    for checkpoint in (A*B, A, 2*B, 1):
        raw[checkpoint], remaining = divmod(remaining, checkpoint)
    assert remaining == 0 and sum(r*k for r, k in raw.items())+weighted == E
    budget = sum(map(abs, weights))+sum(map(abs, raw.values()))
    u = (4*raw[1], 8*raw[2*B], 4*alpha*raw[A], 4*alpha*raw[A*B])
    R = [4*(x*y+t*z+v*w) for x, t, v in zip(X, Y, Z)]
    assert sum(r << (i*b) for i, r in enumerate(R)) == 4*weighted
    carries = [8]
    for i in range(4):
        nxt, rest = divmod(carries[-1]+2*p*(u[i]+R[i]), B)
        assert not rest and (nxt*pow(B, i+1, p)-8) % p == 0
        carries.append(nxt)
    assert carries[-1] == 2*alpha**2
    value = sum(relation[i]*(carries[i]+2*p*u[i]) for i in range(4))
    assert value == B*sum(relation[i]*carries[i+1] for i in range(4))
    assert value % p == 8*test % p
    assert abs(value) < 2**354*p*budget
    if not exceptional:
        assert abs(value) >= B


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("enable assertions")
    check_prefix()
    reports()
    rng = Random(332_192_897)
    for exponent in (65_537, 65_539):
        for trial in range(16):
            carry_case(exponent, rng, trial % 4 == 0)
    print("Signed carry controls", 32, "including eight planted exceptions")
