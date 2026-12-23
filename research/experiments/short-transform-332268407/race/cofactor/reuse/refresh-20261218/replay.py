"""Replay the December 18 PrimeNet delta and the joint projection controls offline."""

from decimal import Decimal, localcontext
from hashlib import sha256
import json
from math import gcd, log, log2
from pathlib import Path
import sys

from flint import ctx, fmpz

HERE = Path(__file__).resolve().parent
PRIOR = HERE.parent / "refresh-20261217"
sys.path.insert(0, str(PRIOR))
from catalogue import catalogue, records, reports, snapshot, verified_tests
from model import Distribution, model


NEW = {332_208_731, 332_208_931}
UPGRADED = 346_916_881


def restore():
    baseline = (PRIOR / "sparse.json").read_bytes()
    changes = json.loads((HERE / "delta.json").read_bytes())
    assert sha256(baseline).hexdigest() == changes["baseline_sha256"]
    manifest = json.loads(baseline)
    prior = reports(manifest)
    current = {}
    assert set(changes["reports"]) == set(prior) - {"effort.json.gz"}
    for name, receipt in changes["reports"].items():
        assert receipt["url"] == manifest["reports"][name]["url"]
        lines = prior[name].decode().splitlines(keepends=True)
        for start, end, replacement in reversed(receipt["patch"]):
            lines[start:end] = replacement
        raw = "".join(lines).encode()
        assert sha256(raw).hexdigest() == receipt["sha256"]
        current[name] = raw
    return current, changes["proofs"]


def words(p, cert, tests):
    a, b = cert["proof_type5_res64"], cert["proof_type3_res64"]
    assert a == cert["prp_PRP_result64"] and cert["exponent"] == str(p)
    assert cert["prp_PRP_result64_type"] == "1" and cert["prp_prp_base"] == "3"
    assert cert["prp_error_code"].strip() in ("", "00000000")
    assert cert["num_known_factors"] == "0" and cert["proof_prp"] == "0"
    rows = [row for section, row in tests if int(row[0]) == p]
    assert all(row[3:7] == (a, cert["prp_shift_count"], "1", "3") for row in rows)
    assert all(row[7] in ("", "00000000") for row in rows)
    states = cert["prp_result_state"], cert["proof_result_state"], cert["cert_result_state"]
    if p == UPGRADED:
        assert states == ("1", "3", "1") and len(rows) == 2
        assert cert["proof_sha3_hash"] == cert["cert_sha3_hash"]
        assert (int(b, 16) - 9 * int(a, 16)) % 2**64 == 6
        print(p, a, b, "carry", 6)
    else:
        assert states == ("5", "2", None) and len(rows) == 1
        assert a.endswith("__") and b.endswith("__")
        options = [(i, k) for i in range(256) for k in range(9)
                   if (9 * (256 * int(a[:-2], 16) + i) + k) % 2**64 >> 8 == int(b[:-2], 16)]
        assert len(options) == 256 and {i for i, _ in options} == set(range(113, 143))
        print(p, a, b, "allowed final bytes 113 to 142")


def refresh():
    current, proofs = restore()
    prior_stats, depths, groups = catalogue()
    tests = records(current["all-prp.csv.gz"])
    parents = set()
    for kind in ("prp", "prpcf", "ll"):
        data = current[f"all-{kind}.csv.gz"]
        parents.update(snapshot.lines(data))
    assert len(parents) == prior_stats["parents"] + 2
    effort = snapshot.lines(current["tf-prp.csv.gz"])
    assert set(effort) - set(depths) == NEW
    assert {int(n) for n in proofs} == NEW | {UPGRADED}
    for key, receipt in proofs.items():
        p = int(key)
        assert fmpz(p).is_prime() and int(effort[p][1]) == (81 if p in NEW else 82)
        assert effort[p][-1] == ("1xUnverified (Reliable)" if p in NEW else "2xVerified")
        words(p, receipt["certificate"], tests)
    depths.update({p: int(effort[p][1]) for p in NEW})
    assert all(int(row[1]) == depths[p] for p, row in effort.items())
    verified = {p for p, _ in verified_tests(current["all-prp.csv.gz"])} & depths.keys()
    assert verified == groups["verified"] | {UPGRADED}
    prp = set(snapshot.lines(current["all-prp.csv.gz"])) & depths.keys()
    assert prp == groups["prp"] | NEW
    print("Parents, no listed factor, with PRP, verified", len(parents), len(depths), len(prp), len(verified))
    dist = Distribution()
    for group in (verified, set(depths)):
        probability, half = model(sorted((p, depths[p]) for p in group), dist.individual)
        print("Group, 50% width interval, modeled chance at 2048", len(group),
              half(1), half(0), probability(2048))
    assert 2 * max(parents) < 2**32
    return len(parents), proofs[str(UPGRADED)]["certificate"]


def states(p, m, r, z):
    """Use an auxiliary base for the phase and independently generate the squaring chain."""
    e = (m - 1) // (2 * p)
    base = 3 * pow(z, p << r, m) % m
    x = pow(base, e, m)
    a = pow(base, m - 1, m)
    state = pow(3, 1 << (p-r), m) * pow(z, p * (m-1), m) % m
    chain = []
    for _ in range(r):
        chain.append(state)
        state = state * state % m
    assert a == pow(x, 2*p, m) and chain[-1] == 3 * pow(x, p, m) % m
    assert state == 9 * a % m
    return (x, *chain, a)


def controls(p, fixed, r):
    m = 2**p - 1
    q, rem = divmod(m, fixed)
    assert not rem and gcd(fixed, q) == 1 and fmpz(q).is_prime() and fmpz(p).is_prime()
    d = gcd(q-1, m-1)
    k = (q-1) // (2*p)
    true = states(p, m, r, 1)
    powers = [1 << (r-1), *(p << j for j in range(r+1))]
    assert len(set(powers)) == r + 2 and max(powers) < q
    # Match local coset powers to explicit lifts, checking the fixed part too.
    cells, seen = set(), set()
    total = 9 << (r+2)
    for i in range(min(q, 5000)):
        z = 1 + fixed*i
        if z % q == 0:
            continue
        answers = states(p, m, r, z)
        t = pow(z, m-1, q)
        seen.add(t)
        assert pow(t, (q-1)//d, q) == 1
        for a, b, power in zip(answers, true, powers):
            assert (a-b) % fixed == 0 and a % q == b * pow(t, power, q) % q
            assert pow(a, k, q) == pow(b, k, q)
        cells.add((tuple(a % 2 for a in answers), 9 * answers[-1] // m))
        if len(cells) == total and q > 5000:
            break
    # Log of the main term divided by the error for one bit per word.
    margin = (log2((q-1)//d) + (r+1)*log2((q//2)/q) + log2((q//18)/q)
              - log2((p << r)+1) - log2(q)/2 - (r+2)*log2(2+log(q)))
    if q < 5000:
        assert len(seen) == (q-1)//d and len(cells) < total and margin < 0
        assert seen == {t for t in range(1, q) if pow(t, (q-1)//d, q) == 1}
    else:
        assert len(cells) == total and margin > 1
    print("p, r, q bits, tried lifts, cells, total, log2 margin", p, r, q.bit_length(),
          i + 1, len(cells), total, round(margin, 3))


def archive_pair(cert):
    """Recover all four phase and half-power parity choices at fixed real word values."""
    p, fixed = 281, 80_929
    m = 2**p - 1
    q = m // fixed
    assert fmpz(fixed).is_prime() and q * fixed == m
    word = int(cert["proof_type5_res64"], 16)
    other = int(cert["proof_type3_res64"], 16)
    radix = 1 << 64
    carry = (other - 9*word) % radix
    actual = pow(3, m-1, m)
    assert actual % radix != word
    start = (carry*m+8) // 9
    start += (actual-start) % fixed
    start += fixed * ((word-start)*pow(fixed, -1, radix) % radix)
    order = (q-1)//gcd(q-1, m-1)
    target = pow(actual, order, q)
    inverse = pow(2*p*(m-1), -1, order)
    witnesses = {}
    for i in range(20_000):
        a = start + i*radix*fixed
        if pow(a, order, q) != target:
            continue
        root = pow(a*pow(actual, -1, q), inverse, q)
        z = root + q*((1-root)*pow(q, -1, fixed) % fixed)
        x, t, endpoint = states(p, m, 1, z)
        assert a == endpoint and 9*a//m == carry
        assert a % radix == word and (9*a % m) % radix == other
        witnesses.setdefault((x % 2, t % 2), i)
        if len(witnesses) == 4:
            break
    assert len(witnesses) == 4
    print("Archived pair on the p=281 control, parity witnesses", witnesses)


def bounds(parents):
    with localcontext() as context:
        context.prec = 60
        two = Decimal(2)
        b = 91_700
        # Worst case of the simplified criterion for log2(q) >= b.
        assert 2 + b * two.ln() < 2**16
        for r, count in [(528, 528), (42_000, 16)]:
            assert Decimal(count+2) / (2+b*two.ln()) < Decimal(19)/40
            assert 19*b > 40*(r + 81*count + 198)
        rho = Decimal(1) / 65536
        alpha = Decimal(3) / 34 + rho
        t = alpha / 40 - rho
        bound = (parents * (1 + 1/rho) * Decimal("40.405584").exp()
                 * two**(32 * alpha - (b-32)*t))
        assert bound < two**-111
        print("Modeled probability ceiling for exceptional indices", float(bound))


if __name__ == "__main__":
    ctx.threads = 1
    size, certificate = refresh()
    bounds(size)
    controls(29, 233 * 2089, 2)
    controls(281, 80_929, 3)
    archive_pair(certificate)
