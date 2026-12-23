"""Check what the GIMPS v2 verifier's folded right side says about saved values."""

from hashlib import sha256, sha3_256
import importlib.util
import inspect
from itertools import product
from math import gcd
from pathlib import Path
from statistics import median
import tempfile
from time import perf_counter

from mersenne_checkpoint_replay import g, verify
from mersenne_proof_power import EXPONENT, NATIVE_PROOFS, proof_from_points, proof_points


def build_control(folder):
    """Run a temporary copy with only the unit predicate moved to the folded right side."""
    source = Path(inspect.getsourcefile(verify)).read_bytes()
    assert sha256(source).hexdigest() == "5d72f7ac0577907a83e37ce45ce3dea6a89dd70ed05cf9dbf58acd2467790583"
    code = source.decode()
    changes = [
        (" or g.gcd(x, modulus) != 1", ""),
        ("        for _ in range(power):", """        skipped = 1
        for _ in range(power):"""),
        ("            if span % 2:", """            if challenge == 0:
                skipped = skipped*midpoint % modulus
            if span % 2:"""),
        ("    for _ in range(span):", """    unit_input = right if skipped == 1 else right*skipped % modulus
    if g.gcd(unit_input, modulus) != 1:
        raise ValueError("malformed or nonunit PRP proof residue")
    del unit_input
    for _ in range(span):"""),
    ]
    for old, new in changes:
        assert code.count(old) == 1
        code = code.replace(old, new)
    path = folder / "one_gcd.py"
    path.write_text(code)
    spec = importlib.util.spec_from_file_location("one_gcd", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module.verify


def uncovered(requested, emitted, challenges):
    """Identify requested endpoints omitted from the compact records' unit test."""
    if not 1 <= emitted <= requested <= 12 or len(challenges) != emitted:
        raise ValueError("unexpected proof power")
    # Every level starts with 2^level leaves. Earlier challenges multiply
    # exponents on left branches, starting with the most significant bit.
    covered = {2**requested}
    for level in range(emitted):
        stride = 1 << (requested-level-1)
        for i in range(1 << level):
            present = all(h or i & (1 << (level-j-1))
                          for j, h in enumerate(challenges[:level]))
            if present:
                covered.add((2*i+1)*stride)
    return sorted(set(range(1, 2**requested+1)) - covered)


def witness(modulus, terminal, middles, challenges, span):
    """Reuse the independent verifier's right updates. Also retain skipped middles."""
    right = terminal
    skipped = 1
    for middle, h in zip(middles, challenges, strict=True):
        if span % 2:
            right = right*right % modulus
        if h == 0:
            skipped = skipped*middle % modulus
        right = pow(middle, h, modulus)*right % modulus
        span = (span+1)//2
    if skipped != 1:
        right = right*skipped % modulus
    return right


def audit_records(p, requested, proof, saved):
    """Replay the unit condition on a separately verified and exactly assembled file."""
    fields = proof.split(b"\n", 5)
    k = int(fields[3].removeprefix(b"POWER="))
    width = (p+7)//8
    data = fields[5]
    assert len(data) == (k+1)*width
    modulus = (g.mpz(1) << p)-1
    records = []
    challenges = []
    for i in range(k+1):
        raw = data[i*width:(i+1)*width]
        x = g.mpz.from_bytes(raw, "little")
        assert 0 < x < modulus
        records.append(x)
        if i == 0:
            digest = sha3_256(raw).digest()
        else:
            digest = sha3_256(digest+raw).digest()
            challenges.append(int.from_bytes(digest[:8], "little"))
    folded = witness(modulus, records[0], records[1:], challenges, p)
    missing = uncovered(requested, k, challenges)
    points = proof_points(p, requested)
    stride = 1 << (requested-k)
    assert points[stride-1::stride] == proof_points(p, k)
    for i in missing:
        folded = folded*saved[points[i-1]] % modulus
    return g.gcd(folded, modulus) == 1, len(missing)


def native_cases():
    with tempfile.TemporaryDirectory() as tmp:
        folded = build_control(Path(tmp))
        totals = [0, 0]
        for p, cases in NATIVE_PROOFS.items():
            modulus = (g.mpz(1) << p)-1
            saved = {}
            x = g.mpz(3)
            wanted = set(proof_points(p, 10))
            for i in range(1, p+1):
                x = x*x % modulus
                if i in wanted:
                    saved[i] = x
            assert all(g.gcd(x, modulus) == 1 for x in saved.values())
            for k, fingerprint in cases.items():
                body = proof_from_points(p, k, saved)
                path = Path(tmp) / f"{p}-{k}.proof"
                path.write_bytes(body)
                verdict = verify(path, p)
                assert verdict["proof_verified"] and verdict["sha256"] == fingerprint
                assert folded(path, p) == verdict
                durations = [[], []]
                for index in (0, 1, 1, 0, 1, 0, 0, 1):
                    operation = (verify, folded)[index]
                    began = perf_counter()
                    result = operation(path, p)
                    durations[index].append(perf_counter()-began)
                    assert result == verdict
                for index, values in enumerate(durations):
                    totals[index] += sum(values)
                print("verifier median ms", p, k, *(1000*median(v) for v in durations))
                assert audit_records(p, k, body, saved) == (True, 0)
                assert audit_records(p, 10, body, saved) == (True, 1024-2**k)
                print("stock proof and unit coverage", p, k, fingerprint, flush=True)
            # A dropped point is invisible after fallback. Demand the original
            # value for a coverage claim about the entire requested power.
            first = min(saved)
            saved[first] = 0
            low = proof_from_points(p, 7, saved)
            assert audit_records(p, 7, low, saved) == (True, 0)
            assert audit_records(p, 10, low, saved) == (False, 896)
            del saved[first]
            try:
                audit_records(p, 10, low, saved)
            except KeyError as error:
                assert error.args == (first,)
            else:
                raise AssertionError("missing proof point was accepted")
        print("24 reference and 24 folded calls, seconds", *totals, "fraction saved",
              1-totals[1]/totals[0])


def synthetic_tree(values, challenges, modulus):
    """Independent stack reduction in the order of the native proof assembler."""
    middles = []
    for level in range(len(challenges)):
        step = len(values) >> (level+1)
        stack = []
        for i, x in enumerate(values[step-1::2*step]):
            depth = 0
            while i & (1 << depth):
                h = challenges[level-depth-1]
                x = pow(stack.pop(), h, modulus)*x % modulus
                depth += 1
            stack.append(x)
        middle, = stack
        middles.append(middle)
    return middles


def controls():
    # These are prescribed arithmetic coefficients, independent of file hashes.
    modulus = 2047
    cases = 0
    for h in product((0, 2), repeat=3):
        missing = uncovered(3, 3, h)
        blind = 0
        for values in product((3, 23, 89, 0), repeat=8):
            mids = synthetic_tree(values, h, modulus)
            value = witness(modulus, values[-1], mids, h, 11)
            compact = gcd(value, modulus) == 1
            assert compact == all(gcd(x, modulus) == 1 for x in [values[-1], *mids])
            ideal = all(x == 3 for x in values)
            blind += compact and not ideal
            for leaf in missing:
                value = value*values[leaf-1] % modulus
            assert (gcd(value, modulus) == 1) == ideal
            cases += 1
        assert blind == 4**len(missing)-1
        print("challenge pattern", h, "uncovered", len(missing), "missed before repair", blind)
    print("arbitrary endpoint combinations and coefficient schedules", cases)

    # Check the requested-to-emitted point map for every power at actual target width.
    full = proof_points(EXPONENT, 12)
    for k in range(1, 13):
        missing = set(uncovered(12, k, [1]*k))
        assert [v for i, v in enumerate(full, 1) if i not in missing] == proof_points(EXPONENT, k)
        for j in range(k):
            challenges = [1]*k
            challenges[j] = 0
            dropped = len(uncovered(k, k, challenges))
            assert dropped == 2**(k-1)-2**j
    print("target point maps", 12, "single-zero schedules", 78)


def gcd_cost():
    """Time just the unit predicate on scaled dense values, with precomputed witness."""
    from random import Random

    rng = Random(19575)
    for p in (131071, 524287, 1048573):
        modulus = (g.mpz(1) << p)-1
        inputs = []
        while len(inputs) < 11:
            x = g.mpz(rng.getrandbits(p))
            if g.gcd(x, modulus) == 1:
                inputs.append(x)
        combined = witness(modulus, inputs[0], inputs[1:], [3]*10, p)
        times = {"all": [], "one": []}
        for method in ("one", "all", "all", "one"):
            values = inputs if method == "all" else [combined]
            start = perf_counter()
            ok = all(g.gcd(x, modulus) == 1 for x in values)
            times[method].append(perf_counter()-start)
            assert ok
        print("unit predicate", p, times, "ratio", sum(times["all"])/sum(times["one"]), flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("controls require assertions")
    native_cases()
    controls()
    gcd_cost()
