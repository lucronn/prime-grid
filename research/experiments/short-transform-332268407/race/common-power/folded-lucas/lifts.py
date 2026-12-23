"""Count explicit suffix targets, check their orientation, and bound the next sparse lift."""

from hashlib import sha256
import json
from math import isqrt
from pathlib import Path
import struct
import sys

from flint import ctx, fmpz, fmpz_poly

HERE = Path(__file__).resolve().parent
BASE = HERE.parent
ARCHIVE = BASE/"aggregate-collision"


def bit(mask, index):
    return (mask[index//8] >> (index % 8)) & 1


def root_target(w, m, power, modulus):
    """Predicted base-3 residue after raising to (n−1)/(2*power)."""
    y = 5**(24//power)*w*pow(2, m//power, modulus) % modulus
    u = (5**(24//power)*w*pow(2, m//power, 3)) % 3
    assert u in (1, 2)
    sign = 1 if u == 1 else -1
    if power == 2:
        return -sign*y % modulus
    assert power == 4
    return sign*pow(y, 3, modulus) % modulus


def known_powers():
    pool = json.loads((BASE/"pool.json").read_bytes())
    report = json.loads((ARCHIVE/"result.json").read_bytes())
    m = pool["design"]["m"]
    count = pool["design"]["count"]
    assert count == 2**27 and pool["design"]["a"] == 5**24
    mask = bytearray((BASE/"candidates.bits").read_bytes()[count//8:])
    assert sha256(mask).hexdigest() == pool["native"]["kept_sha256"] == report["parent_sha256"]
    original = bytes(mask)
    records = (ARCHIVE/"factors.u32le").read_bytes()
    assert sha256(records).hexdigest() == report["factors_sha256"]
    mismatches = 0
    for j, q in struct.iter_unpack("<II", records):
        mask[j//8] &= ~(1 << (j % 8))
        w = isqrt(6*j+1)
        if w*w == 6*j+1:
            k = 5**24*w*w
            assert fmpz(q).is_prime() and (k*pow(2, m, q)+1) % q == 0
            exponent = k*pow(2, m-2, q-1) % (q-1)
            assert pow(3, exponent, q) != root_target(w, m, 2, q)
            mismatches += 1
    assert sha256(mask).hexdigest() == report["remaining_bitmap_sha256"]
    totals = {}
    for power in (2, 4, 8):
        # 5^24 is an eighth power, so only 6j+1 needs checking.
        limit = int(fmpz(6*count-5).root(power))
        assert limit**power <= 6*count-5 < (limit+1)**power
        positions = [(w**power//6, w) for w in range(1, limit+1) if w**power % 6 == 1]
        initial = sum(bit(original, j) for j, w in positions)
        live = [(j, w) for j, w in positions if bit(mask, j)]
        totals[str(power)] = dict(positions=len(positions), initial=initial, live=len(live))
        if power == 4:
            totals[str(power)]["indices_and_roots"] = [list(p) for p in live]
    assert not totals["8"]["live"]
    assert mismatches == totals["2"]["initial"]-totals["2"]["live"]
    remaining = int.from_bytes(mask, "little").bit_count()
    return dict(remaining=remaining, powers=totals, archived_target_failures=mismatches)


def small_targets():
    checks = []
    for power in (2, 4):
        tested = primes = 0
        for m in (80, 88, 96, 112, 160):
            for w in range(1, 100, 2):
                k = 5**24*w**power
                if not w % 3 or k >= 1 << m:
                    continue
                n = (k << m)+1
                target = root_target(w, m, power, n)
                assert pow(target, power, n) == n-1
                match = pow(3, (n-1)//(2*power), n) == target
                assert match == bool(fmpz(n).is_prime())
                primes += match
                tested += 1
        checks.append(dict(power=power, tested=tested, primes=primes))
    return checks


def bound(m, b, multiple, degree, count, bits, minus):
    kmax = 2**b - 1
    size = count*(2**bits - 1)
    constant = (20 if minus else 8)*kmax*kmax*size*size
    weight = (degree//2)*(constant-1).bit_length()
    assert weight > 2*b
    return multiple*weight*(2*degree)**(count-1) < m


def thresholds():
    before = json.loads((HERE/"sieve.json").read_bytes())
    after = json.loads((HERE/"transfer.json").read_bytes())
    plus = json.loads((BASE/"pool.json").read_bytes())["design"]
    assert after["before_sha256"] == before["survivor_sha256"]
    assert before["surviving_cubes"] == 0 and before["k0"] % 6 == 5
    assert before["k0"] + 6*(before["count"]-1) < 2**31
    assert plus["a"]*(6*plus["count"]-5) < 2**86
    assert before["m"] == 8*9*19*37*6563 and 5**19 > 2**31
    assert plus["m"] == 16*151*359*383 and 3**151 > 2**86
    assert all(fmpz(q).is_prime() for q in (19, 37, 6563, 151, 359, 383))
    tables = []
    for name, b, multiple in [("Riesel", 31, 1), ("Proth", 86, 1),
                              ("Proth", 86, 2), ("Proth", 86, 4)]:
        minus = name == "Riesel"
        m = before["m"] if minus else plus["m"]
        row = dict(family=name, multiplier_bits=b, lattice_multiple=multiple, exclusions=[])
        for levels in (1, 2, 3, 4, 6, 8, 12, 16, 20, 22):
            line = [levels]
            for bits in (1, 64):
                count = 1
                while bound(m, b, multiple, 2**levels, count, bits, minus):
                    count += 1
                line.append(count-1)
            row["exclusions"].append(line)
        tables.append(row)
    return tables


def resultant_checks():
    """Compare exact norms and direct specialization for constructed and random numerators."""
    x = fmpz_poly([0, 1])
    totals = dict(exact=0, divisible=0, certified_exclusions=0)
    for k, m, sign, multiple in [(5, 184, -1, 1), (7, 320, 1, 1),
                                  (25, 184, 1, 2), (625, 104, 1, 4)]:
        n = (k << m) + sign
        core = -sign*(k << m)
        assert fmpz(n).is_prime()
        if sign == -1:
            seed = pow(2, (n+1)//4, n)
            assert seed*seed % n == 2
        else:
            y = int(fmpz(-core).root(multiple))
            assert y**multiple == -core and pow(y, multiple, n) == n-1
            seed = pow(3, (n-1)//(4*multiple), n)
            a = next(i for i in range(1, 2*multiple, 2) if pow(y, i, n) == seed*seed % n)
        for d in range(multiple, 13, multiple):
            f = x**d - core
            for e in (1, m//2, m-1):
                q = (d*e + m//2)//m
                r = d*e - m*q
                h = (max(0, -r)+d-1)//d
                scale = k << h
                # Clear a factor core in each lifted expression to take the resultant.
                den = scale*core
                for num in (3, seed-(1 << e)):
                    P = scale*(num*core + (1 << e)*x**(d-q))
                    if sign == -1:
                        g = P**2 - 2*den**2
                        base = core**2
                        target = 2
                    else:
                        exponent = d*a//multiple
                        quot = (exponent+d-1)//d
                        g = core**quot*P**2 - den**2*y**a*x**(d*quot-exponent)
                        base = core**(quot+2)
                        target = pow(y, a, n)
                    norm, rem = divmod(int(f.resultant(g)), base**d)
                    assert not rem and norm != 0
                    height = max(abs(num)+1, 1)
                    upper = ((12 if sign == -1 else 8)*k*k*height**2)**d << (2*abs(r))
                    assert abs(norm) <= upper
                    success = ((num+(1 << e))**2-target) % n == 0
                    if success:
                        assert norm % n == 0
                        totals["divisible"] += 1
                    if upper < n:
                        assert not success
                        totals["certified_exclusions"] += 1
                    totals["exact"] += 1
    return totals


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("use assertions and reserve --record for the first run")
    ctx.threads = 1
    output = dict(targets=known_powers(), small=small_targets(),
                  bounds=thresholds(), norms=resultant_checks())
    path = Path(__file__).with_suffix(".json")
    if sys.argv[1:]:
        with path.open("x") as file:
            json.dump(output, file, indent=2)
            file.write("\n")
    assert json.loads(path.read_bytes()) == output
    print(output)
