"""Check residual orders against the published factors and earlier P−1 controls."""
import argparse
from hashlib import sha256
import json
from math import gcd, isqrt, lcm
from pathlib import Path


SHIFT = 17_527
LOW, HIGH = 1_780_000, 2_000_000
STAGE_TWO = (20_000_000, 30_000_000)


def reduced_lcms(period):
    """Compute both LCMs and their ratio modulo a common multiple of all q−1."""
    sieve = bytearray([1]) * (HIGH + 1)
    for d in range(2, isqrt(HIGH) + 1):
        if sieve[d]:
            sieve[d*d::d] = bytes(len(range(d*d, HIGH+1, d)))

    low = high = ratio = 1
    for prime in range(2, HIGH + 1):
        if not sieve[prime]:
            continue
        # HIGH receives the largest power of each prime. LOW and the
        # quotient receive one copy per prime power on each side of LOW.
        power = prime
        while power <= HIGH:
            if power <= LOW:
                low = low * prime % period
            else:
                ratio = ratio * prime % period
            power *= prime
        high = high * (power // prime) % period
    if low * ratio % period != high:
        raise ArithmeticError("LCM ratio mismatch")
    return {LOW: low, HIGH: high}, ratio


def control(p, q, reduced_lcm):
    # The base-3 period is checked independently, so q need not be assumed prime.
    power = (2 * p * reduced_lcm << SHIFT) % (q - 1)
    x = pow(3, power, q)
    multiple = (q - 1) // gcd(q - 1, power)
    # If x != 1 and x^r = 1 for prime r, its order is exactly r.
    if multiple > 3_001_777_350 or any(multiple % d == 0 for d in range(2, isqrt(multiple) + 1)):
        raise ArithmeticError(f"expected unity or a prime residual period for M{p}")
    r = 1 if x == 1 else multiple
    if pow(x, r, q) != 1 or (r > 1 and gcd(x - 1, q) != 1):
        raise ArithmeticError(f"order or stage-one GCD mismatch for M{p}")
    return dict(p=p, q=str(q), r=r, x=str(x))


def verify(history_raw, previous_raw):
    history, previous = json.loads(history_raw), json.loads(previous_raw)
    if (previous["source_sha256"] != sha256(history_raw).hexdigest()
            or (previous["b1"], previous["shift"]) != (HIGH, 15_543)):
        raise ValueError("prior controls do not match this historical screen")
    old = {row["p"]: row for row in previous["controls"]}
    factors = history["certificates"]
    if (len(factors) != 31 or len(previous["controls"]) != 31 or len(old) != 31
            or {f["p"] for f in factors} != set(old)):
        raise ValueError("expected 31 distinct controls")
    period = lcm(*(int(row["q"]) - 1 for row in factors))
    reduced, ratio = reduced_lcms(period)
    bounds = {b1: dict(controls=[]) for b1 in reduced}
    for row in factors:
        p, q = row["p"], int(row["q"])
        if (not 81 < q.bit_length() < p or pow(2, p, q) != 1 or pow(3, q - 1, q) != 1
                or int(old[p]["q"]) != q or old[p]["extra_prime"] != row["extra_prime"]):
            raise ArithmeticError(f"invalid historical factor for M{p}")
        low, high = (control(p, q, reduced[b1]) for b1 in (LOW, HIGH))
        # Rebuild the higher-bound result independently from its old shift.
        # The lower-bound result is uniquely determined by it in the subgroup
        # of order r because the LCM quotient is invertible modulo r.
        reference = int(old[p]["shifted_residue"])
        for _ in range(SHIFT - previous["shift"]):
            reference = reference * reference % q
        if (int(high["x"]) != reference or high["r"] != old[p]["extra_prime"]
                or gcd(ratio, low["r"]) != 1 or pow(int(low["x"]), ratio, q) != reference):
            raise ArithmeticError(f"independent shift or bound comparison failed for M{p}")
        bounds[LOW]["controls"].append(low)
        bounds[HIGH]["controls"].append(high)

    for b1, result in bounds.items():
        orders = [c["r"] for c in result["controls"]]
        result["stage1"] = orders.count(1)
        result["stage2_extra"] = {b2: sum(b1 < r <= b2 for r in orders) for b2 in STAGE_TWO}
    return dict(shift=SHIFT, history_sha256=sha256(history_raw).hexdigest(),
                previous_sha256=sha256(previous_raw).hexdigest(), bounds=bounds)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("history", type=Path, help="deep-screen.json from check_deep_screen.py")
    parser.add_argument("previous", type=Path, help="control-results.json from verify_controls.py")
    args = parser.parse_args()
    print(json.dumps(verify(args.history.read_bytes(), args.previous.read_bytes()), indent=2))
