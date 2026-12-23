"""Bound the odd-order weight for all short shifts of the archived endpoint."""
import json
import sys

from orders import D, T, HERE, bounds, check, divisors


def evaluate():
    # A^(2^u) - 3^(2^v) has exponent difference 2^v*(2^(T+u-v)-1).
    # For u=0..32 and v=0..57, the previous B1 covers all powers 2^v.
    # Thus each shift u-v needs only one odd-order bound.
    check(D == 2**5 * 3**2 * 5 * 7 * 13 * 17 * 241, "wrong factorization")
    shifts = sorted({u-v for u in range(33) for v in range(58)})
    estimates = {str(shift): bounds(T+shift) for shift in shifts}
    check(estimates["-32"] == json.loads((HERE/"orders.json").read_bytes())["weights"],
          "difference bound changed")
    check(all(r["units"] == "1e-12" for r in estimates.values()), "different units")
    richest = max(estimates, key=lambda s: estimates[s]["divisors"])
    summary = dict(shifts=len(shifts), pairs=33*58, most_divisors=int(richest),
                   divisor_count=len(divisors(T+int(richest))),
                   total_upper=sum(r["missed_orders"] for r in estimates.values()),
                   max_upper=max(r["missed_orders"] for r in estimates.values()), units="1e-12")
    return dict(summary=summary, bounds=estimates)


if __name__ == "__main__":
    check(sys.argv[1:] in ([], ["--record"]), "expected --record or no option")
    report = evaluate()
    print(report["summary"])
    filename = HERE/"shifts.json"
    if sys.argv[1:]:
        with filename.open("x") as stream:
            json.dump(report, stream, indent=2)
            stream.write("\n")
    check(report == json.loads(filename.read_bytes()), "shift estimates changed")
