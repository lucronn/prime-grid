"""Check the uniform rotated-band upper bound and the separate T4 projection."""
import json
from math import ceil, log, log1p
from pathlib import Path

from flint import arb, ctx

from grid_sphere_bandrotate import B, CUTOFF, J, R, survival


def rotated():
    # Measured bit length of L in grid_sphere_bandrotate.full_band().
    free = R-2*B-7-158_689_626
    assert free == 7_406_706 and 4*J == 759_250_124
    survival(free)
    log_y = arb(CUTOFF).log()
    ratio = arb.const_euler().exp()*(log_y+1/(5*log_y))
    fixed = 2*ratio/(free*arb(2).log())
    thirteen = arb(2)**-188 + 13*12_266_645*fixed/11_000_000
    assert ratio < arb("32.997559") and fixed < arb("0.00001285468")
    assert 100*thirteen < arb("0.01864")
    print("Modulus ratio, fixed-label bound, percent for 13", ratio, fixed, 100*thirteen)


def mersenne():
    root = Path(__file__).resolve().parents[2]/"broad-screen"
    record = json.loads((root/"cuda/summary.json").read_text())
    leader = json.loads((root/"ranking.json").read_text())["leaders"][0]
    run = next(t for t in record["trials"]
               if t["exponent"] == leader["p"] and t["plan"] == record["fastest"])
    denominator = 0.5772156649015329*leader["p"]*(1-leader["pm1_rejection"])/(leader["bits"]-1)
    assert abs(denominator-leader["odds_denominator"]) < 1e-8
    tests = ceil(log(0.5)/log1p(-1/denominator))
    days = sum(run["seconds"])*leader["p"]/4096/86400
    years = days*tests/365
    assert tests == 1_546_929 and abs(years-record["one_year_multiplier"]) < 1e-6
    print("Mersenne projected days, tests for half, T4-years", days, tests, years)


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 120
    rotated()
    mersenne()
