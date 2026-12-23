"""Scale the dense prefix and the shorter certificate using the recorded sieve."""

import json
from math import ceil, exp, log, log1p
from pathlib import Path

HERE = Path(__file__).resolve().parent
sieve = json.loads((HERE / "sieve.json").read_bytes())
result = json.loads((HERE / "result.json").read_bytes())
m = sieve["m"]
count = sieve["count"]
kept = sieve["noncube_survivors"]
assert count == 1 << 27 and sieve["surviving_cubes"] == 0
assert 1 << 30 < sieve["k0"] < sieve["k0"] + 6 * (count - 1) < 1 << 31
s = (2 * (m + 31) + 8) // 7
assert 4 <= s and 3*s <= m and 2*(m+31) <= 7*s - 2
assert result["full_tail"]["terms"] == count
year = 365 * 86400
bandwidth = 320 * 10**9
p = exp(0.5772156649015329) * log(count) / ((m + 31) * log(2))
median = ceil(log(0.5) / log1p(-p))


def storage(n):
    register = n * (m+30) // 8
    seconds = 2 * register * (m-2) / bandwidth
    return dict(positions=n, minimum_bytes=register, dense_traffic_years_floor=int(seconds/year))


print(dict(cut=s, prefix=m-s, suffix=s-2, random_seed_exponent=s-2+27+31-(m+30),
           eliminated_percent=100*(1-kept/count), population=storage(kept),
           median=storage(median), heuristic_seconds_each=year/median,
           modeled_hit_probability=1-exp(kept*log1p(-p)),
           timing_ratio=result["seconds"]["separate_direct"]/result["seconds"]["paired_joint"]))
