# Shared-offset kernel traffic on the 1,584-step schedule

The [three remaining combinations](gfn_discovery_signed_middle.md#offline-combinations)
all add global reads over K. None cuts shared accesses, stores,
barriers or shuffles. The [archived T4 audit](gfn_discovery_signed_traffic.py)
supports **zero additional runtime credit** and gives no traffic-based
reason to run a device trial.

For d = 484 and 538 the audit checked both disassemblies and bytes
of ten pinned eight-kernel builds. The two carry multipliers agreed
on each count. It decoded 1,583 cooperative dispatches, 1,584 middle
launches, both exterior columns and one carry exit including three
short warps. Shift and M supply identical outer instruction bytes in
the [pairing check](gfn_discovery_signed_cross.py).

| Outer / middle | Whole-call LDG warp sites | Extra lane bytes vs K | Extra 32-byte sector bytes vs K | Sum spacing saved vs K with one poll |
| --- | ---: | ---: | ---: | ---: |
| K / K | 10,589,101,744 | 0 | 0 | 0% |
| M / M | 10,731,839,152 | 18,270,388,224 | 4,567,597,056 | .425487% |
| E / E | 10,731,839,152 | 18,270,388,224 | 4,567,597,056 | .765445% |
| K / shared | 10,660,470,448 | 9,135,194,112 | 2,283,798,528 | .397623% |
| Shift / shared | 10,731,839,152 | 18,270,388,224 | 4,567,597,056 | .494043% |
| Product / shared | 10,731,839,152 | 18,270,388,224 | 4,567,597,056 | .314207% |

LDG counts include predicated carry instruction sites. The byte
deltas use only the unpredicated transform loads that change. The
shared-offset middle rereads the fourth word of a 16-byte inverse
base-8192 root at instructions 855 and 856, scalar first. That adds
45,056 warp reads per step. Signed outer columns add the same count
for forward base 32. At each site two consecutive roots occupy one
aligned 32-byte sector per warp before caching. E also issues 45,056
extra uniform constant loads (`ULDC.64`) on the final inverse column.

At one successful poll per block per grid barrier all pairs issue
5,347,042,325 shared-load sites, 5,346,383,800 shared-store sites,
4,671,412,284 global-store sites, 857,817,104 `BAR.SYNC` sites,
678,045,960 `BSYNC` reconvergence sites and 1,254,874,808 shuffles.
The 8,928,120 block arrivals each issue one atomic and one polling
load. Product shortens the encoded spacing at instruction 16 from
five to four for all 32 warps. This saves 285,699,840 spacing units
in the table. Each additional spin costs another load, 12 visits
and 50 spacing units. A mean 0.79937 more spins per arrival would
erase the 356,843,520-unit advantage of Shift / shared over M / M.

The counts describe isolated builds. Actual spin counts, cache
reuse, DRAM traffic, bank conflicts and elapsed time are unknown.
The [previous hardware trial](gfn_discovery_signed_middle.md)
measured a 0.166889% loss for M and a 0.260613% gain for E on GPU.

Run against the [built archive](gfn_discovery_signed_branch.md#resources-and-reproduction).
The final local audit used 1.67 CPU seconds at nice 19, with peak
RSS 97,075,200 bytes.

~~~sh
python -B gfn_discovery_signed_traffic.py --archive TRIALS
~~~
