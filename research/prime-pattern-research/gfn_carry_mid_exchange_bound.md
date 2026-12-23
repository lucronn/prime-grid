# Can a short producer history certify free separator order?

## Protocol · December 21, 2026

Hold the multiply order fixed and allow every separator
permutation consistent with explicit register conflicts.
Reprice each region against its original four-unit
[producer schedule](gfn_carry_mid_interleave.md#repricing-producer-spacing), leaving the
boundary and residual costs fixed. Test whether the savings
can cover 13,818,560 distance units. First drop all producer
constraints beyond the last two sites to obtain an upper
bound on savings. If inconclusive, include the third site.
Use both compiled shifts and both multiplier orders.
Cap the [independent recurrence](gfn_carry_mid_exchange_bound.py)
at 75,000 states per region and width and 350,000 overall.
Stop on a cap. Check both answers against exhaustive
permutations of small instances, including cases where the
two-site relaxation strictly overstates savings.

## Recurrence

Each instruction has one bit. The unfinished mask determines
the legal next instructions. Each multiply requires the
preceding multiply. Every write after a read or write of
the same register, and every read following a write, also
requires the earlier instruction. Each read's latest writer
in the initial order is therefore invariant.

Store the earliest next free issue time T for each unfinished
mask, preceding multiply surcharge and three masks of consumers
owing three, two or one extra units. An instruction waits for
the maximum applicable charge. Its issue gap g from the previous
site is one plus that wait. T increases by g. The new producer's
consumers owe three. When g is one, the former three becomes
two and the former two becomes one. When g is two, the former
three becomes one. Larger gaps clear all older waits. In the
two-site relaxation discard the transfer from two to one, which
would retain a producer at distance three.

Discard a consumer bit when its required unfinished predecessors
already force it outside the retained history or beyond the
remaining delay. For example, a consumer with two required
predecessors cannot issue at either of the next two sites.
For a given unfinished set, a prefix at least three units later
than the earliest can also be discarded. By the later free
time every outstanding charge on the earlier prefix has elapsed.
It can use the later continuation at those issue times. Issuing
earlier wherever possible preserves feasibility for the same
order. No producer four or more sites back can bind at delay
four, so three sites suffice for the exact minimum.

## Results

| Role | Two-site ceiling | Three-site optimum |
| --- | ---: | ---: |
| Carry | 1,245,344 | 1,245,312 |
| Forward | 3,716,064 | 3,578,784 |
| Inverse | 2,772,000 | 2,548,480 |
| Middle | 7,118,848 | 6,713,344 |
| Total | 14,852,256 | **14,085,920** |

The exact saving exceeds the target by **267,360**. The
two-site ceiling overstates that margin by 766,336. Carry
includes 64 from separator-only regions. Both shifts and
both multipliers agree. The census used 352 distinct live
instruction strings, with 77 requiring search. The two-
and three-site passes used 91,694 and 184,146 states, with
peaks 29,998 and 60,058. No cap applied. All 60 short
problems agreed with exhaustive enumeration over 194
legal permutations. Three gave strictly different optima.

The result concerns the internal distance model. Recovering
the saving on hardware would require a legal implementation
and paired sustained measurements including boundary effects.
Credit zero elapsed savings.

## Reproduction

Use the [existing disassemblies](gfn_carry_mid.md#reproduction).

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B gfn_carry_mid_exchange_bound.py "$one_root" "$four_root"
~~~

The final independent check used .98 M4 CPU seconds, 1.00
elapsed and peak RSS 32,653,312 bytes. Including the pilots,
2.43 CPU and 2.52 elapsed seconds. No new compilation,
accelerator use or cloud work.
