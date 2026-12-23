# What could unrestricted permutations save?

## Counting argument · December 21, 2026

Use the [interleaving study's stretches](gfn_carry_mid_interleave.md)
and the [observed adjacency charge](gfn_carry_mid_cost.md).
Allow any permutation of the movable sites in each stretch,
ignoring register conflicts and the order of both streams.
For the centered build, the minimum charge falls from
75,780,096 to **49,751,200** under this relaxation. Even
this idealization requires changes to both the cooperative
pipeline and the middle to close the full distance gap.

Write \(\ell,h,s\) for counts of IMAD, IMAD.HI and
separators. Only consecutive multiplies incur a charge,
one when the first is low and three when it is high.
A run of multiplies can have at most one uncharged tail.
With fixed nonmultiply neighbors there are at most
\(s+1\) tails. For capacity c define

\[
 f(c)=(\ell+h-c)_++2(h-c)_+,\qquad x_+=\max(x,0).
\]

At least \((\ell+h-c)_+\) multiplies pay one unit and
at least \((h-c)_+\) of those pay two more. This bound
is attained by choosing up to c tails, taking high
multiplies first. Put any remaining multiplies before
the chosen tails and separate the resulting runs with
the available separators. With no external multiplies
the answer is \(f(s+1)\).

### Boundaries

Let p be the charge of a fixed predecessor if followed
by a multiply, with p zero for a separator or start.
Let r be one if the fixed successor is a multiply and
zero otherwise. Include the incoming pair and the
outgoing pair in the score. Assume at least one
movable multiply. If the first site is a multiply,
pay \(p+f(s+1-r)\). Each separator can protect a tail
and the end can protect one more exactly when r is zero.
For r one any unprotected multiplies can go in the
final run. If the first site is a separator, spend one
separator and pay \(f(s-r)\). Minimize these expressions
when \(s>0\), and take just the first when \(s=0\).
A nonempty all-separator stretch incurs zero. Empty
stretches leave a direct charge \(pr\).

These formulas use a common multiplicity for a stretch
and its incident pairs. Two adjacent independently
movable stretches could have coupled endpoints. The
[checker](gfn_carry_mid_free.py) rejects that case and
checks the actual external neighbors. For these kernels
every stretch has a fixed gap to the next and no incident
external charge. Independently summing every adjacent
multiply pair over the full path reproduces the
interior-only charge for each role.

### Replay

The checker enumerated all ternary words of lengths
one through nine, three predecessor prices and two
successor types. All 177,138 cases gave the predicted
minima when grouped into 1,314 multisets with boundary
conditions. Ignoring boundaries failed 778 minima.

For each active path, split on branch, call and
reconvergence entries, changes of multiplicity and
every operation outside the specified single-destination
set. A mixed stretch contains both a multiply and a
separator. Both timing shifts and multipliers agree.

| Role | Stretches | Mixed | Observed | Minimum | Maximum reduction |
| --- | ---: | ---: | ---: | ---: | ---: |
| Carry | 131 | 24 | 7,406,624 | 5,571,296 | 1,835,328 |
| Forward | 69 | 28 | 15,521,088 | 9,881,696 | 5,639,392 |
| Inverse | 35 | 10 | 14,349,984 | 8,538,464 | 5,811,520 |
| Middle | 113 | 40 | 38,502,400 | 25,759,744 | 12,742,656 |
| Total | 348 | 102 | 75,780,096 | 49,751,200 | 26,028,896 |

Holding visits and the residual fixed, the initial
distance penalty is 13,818,560. The entire pipeline
alone falls short by 532,320, and the middle alone
falls short by 1,075,904. The joint ceiling exceeds
the gap by 12,210,336. Any tighter order constraints
can only reduce this potential. Native issue distances,
spills and achievable timing require a new legal
schedule and a matched measurement. Credited elapsed
saving stays at 0% for the [campaign](gfn_skip_weave.md#campaign-sensitivity).

Use the same build roots as the [cost replay](gfn_carry_mid_cost.md#replay).

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B gfn_carry_mid_free.py "$one_root" "$four_root"
~~~

The M4 run took 0.14 CPU and 0.15 elapsed seconds, peak
31,490,048 bytes. With three preliminary probes it took
0.29 CPU and 0.34 elapsed seconds at that peak. No device
time was used.
