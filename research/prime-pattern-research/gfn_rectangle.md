# A rectangular generalized Fermat family with shared screening

## Protocol · December 21, 2026

Earlier [four-prime products](gfn_cross_panel.md)
admit reusable powers but their fixed-shift list
has just 105,634 inputs. The wider [odd list](gfn_universal_witness.md)
has millions, with a direct screen per candidate.
Change the split between the power of two and
the odd part of B without increasing the radix
range. Test a complete rectangle with enough
distinct inputs for 50% modeled discovery.

* Use \(L=2^{22},\ B=2^{44}xy,\ N=B^L+1\).
  Take every prime x in [409237,444557] and
  every y coprime to six in [96509,104803].
  The proposed size is 2,766 per side. Require
  distinct legal B in the existing six-field
  arithmetic window, at least 100 million decimal
  digits, no overlap with the shift-53 family,
  and a common deterministic base-three proof.
  Independently check the width by directed
  logarithms, all axis conditions, and small
  matched proof analogues. Do not assume a
  physical shift-44 carry implementation exists.
* For every eligible prime through 32 bits
  compute two lists of powers and match one
  list against negative inverses of the other.
  Retain all repeated keys. Verify the exact
  first-mark census independently, including
  no missed collisions. Report digests, distinct
  exclusions, hit multiplicities and live rows.
  Compare direct and pair work on the same
  controls. Require at least 6 million actual
  survivors. Preserve each unresolved label.
  No large deep sieve, GPU or cloud trial.
* Check two additional bands through 36 and
  40 bits on 4,096 uniform distinct 32-bit
  survivors by Random(20261221455) in row-major
  order. Use direct powers for this pilot. Compare
  to the finite product of local fractions and
  32/b, reject the supply pilot below .90 times
  32/b in either band. Include simultaneous 95%
  bounds. Derive a sufficient condition for the
  rectangular structure to preserve the usual
  supply moments under an explicit random model.
  Treat systematic dependence as an open risk.
* For every final b from 70 through 82, test the
  whole rectangle, with no screening credit for
  thinning, no Mersenne prefix and no premium
  witnesses. Use the [existing floor](gfn_witness_budget.md)
  .500087571661 with two execution debits for
  the primary comparison, also one as a sensitivity.
  Use the same lower supply mean \(.90C_{32}32/b\),
  variance bound 100 times the mean, chord
  shortage cost and conditional rate
  \(1.781072417990198 b/333192839\). Find the first
  sufficient quota and verify both adjacent scores.
  Cover the actual mixed/plain counts, original
  fast slot price floor, 10% checks and retries,
  setup, 41 wide paths, 82 generic powers,
  independent proof and 100 winning years. Reprice
  mixed-phase work in checks, retries and generic
  confirmations. Include 1 hour for generation.
* Use the per-position [T4 calibration](gfn_screen.md)
  including its 25% overhead as a **unit** per
  axis and progression position. Price complete
  generation, filtering, axis powers, inversion,
  table creation, probing, output, hit validation
  and transfer at 1, 4, 16 or 64 times this unit
  for sensitivity only. Include all positions
  above depth 32, with at least 60 s per axis
  through 61 bits. Charge no speedup on the main
  power for the different shift. Also test 2%
  and 5% additional primary expense and combined
  stress at .80 supply, 200 dispersion, .99 rate.
  Require at least 5% modeled savings against
  134,637.07 T4-years at 4× screening price,
  allowing 2% extra primary expense. Give the
  break-even all-in screening rate for this gate
  and the corresponding comparison to the lower
  [pooled price](gfn_coded_live.md#matched-cost-results).
  Keep a direct-screen control on the same new
  inputs. No throughput claim from a host ratio.
  Stop on invalid arithmetic or inadequate supply.

### Additional supply control before the pilot

The independent preliminary census found 6,664,809
survivors. Confirm its full hash, all 44 lists
and a 128 by 128 direct subrectangle before the
sample. In addition to the independent uniform
unit model, respect integer multiplicative
relations among y values by assigning a fresh
uniform unit per underlying odd prime. Prove
a variance bound in terms of y pairs sharing a
squarefree kernel. Count the kernel multiplicities
and test the predicted dependence on tiny complete
groups. Account for which inputs are certainly
units and for the assumptions still required at
new q. For the quota comparison, charge the full
per-axis unit starting at depth 32, and multiply
the entire fast-slot allowance for the 2% and
5% sensitivities. Use 4,625 s setup and size
generic confirmations for the longer mixed part.

## Census and proof

There are **7,650,756 distinct inputs**. Each x
is prime and greater than every y, so it is the
unique largest prime divisor of D = xy, with
valuation one. This also rules out perfect powers
of B. Every D is odd, so the 2-adic valuation
distinguishes this list from the shift-53 list.
Directed logarithms give the following endpoints.
The odd prime x and the power of two in B exclude
an exact decimal or binary power at either end.
Adding one cannot cross a width boundary since
the new value is odd and exceeds one.

| Quantity | Minimum | Maximum |
| --- | ---: | ---: |
| D | 39,495,053,633 | 46,590,907,271 |
| Decimal digits | 100,000,020 | 100,300,997 |
| Bits | 332,192,874 | 333,192,697 |
| Mixed steps | 147,643,497 | 148,643,320 |
| Plain steps | 184,549,375 | 184,549,375 |

Since \(N\equiv5\bmod12\), a prime gives
\(3^{(N-1)/2}=-1\bmod N\) by quadratic reciprocity.
Conversely this congruence forces the order of 3
at each prime divisor to be a multiple of
\(2^{44L}\). This exceeds \(\sqrt N\) because
\(D<2^{44}\). Thus the test is deterministic.
It agreed with FLINT on 105 small analogues
including seven primes. No target-sized power
was evaluated. All survivors retain unknown labels.

A prime divisor q has \(q=1+2Lk\) by the order
of B. For each of the 44 primes below \(2^{32}\)
the [driver](gfn_rectangle.py) matches
\((2^{44}x)^L\) to \(-1/y^L\) by a prefix-product
batch inverse with one inversion. Each equal key
retains all indices. These primes exceed every
axis entry. A future position sieve including
composites needs a unit check before inversion.
A nonunit y with \(1<y<q\) proves q composite.
Skipping such a modulus requires exhaustive
coverage of the smaller prime moduli. Validate
any reported divisor directly before exclusion.

The first 128 by 128 control gave 2,251 matching
hits, .01495 direct and .01317 shared CPU seconds.
The full joins took .341 CPU seconds before
validation. Independent uint64 squares checked
every hit. An agent used sorted lists, direct
powers and multiplicity counts to match the
complete first-strike array. Of 1,050,846 hits,
**985,947 distinct inputs** were excluded. For
0 through 4 hits the histogram is 6,664,809,
923,607, 59,855, 2,411 and 74. Surviving counts
range from 2,349 to 2,462 per x and 2,352 to
2,465 per y. The nominal 1,383× reduction in
axis power count on the raw grid excludes lookup,
inversion, repeated hits and transfer costs.

The [direct pilot](gfn_rectangle.cpp) used scaled
integer products for the next 9,704 primes and a
seed of \(2^{44+128}\bmod q\). Python powers
confirmed all 790 new first strikes and the full
first-strike search on the first 16 sampled rows.
An independent progression sieve and compensated
binary64 fused multiply-add reductions matched the
entire sample and first-strike array. SHA-256 over
little-endian row-major first k (uint32, zero if
live), sampled D (uint64) and its additional first
k (uint32), respectively, gave

~~~text
157708795c2725d0281ef91d3548f60590ab92068a1e5e4ea38527b26fbb4327
130f913ffc7d330e55d91353118026988045f4e9717b811ec5d86a6b138b87bc
1773156ca56ab5c56bb7bfd7269421bcbdd03a36d7ac1b5590fb3828a16040ad
~~~

| Depth | Live of 4,096 | Fraction | Local product | 32/b | Simultaneous 95% |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 36 | 3,684 | .899414 | .899179 | .888889 | [.876286, .922542] |
| 40 | 3,306 | .807129 | .809290 | .800000 | [.784001, .830257] |

The without-replacement Hoeffding radius
\(\sqrt{\log(80)/8192}\) covers both bands by
a union bound. Both lower endpoints pass the
registered gates. These intervals describe the
fixed shallow population only.

## Dependence from sharing axes

Fix the graph of earlier survivors. In a model
with fresh independent uniform units per axis
and prime q, an edge is removed with probability
\(a_q=L/(q-1)=1/(2k)\). On a forest, integrate
out leaf variables one at a time. This gives
independence, in particular for any pair, even
with a shared vertex. Four-cycles can be dependent.

For a closer model, sample independent uniform
units per underlying odd prime at each new q
and extend multiplicatively. The distinct x rows
use independent units conditional on all y. Within
a row the common x randomizes one product
independently of the ratio \(y/y'\). Its ratio
is uniform if the valuation differences have gcd
one, by Bézout. For a gcd \(d\ge3\), the reduced
integer ratio greater than one would be
\((a/b)^d\) with a and b odd and \(a\le47\).
But \((47/45)^3>104803/96509\). The only other
case is d = 2, exactly a shared squarefree kernel.
For \(y=ct^2\), the possible t span less than 14
and are coprime to six. There are at most five.
The actual kernel sizes 1, 2 and 5 occur 2,753,
4 and 1 times, or 28 exceptional ordered pairs
per row.

In these pairs the ratio is uniform on squares.
The L roots of \(-1\) all have the same quadratic
character, since their exponents in a primitive
root are \(k(2j+1)\). Joint removal probability
is \(2a_q^2\), checked on complete small groups.
The pair survival ratio to independence is
\(1+1/(2k-1)^2\). Over all future positions its
log is at most \(1/1023^2+1/(2\cdot1023)<.00049\).
For n live edges with future survivor count S
and \(\mu=n\prod_q(1-a_q)\), at most four
exceptional neighbors per edge give
\[
 \operatorname{Var} S\le
 (1+4(\exp(.00049)-1))\mu<1.002\mu .
\]
This is a model calculation. Fixed integer residues
at deep primes, the actual mean, and prime rates
conditional on the screening history require
separate evidence.

## Matched cost results

The [shortage bound](gfn_witness_budget.md) reduces
to one uncapped population. Use
\(m=.90C_{32}32/b,\ V=100,\ p=1.781072417990198b/333192839\).
Require conditional success at least p given the
counts, selected order and earlier misses. With
\(A=(\sqrt{(m-n)^2+Vm}-(m-n))/2\), the floor
score is \((1-(1-p)^n)(1-A/n)-.0020021d\)
for d execution debits. For \(n\le m\) the
derivative times \(n/(1-e^{-z})\) is
\(R+(1-R)A/n-A'\), with \(z=-n\log(1-p)\)
and \(R=z/(\exp z-1)\). It is positive because
\(A'\le.5,\ z<1.2,\ 1\ge R>.5\). Binary search
with 55-digit arithmetic checked adjacent quotas
at every depth. At 77 bits, m = 2,492,811.68
and p = .0000004116012. The first sufficient
quota of **1,704,105** gives .500087721546 with
two debits, against .500087517464 for one fewer.
An independent decimal calculation matched the
quota, scores, costs and break-even rates.

Use the original fast price 2,206,533.442829 s
including setup and 10%, multiplying the whole
slot by the stated premium. Under the [check
rates](gfn_stream.md), 148,643,462 mixed and
184,549,375 plain steps need 142 mixed and 174
plain full spans plus two capped plain tails.
With nine rows at spacing 3,276 this costs
143,757.15 s, leaving 56,416.34 s of the original
10% per job. Even at 5% main premium a retry
costs 12,265.20 s in this model. Every plan funds
at least 1,500,000 slots and at most 1,914,013,
so the old 3,848,014 retries fit even at minimum
slack. Unused jobs release more. The same
[incident and restart assumptions](gfn_witness_budget.md#joint-retry-sensitivity)
are required. Fixed reserves include one hour
for generation, 100 years for the win, 41 wide
paths at 3,045,904 s and 82 generic powers at
4,330,123.29 s for disputes, proof and independent
replay. Their total is 115.21 T4-years.

Write \(u=64.9765088/2^{38}\) s, or .23638316 ns.
Screening costs \(5532fu(2^{b-23}-512)\) seconds
at f units per axis-position including all
overheads. The [T4 calibration](gfn_screen.md)
only covers the older shift-53 arithmetic through
72 bits. Both the deeper shared rate and the
shift-44 primary premium are assumptions. This
table minimizes projected two-debit T4-years over
integer depths 70 through 82, with depth in
parentheses.

| Primary premium | 1 unit | 4 units | 16 units | 64 units |
| ---: | ---: | ---: | ---: | ---: |
| 0% | 119,233 (78) | 122,254 (77) | 125,431 (75) | 128,782 (73) |
| 2% | 121,560 (79) | 124,637 (77) | 127,877 (75) | 131,296 (73) |
| 5% | 125,044 (79) | 128,211 (77) | 131,547 (75) | 135,066 (73) |

At 2% and four units the total is **124,636.58**
T4-years, including 121,535.48 primary, 2,985.89
screening and 115.21 fixed. On the same inputs
with a direct one-unit screen per 32-bit survivor,
depth 77 costs 1,020,982.68 years. The best direct
point on this grid costs 140,829.44 at 70 bits,
so shared screening saves 11.50% or 1.1299×
against this uncapped control. With one debit the
shared total is 123,938.29. With two and combined
stress (.80 supply, V = 200, .99 rate), it is
125,879.10 at 77 bits and 1,721,527 tests.

| Prior plan | Years | Saving | Speedup | Max ns at 2% | Max premium at 4 units |
| --- | ---: | ---: | ---: | ---: | ---: |
| [Mixed](gfn_witness_budget.md) | 134,637.07 | 7.43% | 1.08024× | 1.98060 | 4.7432% |
| [Pooled two-code](gfn_coded_pair.md) | 129,761.73 | 3.95% | 1.04112× | .51394 | .8561% |

The last two columns are limits for a 5% saving
at fixed depth 77. Only the mixed comparison clears
that gate at the stated prices. No pooling credit
is applied to the new arithmetic. A larger primary
premium or poor throughput could erase the saving.
Keep the mixed reference pending validation.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_rectangle.py
~~~

Three low-priority M4 runs including the individual
stages and final combined replay took 7.09 CPU and
7.67 wall seconds, maximum RSS 243,056,640 bytes.
Independent axis checks, sorted joins and direct
pilot used another .05, .62 and .89 CPU seconds.
No accelerator or cloud work. Next verify carry
splitting, signed packing, lazy normalization and
the bridge for 36-bit D. Then test shared screening
at full proposed modulus widths on host controls.
