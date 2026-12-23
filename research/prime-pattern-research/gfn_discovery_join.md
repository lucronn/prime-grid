# Fusing the last reduction and inverse root in the primality square

## Protocol before compiling · December 22, 2026

In the [current K transform](gfn_discovery_centered_pair.md)
each of the two joined 64-bit octet dots first undergoes a
Montgomery reduction. The first then folds and the other
multiplies by the inverse root. Test computing the final
representative directly from one mixed signed and unsigned
fixed-point dot on the two 32-bit halves. Keep the ordinary
eleven-field input, K root bank, 17 preceding levels, physical
permutations, carry and independent proof costs. A source count
of four and five products or multiply-adds for the two results
could replace five and six arithmetic instructions respectively.
That would save at most 16 × 45,056 warp visits on the middle
per full square before extra constants. The exposed dependence
chain can also change. Compare the new rule on one side and
on both sides. Count constant generation, wider arithmetic and
any extra loads.

* Check the unit and the signed inverse, the two possible
  orientations, exact congruence and admissible signed range for
  all 64 eligible fields. Use floor(t/2) on the weighted side.
  Also price a fixed sign-dependent quarter-word bias and
  fixed unit multiplier four. Test a bias omission, wrong low
  coefficient and wrong limb signedness. Bound every later
  inverse stage to its established carry cap.
* Replay every physical root selector with the actual code
  and short integer square controls including deliberate
  damage. Require independent integer checks, agreement on the
  final residue and signed caps. Check two full configurations
  against independent negacyclic coefficients and two consecutive
  full-width steps, carries and checkpoint controls under UBSan.
  Keep all original timing sources frozen and use separate
  generated variants.
* Reject candidates with extra spill traffic, broken residency,
  or lost arithmetic equivalence. Compare Clang sm_75 output
  and, when available, the linked device instructions at both
  multipliers and the full interval prices. Require reductions
  in both summed instruction visits and issue spacing before a
  matched device trial. Check wait sites, width, occupancy,
  memory, schedule and both launch lengths. Static counts earn
  zero elapsed credit. The campaign price stays at 95,750.485438
  conditional T4-years pending matched elapsed replications.

Keep one low-priority CPU thread, offline inputs and zero GPU
requests for this experiment. Use only the existing arithmetic
fixtures. Reserve all candidate outcomes and tags 7–15.

## Decision after the sanity check

The arithmetic passes the host tests. Keep the measured K implementation
in the cost model. All eight alternatives emitted more virtual
instructions in the middle kernel than K. This result supports
deferring a GPU request. Actual device throughput is unresolved.

## Exact reduction and signed bounds

Let \(R=2^{32}\), \(K_0=R/4\), \(h=\lfloor q/2\rfloor\). Split
the signed dot \(S=HR+L\) with \(0\le L<R\). For a centered
inverse root \(w\), let \(t\) be the nearest integer to \(Rw/q\).
Set \(v=w(q-2)\bmod R\) in the unsigned range. Since \(2^{19}\)
divides \(q-1\), \(q(2-q)=1-(q-1)^2\equiv1\bmod R\).
Thus \(e=(qv+w)/R\) is integral and equals the nearest integer
to \(qv/R\). Evaluate

\[
 A=Ht+Lv+b,\qquad z=Hw+Le-q\lfloor A/R\rfloor .
\]

Then \(Rz\equiv Sw\pmod q\). Replacing \(A\) by its low 64 bits
changes the quotient by a multiple of \(R\), preserving the low
32 bits of \(z\). The unit side uses \(w=1,t=4,b=0\) and
\(e=(q-1)^2/R\). It needs no variable quotient slope.

The centered inputs to each octet are bounded by \(h\). Each
wrapped product's weighted operand is bounded by
\(u=\lfloor(qR/2+h^2)/R\rfloor\ge h\).
At most seven of the eight terms wrap. Both signed combinations
therefore satisfy \(|S|\le D=2h(h+7u)\). Write
\(m=\lceil D/R\rceil\), so \(|H|\le m\). Expanding the quotient gives

\[
 z=q\{A/R\}+\big(H(Rw-qt)+Lw-qb\big)/R .
\]

The unit error numerator is bounded by \(m|R-4q|+R-1\).
For \(b=\lfloor t/2\rfloor\), \(|Rw-qt|\le h\) and
\(|Rw/2-qb|\le 3q/4\). Centering \(L\) at \(R/2\) gives
\(|Lw-qb|\le Rh/2+q\). For \(b=\operatorname{sign}(w)K_0\)
the bound is \(qK_0\). Taking the integer floor of the applicable
error bound divided by \(R\) gives a pad \(p\) with
\(-p\le z\le q+p\). Each biased pair sum and ordinary difference
is bounded by \(q+2\max(p_{\rm unit},p_{\rm root})\).

The [independent checker](gfn_discovery_join_check.py) propagates
that bound through eight pairs of stages. At the final weighted
output, substitute the actual absolute centered residual of
\(R\sqrt{-1}\bmod q\) for the generic bound \(h\). Both choices
of the order-four root give the same absolute residual. The plain
output attains its extrema at the interval ends or adjacent to
a rounding cut. With the generic residual the resulting upper
bound exceeded the established carry cap in 34 fields by up to
eight units. The sharper bound fits all 64 field caps. A separate
comparison used [the original caps](gfn_discovery_parity_check.py)
and checked equality of the two field lists.

| Quantity | Maximum across the 64 fields |
| --- | ---: |
| Absolute joined dot | 5,419,665,401,996,902,400 |
| Unit pad | 162,467,929 |
| Inverse pad | 438,029,613 |
| First sibling bound | 1,979,685,467 |
| Later absolute bound | 2,141,433,670 |
| Final carry input bound | 800,587,775 |

The minimum signed margin to \(2^{31}\) was 6,049,978. The minimum
field modulus minus its corresponding carry bound was 9,437,186.

## Scope of the checks

* The independent integer check passed 82,447 comparisons and
  detected 1,856 damaged low coefficients.
* The [generated-code check](gfn_discovery_join.cpp) verified
  all 8,388,608 inverse selectors and their rounding residuals,
  each with a positive and a negative synthetic dot. It verified
  both output bounds, both inverse biases and identical root banks.
  It compared 24,576 sampled sixteen-term squares, or 393,216
  coefficients, against direct ordered products across both
  orientations. Every sampled row detected incorrect scale and wrap
  sign. The original signedness control shifted the input by one
  radix. The strengthened check sign-extends the low limb during
  multiplication at fixed input and detects all 8,388,608 errors.
  Omitting the inverse bias exceeded the certified pad in 58,107
  synthetic cases. Reachability of these dots in a real power is open.
* With both sides fused and half-quotient bias, the physical host
  replay checked 46,137,344 coefficients against independent
  negacyclic squares at \(d=484\) and \(d=538\).
  Corrupting the scale changed
  2,097,152 outputs per plane and corrupting a root changed 1,835,008.
* At \(d=484\) two consecutive full-width squares passed the
  [connected replay](gfn_discovery_parity_chain.cpp), including
  142 scheduled epochs, two carries, dense and sparse checkpoint
  restores and the negated wrap. The nearest-only control missed
  636,298 positions. Five modified transfers and three parity faults
  per restore were detected. The C++ runs used UBSan. These checks
  exercise parts of a primality test on existing fixtures.

## Compiler result

The portable expressions introduced extra 64-bit multiply-adds.
The follow-up forced 32-bit operands with a 64-bit result for the
unsigned low and signed high products. In the double fusion this
cut the generic 64-bit multiply-add count from 40 to the control's
16. Both field plans gave identical opcode counts. Each middle
kernel retained two barriers, 57 global loads, the same memory
instruction signatures, and zero virtual local loads, stores or
calls. The six other kernels matched the control's flow, memory
and mnemonic sequences on each plan.

| Middle kernel | Clang PTX | Explicit wide products |
| --- | ---: | ---: |
| K control | 1,901 | — |
| Unit only | 1,924 | 1,907 |
| Inverse only | 1,926 | 1,908 |
| Both, half-quotient bias | 1,947 | 1,912 |
| Both, quarter-word bias | 1,948 | 1,913 |

The original 16-instruction hypothesis would account for
\(16\times45{,}056\times1{,}584/230{,}917{,}687{,}284\),
or 0.494505% of the [control's native visits](gfn_discovery_signed_branch.md#compiler-results)
if each source saving removed one visit with zero added cost.
This ratio measures proposed work only. A native CUDA build was
unavailable on the Mac for this check. Linked instruction visits,
issue spacing, spills, occupancy and elapsed savings remain open.
The device-only assembly received frontend compilation only.

## Cost audit

The [42-bit schedule](gfn_discovery_prefix42.md) reproduced
3,603,715 surviving cells, the phase and ordering digests and the price
95,750.485438 T4-years. Primary powers cost 90,312.198294
T4-years, 94.320356% of the total, or 20.732307 T4-days per job.
A 1% reduction confined to the 312,013,152 priced mixed steps
at 5.386190571241010 ms would save 847.304793 T4-years at fixed
overhead. The current arithmetic experiment receives zero credit.

At 1,591,069 jobs the assumed prime frequency of one in 2,274,945.25
gives 50.311068% gross under independence. With the recovery and
supply model the score is 50.008899%. Replaying the same count
with relative yields .99975, .99974 and .99 gave 50.000210%,
49.999863% and 49.660167%. This brackets the [previous sensitivity](gfn_discovery_grid_t4.md#break-even-check-on-the-extra-depth).
Deep survival, prime yield, failures and sustained speed are model
inputs. The 82.232432-bit screen is projected from shallower data.
The [prior connected T4 comparison](gfn_discovery_signed_middle.md#connected-t4-result-and-sanity-check)
reached 6,364 of 332,504,890 steps on one known composite.

## Reproduction and resources

Use the [offline single-thread environment](gfn_discovery_prefix42.md#reproduction)
with assertions enabled. Run the following from the project root.

~~~sh
python -B gfn_discovery_join_check.py
python -B gfn_discovery_join.py local
python -B gfn_discovery_join.py physical --mode both
python -B gfn_discovery_join.py chain --mode both
python -B gfn_discovery_join.py ptx
~~~

For the price audit, use the original prefix inventory, limits,
ceilings and costs with sampling enabled and the nominal quota.
For each yield call the delivery function in
[gfn_discovery_height_blocks.py](gfn_discovery_height_blocks.py)
with the same quota, decimal yield and 322,930,246,719 windows.

| Final local run | User + system CPU seconds | Wall seconds | Peak resident bytes |
| --- | ---: | ---: | ---: |
| Integer range check | .34 | .47 | 28,672,000 |
| Strengthened selector and row check | 8.19 | 17.65 | 154,042,368 |
| Physical host replay | 15.69 | 18.41 | 189,087,744 |
| Connected replay | 28.55 | 37.34 | 351,797,248 |
| Two plans and nine PTX builds each | 49.27 | 77.20 | 181,075,968 |
| Inventory, delivery and costs | 22.20 | 28.77 | 366,198,784 |

Earlier development runs corrected an unused centering helper and
a branch assertion that also covered the cooperative exterior.
The first successful local and single-plan compiler passes used
6.86 and 13.46 CPU seconds respectively. The separate field-list
and carry comparison used 2.34 CPU seconds. All computations were
local on a low-priority M4 thread with zero GPU requests.
