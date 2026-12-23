# One checked endpoint on the extra generalized Fermat bases

## Protocol · December 20, 2026

For \(N=B^L+1,\ B=2^sD,\ L=2^j\) with D odd,
\(3\mid D,\ 5\nmid D,\ D<2^s\), the [previous
reciprocity calculation](gfn_early_sign.md) forces
\(3^{(N-1)/(2L)}=1\) at a prime if \(s>2(j+1)\).
A checked endpoint other than one rejects the candidate.
Test two ways to handle the remaining cases.

* Route **every** plus-one result to a full base-five
  proof and independently confirm a winner. Compare
  with the protected earlier-sign route. A plus one
  alone can never serve here as a proof without a
  further theorem. Try modifying only late monomials.
* Replace the entire base-three stream on this cohort
  by a base-five stream. Independently test the agents'
  sparse alternative \(A=1+2B^{L/2}\), its signed
  rotation and its conjugate as a negative control.
  Look for a single deterministic yes/no endpoint.
  Also check odd \(15\mid D,\ 7\nmid D\) with a
  negative base-seven character. Reject on any
  false acceptance or rejection under exact arithmetic.
* Use fresh shifts 14 and 17, \(j=3,4,5\), odd
  \(1501\le D<4096\). Check the theorem on every
  applicable case by separately evaluated powers
  and FLINT primality. Compare the earliest guaranteed
  plus-one with one and six additional levels. Test
  selected complete base-five and base-seven streams
  against direct powering, including a wrong seed,
  bit and base. Test deliberately unqualified witnesses
  and a toy pseudoprime outside the target family.
  This is a deterministic identity check. Assign no
  frequency transfer from small pseudoprimes.
* Reconstruct the 67-bit extended price from the
  [original exposure](gfn_early_sign.md) using the
  primary and replay budgets. Separate mathematical
  correctness of the plus-one route from its unknown
  fallback incidence. Charge for all confirmations,
  disputes, retries and both screens. Price a direct
  scalar primary at its original price only as a
  sensitivity. Find the slowdown eliminating the
  gain and the one-year capacity at the two replay
  prices. Count legal additional base-seven inputs
  with independent residue checks. No GPU or cloud.

## A definitive test in one power

For every input here \(N\equiv1\bmod4\). At a prime,
Euler's criterion gives minus one at exponent
\(e=(N-1)/2\) for any witness with Jacobi symbol
minus one. Conversely a minus one forces the order
of the witness at **each** prime divisor to contain
\(2^{sL}\). Since \(D<2^s\), every such divisor
would exceed \(\sqrt N\). This proves primality.
The argument applies to the exact endpoint of a
correctly executed stream.

* Use five whenever \(5\nmid D\), as \(N=2\bmod5\).
  Starting with the witness and reading the bits of
  \(D^L\) after its leading one, square and multiply
  by the witness for each set bit. Append \(sL-1\)
  plain squares. This costs the same number of
  operations for five and three. Both the initial
  seed and all selected multipliers must change.
* When \(15\mid D\), at \(j=22\), the nonzero
  residues of B raised to L give fourth powers
  modulo seven. Thus \((7/N)=-1\) exactly for
  \(B\bmod7\in\{2,3,4,5\}\). The resulting D classes
  modulo 210 are 15, 45, 165 and 195. Direct counting
  and subtraction both give **264,040** additional
  raw bases and 198,029 outside this rule. No extra
  survivors or rate credit enter this schedule.
* An independent witness for the five class is
  \(A=1+2u,\ u=B^{L/2}\) for \(j\ge3\). Then
  \(u\equiv1\bmod5,\ 4N=(2u-1)A+5\). Hence
  \((A/N)=(N/A)=(5/A)=(A/5)=-1\).
  The conjugate \(1-2u\) has character plus one
  since their product is five modulo N. Also
  \(2-u=-uA\bmod N\) has the same Euler endpoint
  as A, since \(u^2=-1\) and \(4\mid e\).
  Multiplication by A takes two halves \((x,y)\)
  to \((x-2y,y+2x)\). A physical implementation
  must recover both unscaled coefficients before
  combining their signed contributions.

On the extension, a checked \(Y_{j+1}\) other than
one rejects by [reciprocity](gfn_early_sign.md).
An equality can be handed to the full test above.
Changing a late state to \(\pm B^t\) times itself
only adds a known monomial factor, squared at each
later step. Induction gives exactly the same
information after removing that factor. A plus
one supplies no order lower bound by itself. For
example \(3^{15}=1\bmod121\) with \(15=(121-1)/8\).
This is a control outside the family. Even the
\(2^{-64}\) probability for a *uniform* field unit
at a prime to give \(Y_{64}=1\) says nothing about
fixed-base ambiguity rates across composite inputs.

## Small exact controls

The [driver](gfn_witness_choice.py) found 42 primes
and 2,034 composites with five, two primes and 292
composites with seven. All 2,370 exact decisions
agreed with FLINT. The positive base-three endpoint
routed precisely the 44 primes here. For the five
class one extra level certified 20 and routed 22,
six levels certified 41 and routed one. The sparse
witness and its rotation agreed on all 2,076, while
the conjugate lost all 42 primes if minus one was
required. The first up to 12 inputs in each witness
and label cell gave 38 complete bit streams. All
114 wrong-seed, last-bit and wrong-multiplier
perturbations changed the endpoint. Independent
agent controls at shift 13 checked 402 more
examples including nine primes. These are tests
of identities, with no empirical ranking credit.

## Capping the fallback cost

At the [matched 67-bit allocation](gfn_early_sign.md#partial-extension)
use 1,804,349 GFN and 142,240 Mersenne slots.
Retain both censuses, all 4,345,755 deeper charges,
the 10% GFN allowance, the final CPU drain, 4,624 s
fixed charges, one extra second per GFN slot, the
100-year winning audit and both execution debits.
The score remains .500087647945 under the earlier
conditional assumptions. No trial outcomes or
independence assumptions improve.

A primary costs 2,298,973.897 s before the extra
second. The ordinary wide replay W costs 3,045,904 s
and a generic base-five replay E costs 3,872,501.972 s.
The previous reserve was \(41W+82E\). Without a
switch, two powers per plus one use the 41 pairs by
hit 41 and erase the savings at hit 633. Charging
320,000 pairs gives 223,360.93 years. The number
of small plus ones supplies no useful tail guarantee.

The agent identified a reserve conflict if the
first direct-five winner arrives after the last
pair and all 41 separate replays cost E. Pool the
original budget. Set aside **81 E** for a winning
confirmation and two replays on each of 40 disputes
across both cohorts. This leaves room for **16 pairs**
because \(113E\le41W+82E<115E\). For each new
base-three job reserve a pair before launch. Release
it on checked rejection, spend it on equality. When
no pair is free, launch direct five on all remaining
new inputs. Direct five from the start also fits.
An unresolved dispute consumes additional time or
counts against the execution allowance. A disagreement
requires investigation, never a majority-vote proof.

This caps ambiguity spending regardless of how often
the plus one occurs. Keeping 41 pairs *and* the 81
expensive replays costs 144,841.18 years. Allowing
40 single dispute replays and one confirmation
instead permits 36 pairs at the old price or
144,836.27 years with all 41 pairs. The independent
review reproduced both surcharges.

At unchanged rates the pooled price is **144,835.20
T4-years** versus 144,980.43, .10018% saved or
1.001003×. Bounding all added primaries by the
320,000 new shallow survivors, a .62302% premium
on their whole primary or 1.90566% on only their
mixed steps consumes the margin. With plain steps
at 6.309055 ms, the mixed break-even is **6.278952 ms**.
A 1% mixed premium gives 144,911.41 years, 2% gives
144,987.62. The 10% check and retry allowance must
also hold on the replacement path. With no screening
charge and only a single confirmation the one-year
upper capacity is 12 primaries at either replay
price, or ten with a generic pair. These optimistic
capacities exclude the cost of obtaining candidates.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_witness_choice.py
~~~

One full run and a reserve-only recalculation used
4.39 CPU and 4.65 wall seconds on one low-priority
M4 thread, peak RSS 73,170,944 bytes. No new device
or cloud run. Next test scalar carry bounds and
the actual packed kernels against independent GMP
outputs before assigning any new accelerator rate.
