# Signed transform with opposite inverse branches on sibling nodes

## Protocol · December 21, 2026

For the [eleven-field transform](gfn_dither_device.md), test one
arithmetic schedule in all fields. The existing code splits narrow
and wide fields into two launches per stage because 4q can exceed
a word. The new idea is to exchange the two inverse branches on one
sibling of every pair. Modify the forward twiddles one level below
each exchange. Squaring should supply the inverse scaling exactly.

* Require three 32-bit product halves and a single sign correction
  per ordinary forward or inverse butterfly. Require all signed
  additions to fit without wrap and no position-dependent final
  normalization. At a two-term terminal node allow recentering of
  one sibling's outputs. Charge every extra reduction and twiddle.
* Cover prime fields of order divisible by \(2^{21}\) through
  \(584\cdot 2^{21}+1\). Check the product for actual bases and
  reproduce the rounding guard for the full D interval. Contrast
  the largest eleven narrow fields admitting two- or four-term
  folds. Test an explicit worst input against their guard.
* Compare full transforms with an independent normalized square at
  both width extremes and all selected fields. Check every output
  including signs, folded scale and negacyclic wrap. Reject wrong
  orientation, unmatched child scaling and omitted terminal reciprocal.
  Independently test small transforms and a signed edge-value sweep.
* Determine whether the CUDA layout can use one arithmetic path
  without hidden permutation or scale costs. Require matched hardware
  timing before any discovery-time credit.

## Signed host result

Put \(R=2^{32}\). Use \(q=1+k2^{21}\) with k equal to
584, 581, 579, 578, 575, 554, 549, 543, 528, 521 and 483.
Each has \(7q<2R\). For centered \(t=Rw\bmod q\), store
\(t,(2-q)t\bmod R\). The [butterfly](gfn_oriented.cuh) subtracts
the signed high half of \(\operatorname{signed}(x(2-q)t\bmod R)q\)
from the signed high half of \(xt\). Since \(q(2-q)=1\bmod R\),
the low halves agree and the result represents \(xw\).
For \(|x|\le7q/4\) it has magnitude at most
\((1/2+7q/(8R))q<3q/4\). The other arm adds q for a negative
argument and subtracts q otherwise, giving magnitude at most q.
Their sum and difference fit a signed word.

At odd inverse nodes replace \((x+y,(x-y)/w)\) by
\((w(x-y),x+y)\). For both immediate forward children replace
\(a\pm w_c b\) by \(a/w_c\pm b\), using the mirror root
\(-1/w_c\). The child squares acquire factors \(1/w\) and
\(-1/w\) since \(w_c^2=\pm w\). The swapped inverse then restores
the ordinary outputs exactly. This argument composes by induction.
The root stays ordinary. At every subsequent inverse stage each
butterfly takes one compact product and one reduced sum, maintaining
the \(7q/4\) bound. Group indices must include the enclosing row.

At a terminal pair with \(Y=\pm w\), the scaled square becomes
\((B^2+Au,2Bu)\) with \(u=A/Y\) for inputs A and B. Each raw
terminal result after reduction has magnitude at most
\((1/2+2q/R)q\). Centering the first sibling makes the next
butterfly safe. Omitting this correction overflows on eight zeros
at q = 1,224,736,769, where two odd outputs equal q.

The [range check](gfn_oriented.py) gives \(Q/B^2\) between
10,953.888 and 21,215.938 over the base interval. The mass is
6,370,099,206 and the lift error is below .003405. Using 64,000
and 64,002 in the carry bounds of the [rounding proof](gfn_dither.md)
leaves a threshold above 10,115. The six smallest fields give
quotient error below .161. The carry tables need regeneration.

### Limit on using eleven narrow fields

At the high test base use ordinary digits B/2. The initial
randomized digits equal independent fair signs times B/2 plus
an incoming unit of magnitude at most one. In coefficient n−1,
the n/2 disjoint pairs occur twice with positive convolution sign.
Divided by \(B^2\), this gives a \(\mathrm{Bin}(n/2,1/2)-n/4\)
variate up to error \(n(1/B+1/B^2)\).
Even the eleven largest primes below \(2^{30}\) admitting the
required order \(2^{20}\) have \(Q/B^2=2396.51309\).
Deviations of 2,397 or more exceed the lift interval. Starting
from a central mass lower bound \(1/1449\) and rounding each
successive probability down in units of \(10^{-47}\), the two
tails through 2,908 exceed \(2.52068\,10^{-6}\) for this one
coefficient alone. This rules out this narrow-field substitution
under the current lift requirement.

### Reproduction

The [full comparison](gfn_oriented_test.cpp) matched 23,068,672
words at length \(2^{21}\) across all eleven fields, with edge
sweeps and undefined-behavior checks. It took 2.29 CPU / 2.54 wall
seconds on the M4 with peak RSS 128,729,088 bytes. An
[independent integer check](gfn_hybrid_orientation.py) matched
70,716 outputs from 423 squares, detected six mutations and
reproduced the overflow in .38 CPU / .40 wall seconds, peak RSS
18,317,312 bytes. These tests used host arithmetic. A transposed
CUDA implementation, regenerated carry constants and matched
timing are still open. The separate T4 dither trials use the
original split-width schedule.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_oriented.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_hybrid_orientation.py
~~~
