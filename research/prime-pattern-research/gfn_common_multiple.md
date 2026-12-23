# Can clipped candidates share a complete Euler exponent?

## Protocol · December 21, 2026

The [78-bit plan](gfn_position_gate.md) spends
nearly all projected time on 1,682,284 separate
primality tests. Try computing a common power of
3 and reducing it for the whole list or selected
groups. A shared odd multiple of each ordinary
Euler exponent preserves its minus-one test.
The alternative is to share only the initial
power of two by reordering each exponent.

* Prove the common test exactly and bound the
  smallest such multiple over every subset of
  the clipped grid. Count multiplication stages
  by explicit exponent growth. Use a direct
  bound in terms of number of distinct D and a
  stronger axis bound using the inventory of
  6,626 inputs. Check the latter by both a
  fractional relaxation and integer inequalities.
  Evaluate pair, intermediate and full quota
  limits. Quantify the effect of allowing as
  much as a 5% cost reduction per lane from
  sharing, compared with the most favorable
  ordinary length bound.
* Check small complete groups by FLINT,
  including noncoprime candidate moduli and
  composite inputs. Show why an all-minus-one
  product check alone cannot identify an isolated
  prime. Challenge the parity requirement with
  an even exponent multiple. Use no full powers.
* At 320 GB/s count writes alone for a dense
  fixed-width materialization every stage across
  all lanes. Reject that representation for
  the one-year goal if the common prefix alone
  exceeds the budget. Distinguish product-ring
  work, literal writes and possible other
  representations. No claim that these models
  cover all shortcuts. Retain previous screening,
  proof and replay costs unless an improvement
  can be justified.

### Further pair bound before numerical evaluation

For small groups compare to the longest exponent
inside each group. For a pair also compare to
the sum of its two individual binary-chain
lengths, accounting for both complementary
quotients. The only possible reduced ratio
with smaller complementary quotient below
23 is 19/17. Count an upper bound on these
pairs by counting all clipped-grid representations
of 17u and 19u in their respective narrower
intervals. Ignore duplicates and all deep
exclusions to favor batching. Cap the gain if
the remainder can be tested individually for
the original price. No extrapolation of the
5% sensitivity to a measured speedup.

## Common exponent and its limits

Write \(A=2,468,413,344,\ B=2,911,999,968\),
\(A\le D_i\le B,\ L=2^{22}\) and
\(N_i=(2^{48}D_i)^L+1\). All D are coprime to six.
Let \(M=\mathop{\rm lcm}_i D_i\). Then

\[
 E=2^{48L-1} M^L
\]

is the least positive common multiple of the
\((N_i-1)/2\), by taking maximum valuations at each
prime. All quotients are odd. At a prime \(N_i\),
its residue 5 modulo 12 makes 3 a nonresidue so
\(3^E=-1\bmod N_i\). Conversely this equality forces
the order of 3 at every prime divisor q to have
2-part exactly \(2^{48L}\). Thus \(q>2^{48L}>\sqrt{N_i}\),
using \(D_i<2^{48}\). This proves primality. Doubling E
instead would give +1 at every prime.

A shared factor divides \(D_i^L-D_j^L\) since it
is odd. Its absolute value is smaller than both
candidates for distinct D in the strip. Hence prime
members are coprime to all other members. Checking
the product of all moduli for a minus one succeeds
exactly when every member is prime. A single
nonpassing member spoils that check. One could
recover individual residues from a full product
residue, with additional work.

The [small replay](gfn_common_multiple.py) tested
2,240 pairs at \(L=4,8\), shifts 6–8 and
\(5\le D<\min(2^{\rm shift},96)\) coprime to six.
FLINT found 18 individual primes across the grids.
All 26 two-prime pairs passed the product check.
All 433 mixed pairs and 332 pairs sharing a factor
failed it. Individual checks agreed throughout.

## Cost of a common positive exponent chain

Count one stage per ordinary fused square with
optional multiplication by three. Individual
binary chains skipping the leading bit take
\(\lfloor\log_2((N_i-1)/2)\rfloor\) stages,
between 332,192,805 and 333,192,837 in this strip.
For ordinary positive addition chains with seed
exponent 1, each multiplication at most doubles
the largest exponent. The common power thus
needs at least \(\lceil\log_2 E\rceil\)
multiplications. A fused operation allowing an
extra factor 3 at every stage can reach
\(2^{t+1}-1\) after t stages, so the weaker
\(\lfloor\log_2 E\rfloor\) still applies to
that model. All discount comparisons below
allow a one-stage loss from flooring.

For h distinct products, \(M/D_i\) are distinct
integers coprime to six. Their gaps alternate
between 2 and 4 before omissions, so their
diameter is at least \(3h-4\). The ratio of
largest to smallest is at most B/A. Hence

\[
 \frac{M}{D_{\max}}\ \ge\
 \frac{(3h-4)A}{B-A}.
\]

For \(h\ge3\) even a 5% discount on every
lane-stage costs at least 1.00738 times the
ordinary work. For pairs, enumerating reduced
quotients below 23 leaves only the ratio 19/17,
attained before screening by 53,125 and 59,375
times 47,003. All other pairs lose at that discount.
For the possible exceptions, average extra stages
are at least \(L\log_2(17\cdot19)/2-1\), over
17,480,579. This caps savings at .015935% within
an exceptional pair.

Both 17u and 19u must lie in the strip, giving
\(145,200,785\le u\le153,263,156\).
Count all grid representations in each subinterval
where x or y is divisible by the required prime.
This yields 252,511 and 218,908 respectively, even
before eliminating duplicates, powers or known
factors. There are at most 218,908 pairs and they
cannot overlap since \((19/17)^2>B/A\).
Charging the maximum possible ordinary length to
each saved fraction and the minimum to the full
quota caps the reduction at **.004160%** of
stage-proportional work, under five projected
T4-years on the 118,802.95-year primary budget.
Independent counting by inclusion and exclusion
reproduced both capacities.

## Stronger bound using the two axes

If r left and s right values occur, \(rs\ge h\),
so at least \(\lceil2\sqrt h\rceil\) distinct
axis values occur, since the input intervals
are disjoint. Assign each of the 6,626 available
values to its largest prime p. Write \(w_p\)
for the number assigned to p. Every used
value forces that prime to divide M. Paying
\(\log_2p\) for up to \(w_p\) covered values
and allowing fractional purchases gives a lower
bound. Buy in order of increasing cost per value,
certifying each adjacent comparison with
\(p^{w_q}\le q^{w_p}\). This ignores repeated
prime powers and grants all unused values of a
purchased prime for free.

For 1,682,284 jobs at least 2,595 values are needed.
The initial 166 primes cover 2,591. For their product
P the next prime gives \(M^7\ge P^7 1039^4\).
The sixteenth power of the right side has bit
length 156,490. Thus \(\log_2 M\ge156489/112\).
The ordinary chain requires **6,061,705,508**
or more multiplications, a factor of 18.19278
against the longest ordinary individual chain.
Allowing fused steps lowers this bound by at most
one. At 100,000 jobs the ratio already exceeds
2.3057. An independent threshold calculation
recovered the same integer certificate.

### Materialization cost

Using the [320 GB/s scenario](fused.md), one
dense fixed-width write of 332,192,806 bits
per job moves 69.85533 TB. Just the 201,326,591
shared prefix squares would take **1,392.67
T4-years** in writes. The full ordinary common
chain would require 41,931.50 T4-years in writes.
These estimates assume one such write every
stage, zero reads and free arithmetic. They
exclude compressed, resident and implicit
representations. The stage argument addresses
positive common-multiple chains with the stated
per-lane prices. Other forms of simultaneous
computation need their own cost model.

Retire this version. Retain the [screened plan](gfn_confirm_bound.md)
at 121,671.59 conditional T4-years for the 50%
comparison, including proof and replay. No new
large candidate labels or accelerator timings.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_common_multiple.py
~~~

The single low-priority M4 run used .56 CPU and
.59 wall seconds with 68,403,200 bytes peak RSS.
