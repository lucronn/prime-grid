# How many target primes can a menu of exceptional witnesses cover?

## Protocol before the finite controls · December 21, 2026

Test whether the [exceptional-prime loophole](relations_lift.md#the-exception-from-a-fixed-integer)
can give a short primality certificate for the uniformly
translated [binary block](overlap.md#an-explicit-budget-for-a-working-evaluator).
A fixed system with no solution in characteristic zero
can still have prime-field solutions. Use the product
of its degrees in the arithmetic Nullstellensatz to
bound how many such primes can have 100 million digits.
Include the multiplier as one freely supplied variable
and impose its defining linear congruence. Allow an
adaptive choice of the branch and arbitrary witnesses.

* Predict that t quadratic constraints and b bits
  selecting a predeclared system must satisfy
  \(t+b\ge s-123\) for a 50% chance in a block of
  \(10^8\) odd multipliers at \(s=166096404\), assuming
  the branch limits specified below and a local proof
  forcing every sufficiently large supporting prime into
  the two classes \(\pm1\bmod 2^s\). Recheck the source
  theorem and height constants. Include the arbitrary
  choice case through mutual information. Give a
  counterexample when the input is hardwired separately
  into each accepting system.
* As an explicit prospective shortcut take \(M=2^s\),
  \(N=kM+\epsilon\) with k odd in \([M/2,M)\). After
  sieving through 17, replace the usual costly seed
  power by \(x=k+a\) for \(1\le a\le32\). Check
  \(x^{M/2}=-1\bmod N\) for plus or the trace
  \(V_{M/4}(x)=0\bmod N\) for minus. Test each
  affine seed by an independent integer eliminant.
  Predict no false confirmations and fewer than 10%
  of the actual primes found in each larger range
  even after giving away all 32 affine inputs.
  Reject on any missed equality or failure of the
  bound. Compare to the [usual seed and proof](relations_lift.py)
  on all identical survivors. Require equal prime
  coverage and less total time for a cost improvement.
* Use s=5–8 for small checks then s=9–12 for transfer,
  with minus as a separate family. The ranges are
  disjoint. Some values occur in prior arithmetic
  controls. No training, ranking, holdout tuning or
  extrapolation of these frequencies. Include all
  sieving, seed preparation, testing, successful
  replays and menu costs. Trial division verifies the
  labels separately. Check all circular block starts
  for lengths one, seven and 19 clipped to the finite
  populations. Require the actual event frequency
  to be at most the menu union bound at every length.
  Use one low-priority M4 thread, Python standard
  library, target below one CPU second, no target
  powers, cloud work or accelerator.

## An explicit bound on exceptional primes

Fix one sign and \(s=166096404,\ M=2^s\). Write
\(N=kM+\epsilon\) as in the protocol. There are
\(2^{s-2}\) distinct [100-million-digit inputs](digit_sieve.md#result).
Choose a starting index uniformly around this circle and
allow any procedure to test positions in its block of
\(10^8\) consecutive raw indices. The following upper
bound counts even the primes discarded by the procedure.
It needs neither a density assumption nor independence
of adjacent candidates.

Each possible accepting branch has integer polynomial
equations of degree at most two, at most t of them
quadratic, plus polynomial nonvanishing conditions.
All constants are fixed within a branch. A multiplication
or variable division costs one quadratic, with a unit
denominator required for division. A nonvanishing
condition used locally must hold at every prime divisor,
as a unit check ensures. Witness values are free. Keep
the input multiplier as a variable K with the linear
constraint \(MK+\epsilon=0\). Indeed at a target prime
its actual multiplier equals \(-\epsilon/M\) in the
prime field. An input variable for N itself is zero
there. Candidate-dependent coefficients require a choice
of branch or equations specifying their dependence.
The equations alone must justify any claimed local
implication, even for arbitrary representatives.

Use the following generous size limits with \(L=2^{40}\).
Allow at most L variables and L equations, including
the linear constraint and an extra variable and equation
below. Each original equation has integer coefficients
of absolute value at most \(2^L\). Let G be the product
of all required nonvanishings, taking \(G=1\) if empty.
Require \(\deg G<L\) and \(\log_2\|G\|_1\le 2^{80}\),
where the norm sums absolute coefficients. A formally
zero G rules out every solution. Add \(YG-1=0\) for
this argument. Its degree is at most L. Remove zero
equations. Any nonzero constant equation already forces
every supporting prime to divide that constant. Otherwise
pad with dummy variables if needed so the number m of
equations satisfies \(m\le n+1\) for n variables, still
with \(n\le L\).

Assume first the branch has no point over the algebraic
closure of the rationals. The weak Nullstellensatz gives
the same conclusion over the complex numbers. For
equation degrees \(d_j\) and base-two log maximum absolute
coefficients \(h_j\), the arithmetic Nullstellensatz
gives a nonzero integer \(\alpha\) in the ideal over the
integers with
\[
 \log_2|\alpha|
 \le \left(\prod_j d_j\right)
 \left(\sum_j h_j/d_j+(4n+8)\log_2(n+3)\right).
\]
Here the ambient variety is affine n-space, of degree
one and height zero. See D’Andrea, Krick and Sombra,
[*Heights of varieties in multiprojective spaces and arithmetic Nullstellensätze*, Theorem 0.1, p. 3](https://arxiv.org/pdf/1103.4561#page=3).

The degree product is at most \(2^{t+40}\).
The parenthesis is bounded by
\(2\cdot2^{80}+(4L+8)41<2^{82}\). Thus
\(\log_2|\alpha|<2^{t+122}\). Every prime admitting a
solution divides \(\alpha\), including those where the
degrees drop on reduction. Each target prime has log
base two exceeding \(2s-1>2^{28}\). Consequently
**one nonlifting branch supports fewer than \(2^{t+94}\)
target primes**. The constant-equation case also satisfies
this bound. It applies even without a local residue
implication and requires no computation of \(\alpha\).

## Branch choice and discovery probability

Now require that every sufficiently large prime admitting
a branch lies in \(\{1,-1\}\bmod M\). By the
[lifting argument](relations_lift.md#a-subgroup-that-every-lifting-branch-must-allow)
a characteristic-zero point would force this set to
contain a subgroup of index at most \(2^t\). Its own
index is \(2^{s-2}\), so for \(t<s-2\) every branch is
nonlifting. In general the same argument works for any
allowed set containing no subgroup of index at most
\(2^t\).

For at most \(2^b\) predeclared branches, marginal
uniformity of each position and the union bound give
\[
 \Pr(\text{block contains any supported prime})
 < \frac{10^8\,2^{b+t+94}}{2^{s-2}}
 < 2^{b+t+123-s}.
\]
This allows arbitrary ranking, stopping feedback and
adaptive branch choice within the menu. For independent
random tapes one conditions on the tapes first. For
unequal costs use \(\sum_j2^{t_j}\) in place of
\(2^{b+t}\) when each \(t_j<s-2\). With integer bit
budgets a 50% chance requires **\(t+b\ge s-123\)**.
Larger t permitting a lift already satisfy it. At
915 products this requires at least **166,095,366 bits**
of menu capacity.

For arbitrary countably encoded choices let X be the
uniform start, U independent randomness, and A the
selected branch, using an empty branch on failure.
Under the true law P let E mean that A supports some
target prime in the block. Under a comparison law Q
retain the marginals of X and A given U, drawing them
independently conditional on U. The one-branch bound
gives \(Q(E)<2^{t+123-s}\) for \(t<s-123\).
Success at least half the time gives \(P(E)\ge1/2\).
Data processing to the event and binary entropy at most
one bit yield
\[
 I(X;A\mid U)\ \ge\ d_2(P(E)\Vert Q(E))
 > (s-t-123)/2-1.
\]
At 915 products this exceeds **83,047,682 bits**.
Copying the candidate can convey that much information.
This is a necessary condition on the choice and leaves
the cost of making it open.

For example, preverify a target prime \(N_0=k_0M+\epsilon\)
and impose \(K=k_0,\ MK+\epsilon=0\). These linear
equations support just \(p=N_0\). A prior table can
cover every prime with zero products per accepting branch
by paying for the earlier discoveries. This illustrates
the importance of the menu and candidate dependencies.
The block theorem leaves open deliberately planted
blocks, more general proofs, inexpensive early rejection
of composites and the separate fixed generalized Fermat
panel.

## Testing the affine seed

For the plus sign a pass forces the seed to have order
M at every prime divisor. For the minus sign write
\(x=u+u^{-1}\) over the algebraic closure of each odd
prime field. A zero trace at \(M/4\) forces u to have
order M. Frobenius then sends u to itself or its inverse.
The resulting divisor classes are \(1\) or \(\pm1\)
respectively. At \(k\le M-3\) the candidate is smaller
than \((M-1)^2\). At \(k=M-1\) it is coprime to \(M-1\)
and smaller than \((M+1)^2\). Thus either pass proves
primality. The [conventional seeds](relations_lift.md#sharp-local-certificates)
are a Jacobi-selected \(a^k\) or \(V_k(a)\).

Independently substitute \(x=a-\epsilon/M\) and clear
denominators, starting with \(R_0=aM-\epsilon\).
The plus eliminant is \(R_0^{M/2}+M^{M/2}\).
For minus use \(R_{s-2}\) from
\(R_{j+1}=R_j^2-2M^{2^{j+1}}\).
These integers are odd and nonzero, so each affine
system is nonlifting. Since M is a unit modulo N,
divisibility by N exactly matches the corresponding
modular test. The checker verifies each equivalence and
divisibility by the product of all distinct covered
primes for the given offset.

| s | Sign | Raw | Survivors | Proved by control | Proved by affine menu | Control CPU ms | Menu CPU ms |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 5–8 | + | 120 | 45 | 25 | 6 | .162 | .514 |
| 5–8 | − | 120 | 43 | 26 | 0 | .250 | .516 |
| 9–12 | + | 1,920 | 693 | 252 | 2 | 2.284 | 10.126 |
| 9–12 | − | 1,920 | 694 | 260 | 1 | 20.206 | 12.278 |

Both timed arms include input generation, sieving,
parameter search, proof and replay of every success.
Trial labels and exhaustive cross-checks run separately.
The larger plus control tried 3,052 parameters, spending
11,000 seed and 7,108 tail products before replays.
The affine arm tried 22,152 and spent 227,592 tail
products. The corresponding minus counts were 1,797
parameters and 15,588 plus 6,410 products against 22,185
parameters and 205,599 products. The linear recurrence
used in the minus control replay costs more per hit than
its forward test.

On the larger ranges the menu recovered 2/252 and
1/260 primes, or .794% and .385%. Combined it missed
509 of 512 and delivered .00588 times the control's
verified primes per CPU second in this run. The union
of all 32 offsets was the one prespecified arm. No model
was trained or fitted to labels. Counts are exact finite
censuses. Timings are single-run observations and the
small exponents give no calibrated target-scale rate.
The affine menu fails the equal-coverage criterion.

Across both ranges all 47,200 eliminant comparisons,
12,240 circular starts and 563 previously verified
linear controls agreed. Trial division confirmed all
563 control primes and nine affine hits among 1,475
survivors. An independent review of Theorem 0.1 on
page 3 confirmed the restriction on the number of
equations, the affine-space specialization, the
change of logarithm base and the degree and height
budgets above. A second execution reproduced all
counts. On that pass the larger control times were
2.285 and 17.192 ms, against 9.978 and 12.185 ms for
the menu, giving .00515 times the control yield.

## Matched cost and reproduction

Use the [binary plus TF26 scenario](relations_lift.md#price-and-a-small-prime-in-every-affordable-subgroup).
Its supply estimate is 5.6–6.9 million survivors except
with probability at most \(.00068+2^{-255}\). The
independent heuristic \(e^\gamma26/(2s)\) gives 4,972,340
tests for conditional 50% odds. One full price per test
plus one independent replay at 26.11 days each gives
355,449.208789 T4-years. Under a fixed schedule with
b zero, charge every test and replay \(s-123\) products
at 6.6899224 ms each and give away every other cost.
This favorable floor is 175,080.559644 T4-years, at most
50.74386% savings or 2.03020× in that schedule. Keeping
a 12.860788-day replay in a one-year budget permits 915
products per primary. The proof only constrains accepting
paths. Failed attempts can cost much less. No measured
target gain follows.

Run `rtk proxy /usr/bin/time -l nice -n 19 python3 -B prime_high_leverage.py`
with assertions enabled. Two local M4 runs including
the added linear check on the final run used .45 CPU
seconds, .49 elapsed and peak 23,085,056 resident bytes.
The separate replay used .22 CPU seconds, .24 elapsed
and peak 22,986,752 bytes.
No GPU or cloud work. The next test should measure a
cheap necessary condition that rejects composites before
a full conventional certificate, charging the work on
each failed attempt and comparing equal prime recall.
