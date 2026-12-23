# How many powers does a sparse quartic screen still need?

## Protocol before counting · December 21, 2026

The [quartic test](gfn_gaussian_gate.md) eliminated many
edges but no active vertices in fully populated grids.
Allow choosing any sparse set of signed survivors and
any new decomposition at each q. Give away all quartic
tags. Require only the assigned positive orientation
of a label, and only at q where its necessary quartic
condition passes. Ask whether the mean dimension that
still requires literal powered keys fits either of the
old [screening price limits](gfn_gaussian_retire.md#adaptive-result-and-its-limit).
Keep the full quota J=1,570,382, the Gaussian norm shell
and the [fresh generator model](gfn_gaussian_dependence.md#late-marginal).

Order Gaussian primes of norm greater than 449 by
increasing norm. Give away all labels without a unique
largest norm occurring once, including repetitions and
conjugate ties. Assign each remaining label to its
largest generator. Any one active row in each of several
groups gives a triangular minor. Protocol after discussion
with a prime-researcher, who estimated maximum cofactor
class sizes 49 and 4 modulo two and four in the odd
prime exponents, hence a possible additive allowance
of 57 per active group. Verify independently from
Gaussian lattice counts and controls. Use a local
norm-dependent bound too.

* Compute raw counts from the factorization and, on
  the same ordered coordinates, recompute counts through
  the 24 and 313 [physical split positions](gfn_gaussian_sweep.md).
  Require exact raw agreement per coordinate, the three
  previous census totals and unchanged first-position
  and histogram hashes. Give away all ties at each
  cutoff. Give every possible tail row its full cost
  allowance without late thinning.
* Require an activation bound uniform under selection
  after all strikes. Use the marginals and pairwise
  joint frequencies with absolute error \(10^{-6}\)
  simultaneously, using the previous high-quarter
  prime count lower bound. Check common targets and
  conflicting shifts explicitly on small groups. Test
  the graph rank argument, including repeated rows
  and both orientations, by a separate rank method.
  Treat gate tags and survival as outcomes of the same
  powers, with no independence between them.
* Apply the late survival cap .45 to rows whose leading
  generator splits. Use the existing .00023 relative
  excess bound after checking that it covers the
  enlarged cofactor set. Test .50 and .55 as sensitivities.
  Find the two budget limits from the linearized
  original-input gate cost, allowing fractional mean
  rank. Report the upper probability of filling the
  quota at each budget. Require both below .5 to
  reject the proposed saving in this model. Check
  .10 as well, the two neighbors of the cutoffs, the
  price floor including retries and replay, and the
  effect of the two physical cutoffs at .45. Compare
  the local multiplicity bound against 57 at 36 bits.
  No physical device or prime-density credit.

## A triangular minor for any selected list

Use the [oriented inventory](gfn_gaussian_sweep.md#complete-split-join-on-the-explicit-inventory)
with \(m=2^{22},h=53,L=77137927,U=90999986\).
Associate the plus sign to \(\gamma=a+bi\) modulo
units. The conjugate represents the other sign.
At a late prime \(q=1+4mk\), put \(u=4k\), choose
\(j^2=-1\) and set \(z=(1+j)^h(a+bj)\).
Charge only the projection with target \(z^m=-j\)
and only where \(z^{(q-1)/4}=(-j)^k\). Give the
other projection its full elimination power for free.

Assign a label to its unique largest Gaussian prime
factor i by norm when that factor occurs once and has
norm \(p>449\). At each q, select one passing label
in each nonempty group. On the corresponding leading
columns these exponent rows are triangular with unit
diagonal in order of increasing norm. Equal-norm
columns cannot occur together in any chosen row at
its maximum. Thus each active group requires one
independent exponent vector even when the selection
and representation vary with q. This argument uses the
[literal powered products](gfn_gaussian_linear.md#bound-for-the-original-axes-and-norms)
model, including multiplication of output keys to
represent a label in their span. It gives no bound
on a different representation of the screening problem.

The [optional leading counts](gfn_gaussian_sweep.cpp)
are little-endian signed 32-bit triples in the existing
17,836-coordinate order. They have SHA-256

~~~text
67cb207005fdf199111874874c1974c17db25124c87672072bd9f89148c888e2
~~~

| Physical cutoff | Assigned | Largest-norm ties | Free including ties |
| ---: | ---: | ---: | ---: |
| Raw | 4,858,740 | 4,268 | 345,371 |
| 32 | 4,165,076 | 3,600 | 295,735 |
| 36 | 3,745,437 | 3,236 | 266,237 |

These are explicit counts including the generous
symmetry controls. The largest raw group has 5,101
labels. The [replay](gfn_gaussian_sparse.py) reproduced
both previous histogram and first-strike hashes and
each raw count by Gaussian factorization. An independent
prime-researcher enumerated the lattice with a separate
prime sieve and the same marks, recovering every triple.
Leaders above 199,124 are handled by the tail bound.

## Bounding character coincidences

Write \(\gamma=\rho_i\delta\). For a fixed vector of
odd prime exponents modulo t, unique factorization gives
\(\delta=\theta(1+i)^e\zeta^t\) up to a unit. Here
\(\theta\) contains the least nonnegative residues
at odd primes and \(0\le e<t\). Set
\(b=\lfloor U/(p\,{\rm N}\theta)\rfloor\). Then
\[
 \lceil bL/U\rceil\le 2^e({\rm N}\zeta)^t\le b.
\]
Take the maximum number of such pairs over positive
\(b\le\lfloor U/p\rfloor\). Count \(\zeta=x+iy\)
modulo units with \(x>0,y\ge0\) and no common three.
Relax all other factor restrictions. This gives a
local upper bound \(M_t(i)\). For t=1,2,4 the global
maxima are 21,184, 49 and 4, first attained at
199,121, 180,625 and 83,521. For \(p>199124\) the
corresponding caps are 53, 4 and 1. In particular the
tail has at most 53 labels per group.

For any n selected labels in a group, count matching
tags Z at one q. With the [fresh odd-power model](gfn_gaussian_dependence.md#late-marginal)
the common leading image gives \(E Z=n/4\).
For each ordered pair, subtract its two character
equations in a cyclic group of order four. The image
of this difference is the subgroup generated by
the odd exponent differences. If their gcd with four
is d, its probability of equaling the fixed shift is
zero or \(d/4\). The leading equation costs a further
factor \(1/4\). Use \(d=1+1_{2\mid d}+2\,1_{4\mid d}\)
including the diagonal. Thus
\[
 16 E Z^2\le n^2+nK_i,\qquad K_i=M_2(i)+2M_4(i)\le57.
\]
Cauchy gives activation probability at least
\(w_i=n/(n+K_i)\). This counts a group once even when
many labels pass together.

For simultaneous selection after screening, the
[upper quarter mass](gfn_quarter_band.md#simultaneous-mass-bound)
implies \(Q\ge4381931139295672\) late primes using
\(k\ge2^{59}\) in that quarter and sampling debit
\(10^{-9}\). For every single match frequency take
a lower deviation of \(10^{-6}\) and for every joint
frequency take the same upper deviation. Hoeffding
across independent q and a union over \(N+N^2\) events
for \(N=9676776\) have log risk below −8731.69.
Empirical Cauchy now gives mean activation at least
\[
 w_i(1-4\epsilon)^2/(1+16\epsilon)\ge .999975 w_i.
\]
This holds for every subset simultaneously. Tags and
late removals use the same random powers.

## Inventory and price

Let \(c_i\) be the early count, \(X_i\) its late
survivors. On split leaders the cofactor cannot
contain the leader or its conjugate. Even when another
large factor occurs, the cofactor norm is at most
199,124. Two distinct cofactors must differ at an odd
prime because \(U/L<2\), and \(5^8>199124\) bounds
every such difference by seven. The [singleton
variance proof](gfn_gaussian_dependence.md#variance-within-a-singleton-row)
therefore still applies. Use
\[
 \mu_i=s c_i,\quad
 V=\sum_{\rm split}\{c_i/4+.00023s^2c_i(c_i-1)\}.
\]
Use \(s=.45\) with sampling debit .00000255. Give
inert leaders all \(c_i\) deterministically and tail
leaders all 53. For \(n_i\le X_i\),
\(n_i\le w_i(X_i+K_i)\). If \(\sum w_i\le d\)
for integer d, the central contribution is at most
the free count plus the d largest \(\mu_i+K_i\),
with unlimited tail entries of 59. Call this \(B_d\).
The remaining contribution is at most
\(\sqrt{d\sum_i(X_i-\mu_i)_+^2}\) by Cauchy. Markov
bounds the probability that any such list supplies J
by \(dV/(J-B_d)^2\) for \(B_d<J\).

For mean rank r the nonlinear gate count is at least
\(\max(16r,16.707r-.707\cdot589)\) by convexity and
\(\log_2(3/2)<.586\). Use \(r=.999975d\) at an
excluded weight d. The rounded-up product limits
17,689 / 15,827 imply weight at most 1,084 / 973.
At 36 bits and .45, \(V=1098758.1063932\) and the
two \(B_d\) are 1,030,350.35 / 990,385.25.

| Cutoff | s | Upper probability at 1,084 / 973 before sampling debits | First weight with bound at least .50 |
| ---: | ---: | ---: | ---: |
| Raw | .45 | .027568 / .016866 | 1,527 |
| 32 | .45 | .007358 / .005427 | 2,406 |
| 36 | .45 | .004085 / .003179 | 3,387 |
| 36 | .50 | .005824 / .004352 | 2,595 |
| 36 | .55 | .008849 / .006252 | 2,068 |
| 36, uniform 57 | .45 | .004668 / .003541 | 2,685 |

Including sampling and concentration, the main upper
bounds on filling J are **.409% / .319%**. At weights
3,386 and 3,387 the unsupplemented bounds are
.49933828 and .50084607. At 2,724 and 2,725 they
are .09982161 and .10002721. Both lower neighbors
still clear the respective tests after debits.
Price the lower neighbor because the sum of weights
can be fractional. The [same price conversion](gfn_gaussian_pivots.md#inverse-price-test)
uses 1,953.673723792 T4-years per 13,246 mean gates
plus optimistic initial job floors and all other old
charges including retry, proof and independent replay.

| Inventory probability required | Mean gate floor | Earlier / slower T4-years |
| ---: | ---: | ---: |
| .50 | 56,152.06475245 | 118,026.735151 / 131,855.626386 |
| .10 | 45,092.3072533 | 116,395.513830 / 130,224.405065 |

At .50 these floors cost 5.049336% / 4.723808% more
(.951934× / .954893×). Break-even would require
68.499651% / 71.814547% lower time per gate.
These are conditional costs for supplying 1,570,382
screens. Prime yield at that quota and the physical
cost of individual gates remain unmeasured.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_gaussian_sparse.py
~~~

The low-priority M4 run took 4.17 CPU / 5.57 wall
seconds, peak RSS 135,921,664 bytes. The controls
checked 49 pair probabilities, 127 nonempty subsets
and 511 exact ranks. Independent checks included 4,080
additional cases, the cofactor maxima, census and
pricing, taking 3.62 CPU / 4.13 wall seconds, peak
136,019,968 bytes. No device or cloud work.
