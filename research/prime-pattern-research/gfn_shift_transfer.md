# Do strikes on neighboring shifts predict survival on a different modulus?

## Protocol · December 21, 2026

The [earlier order score](gfn_cross_panel.md) ranked unresolved
sectors of lower powers. Here keep the exponent fixed and move
the base by nearby powers of two. A short run of shifts with
fewer strikes than its exact conditional exposure might persist
at later progression primes on short multiplicative axes. If
the remaining logarithms are fresh across q, that residual
should have zero predictive value after adjusting for future
signs. Fit no parameters. The private-axis construction was
suggested independently from the axis ranges before labels.

* For \(N=(2^sxy)^{2^j}+1\) screen the first 24 primes
  \(q=1+2^{j+1}k\). On each surviving edge count how often one
  of the eight neighboring shifts \(s-4,\ldots,s-1,s+1,\ldots,s+4\)
  hits at those same primes. Subtract the sign-compatible
  conditional expectation at each prime after removing repeated
  shift targets and the direct target. Round each expectation
  to the nearest multiple of \(2^{-24}\). Prefer lower residuals.
* Within each x select the lowest quarter rounded down. Break
  ties by a common NumPy PCG64 uniform order seeded 20261221490+j.
  Compare equal quotas for that random order, a within-row
  permutation of the scores, the smallest y, and random order
  after the next 24 progression primes. Give every method the
  same early survivors. Lock ranking before computing outcomes.
  Report hit count, missed positives, recall and lift versus
  exact within-row uniform expectation. Use 2,047 within-row
  hypergeometric label shuffles and 2,047 paired row bootstraps.
  Also delete each column, keeping the original selections
  and recomputing matched expectations.
* On two untouched small lists take the first 512 primes above
  15,000 in consecutive groups of 128. Use groups 1 and 2 as
  x and y at (s,j)=(30,2), then groups 3 and 4 at (31,3).
  Verify the deterministic base-three criterion on every early
  survivor. Replay every positive with independent powers.
  Use the two lists as disjoint out-of-range tests. Leave the
  next 256 primes unused. Require at least 1.10× prime yield on
  each, p below .025 and lower bootstrap endpoint above one,
  matching or beating deeper direct screening in both.
* At (8,23) use the doubled grid with one private prime above
  261 per vertex, unique across both axes. Among candidates
  sharing that prime choose the one closest to its interval
  midpoint in relative units, ties by smaller value. Reserve
  all vertices with that prime 1 modulo 11. Clip to the usual
  strip. Remove the two 4,096-row pilots, the 256 regularly
  spaced sign controls and the earlier fixed-y probe at 52,201.
  Restrict to 32-bit survivors. The proxy outcome is survival
  at the next 64 progression primes. Count direct strikes by
  axis joins and check each against a modular power.
* For a formal transfer contrast subtract the exact conditional
  sign-based survival probability at these 64 primes on each
  edge. Center the selection indicator within its row. Compute
  the model variance from pairwise edge independence using
  private factors. Require a positive contrast exceeding six
  model standard deviations, at least 1.005× raw survival lift,
  every column deletion above one and more hits than the
  permuted score. Shuffle and row intervals are diagnostics
  because of the shared axes. Report the outcome of all three
  gates. Failure on any list retires the rule. This proxy
  provides no target primality labels.
* Measure sorting and screen costs and full small-label
  costs. Use one low-priority M4 thread and no accelerator.
  Independently verify the decision on fresh arithmetic.

Use ascending axes and generate the entire rectangular tie
matrix row major before applying any exclusions. Then use one
permutation of the eligible column indices per row, in ascending
row order. Assign the permuted scores to those same eligible
positions and retain the original tie matrix. In the physical
sieve compare all first-strike marks with direct powers.
Record the SHA-256 of selected products as little-endian uint32
in row-major order.

## Centering and what the variance tests

Set \(L=2^j,\ z=(2^sxy)^L,\ R=2^L\bmod q\). Since
\(q=1+2Lk\equiv1\bmod 8\), \(R^k=1\). Hence the set
\(C=\{R^h:1\le |h|\le4\}\setminus\{1\}\) has at most
\(k-1\) members. On a direct survivor add one if
\(z c=-1\) for some \(c\in C\). At most one distinct c can
work. Conditional on a compatible sign \(z^k=(-1)^k\) and
a uniform lift given survival, there are \(k-1\) remaining
targets. Subtract \(|C|/(k-1)\) in this case with the specified
rounding. Empty C contributes zero even at \(k=1\).
No neighboring shift affects the direct eligibility decision.

In the physical panel \(263^2>68299\), so each retained vertex
has exactly one private prime and its exponent is one. Equality
of two retained products forces the same two private primes,
hence the same edge. Fix the early data, all later signs and all
later nonprivate coordinates. Under the [fresh lift model](gfn_sign_prefix.md)
each endpoint has an independent uniform remaining coordinate
modulo k at each future q. A compatible edge has strike
probability \(1/k\). Two distinct edges have independent
outcomes by integrating out a private leaf on each edge, even
when they share one endpoint. Independence across q preserves
pairwise independence of survival. This argument allows
dependence on cycles.

For edge e write \(Y_e\) for later survival,
\(p_e=\prod_{q\ {\rm compatible}}(1-1/k_q)\) over the 64
future primes and \(w_e\) for the selection indicator minus
its row's selected fraction. Then
\[
 T=\sum_e w_e(Y_e-p_e),\qquad E T=0,\qquad
 \operatorname{Var}T=\sum_e w_e^2p_e(1-p_e).
\]
The six-sigma trigger has at most 1/36 two-sided probability by
Chebyshev under these assumptions. The actual residues are fixed
integers. The model supplies a falsifiable reference variance.

## Results

Run [gfn_shift_transfer.py](gfn_shift_transfer.py) with assertions
enabled on Python 3.12, NumPy 2.5.5 and gmpy2 2.3.2. Each list uses
its own fixed seed. The counts below are for shift, random,
permuted, smallest y and deeper direct screening in that order.

* At j = 2 the three cutoffs were 593, 1,289 and 2,617.
  Of 7,371 eligible, 6,640 survived the deeper baseline and
  541 were prime. In 1,789 slots the counts were 137, 123, 140,
  126 and 132 against expectation 131.50631. Lift 1.0417751,
  row interval [.9015907, 1.1905476], shuffle p = .2880859,
  column deletions [1.0220414, 1.0588907]. Recall 25.3235%,
  404 missed.
* At j = 3 the cutoffs were 1,249, 2,833 and 5,441.
  Of 4,920 eligible, 4,455 survived the deeper baseline and
  198 were prime. In 1,182 slots the counts were 43, 46, 53,
  38 and 51 against expectation 47.65918. Lift .9022395,
  row interval [.6457179, 1.1577193], shuffle p = .8100586,
  column deletions [.8646440, .9298325]. Recall 21.7172%,
  155 missed.
* At j = 23 the cutoffs were 4,194,304,001, 9,009,364,993
  and 18,639,486,977. The 1,439 by 1,042 rectangle gave
  1,199,357 in the strip and 1,027,046 shallow survivors.
  Removing 617, 783, 54 and 1,130 sequentially for the two
  pilots, regular sample and fixed y left 1,024,462. Of these,
  993,432 survived 24 more primes and 967,334 survived 64.
  In 255,566 slots the counts were 241,397, 241,098, 241,325,
  241,233 and 248,707 against expectation 241,314.59321.
  Lift 1.0003415, row interval [.9995452, 1.0011357], shuffle
  p = .2060547, column deletions [1.0002924, 1.0003907].
  Recall 24.9549%, 725,937 missed survivors. The centered
  contrast was 82.83369 with standard deviation 100.17402,
  giving 0.826898 standard deviations.

The physical selected digest was
`530c28a9b44a848f467461aca8313cd68a3da0b7e9609ccaf04041ea233443d7`
and the first-strike indices on eligible positions as bytes gave
`9375dec94f118fa7044b0d7288c61219e21cd388ed3c2a9839e1f5c948e7b4cf`.
The code also checks the eligible products and residual scores.
An independent prime-researcher reproduced the choices and
counts with compressed power classes, kth-power signs and GMP
inverse-y matching. Another replayed all 12,291 small verdicts
with base five and checked the 739 positives with base three.
Here \(D<2^s\) gives Proth form. For prime N the signs of three
and five are both negative since \(N=5\bmod12\) and
\(N=2\bmod5\) on these lists. Thus either fixed base is decisive.

On one low-priority M4 thread the common sieve, extra scoring,
four-arm selection and additional 24-prime sieve used respectively
.001665, .005769, .001441, .001602 CPU seconds at j = 2,
.002081, .005079, .001150, .001602 at j = 3 and .082746,
.131905, .156448, .082191 at j = 23. Small verdicts including
positive replay cost .018622 selected plus .057034 discarded and
.044583 selected plus .146809 discarded. Total 2.94 CPU / 2.97
wall seconds, peak RSS 404,307,968 bytes including pilot recovery.
Independent checks used .47 CPU / .49 wall and 1.82 CPU / 1.85
wall seconds plus .040 preliminary CPU seconds. Their peak RSS
was 57,982,976 and 424,329,216 bytes respectively. No accelerator.

All three tests failed. Deeper screening used less extra sieve
time than computing the residual and found 7,310 more physical
survivors at equal quota. Retire the shift rule. These physical
outcomes give no prime labels or change to the [full-cost
estimate](gfn_height_gain.md). Next test exact quartic reciprocity
as a structured dependence across progression primes.
