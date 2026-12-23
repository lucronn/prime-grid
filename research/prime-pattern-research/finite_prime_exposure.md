# How many later prime positions must a selector learn?

## Protocol · December 21, 2026

A proxy product can expose four of five factors in a target.
A cheap test might first guess residues across the whole grid
and then request exact values only at promising primes. Test
whether combining those two kinds of observation can materially
improve the best 15 paid attempts. Allow every selection,
ordering and stopping policy including randomized ones. Give
the policy free observation, prediction, screening, perfect
reliability and free verification. This favors a shortcut over
the [charged campaign](gfn_aligned_octet_tiles.md#combined-result-at-fixed-discovery-odds).

Use the same [fixed signs and fresh higher lifts](finite_prime_probe.md#scope-of-the-information)
at progression primes after the 81.773-bit screen. Keep the
4,301,440 potential jobs from the 32-bit census, granting any
admissible deep subset. Set the conditional marginal cap at
\(5\cdot10^{-7}\) per job, an explicit extra assumption.
On the path of successive negative binary verdicts, bound the
probability of selecting a designated row conditional on it
being prime. Unlike a comparison of two entire joint laws,
only its own divisibility gates must be conditioned.

* With sparse residue probes alone predict gross success
  below .005 at \(H=2^{30}\) guesses per row per remaining
  prime. Count all \(153{,}476{,}148\) five-subsets as possible
  sources. Outside the paid pool a true strike can also be
  queried within H. Inside it a true query needs the second
  observation type.
* Also allow up to T distinct remaining primes to be chosen
  for unrestricted observations of **all** fields at those
  primes, even after seeing their sparse answers. Predict gross
  success below .5 for \(H=2^{20},\ T=2^{1600}\). Bound the
  maximum accumulated likelihood using the actual necessary
  quadratic character, the interval Brun–Titchmarsh inequality
  and the known height of the five-factor products. Compare
  with the unsigned version. Search for the last power of
  two certified by the fixed cutoff \(X=2^{10}T\).
* Reject on a failed toy adaptive expansion, conditional
  count, sign-class identity, or selective-reveal inequality.
  Include a control where sparse probes select a prime for
  full exposure, using multiple shared rows and forcing a
  direct inquiry to count as a reveal. Check a small exact
  positive signal. Test the reported numerical inequalities
  with directed arithmetic. No new prime labels or holdout.
  The model need not describe the true deterministic residues.
  Entire tests of a global property are outside this
  observation model.

## One candidate at a time

Fix the known screen, signs and all admissible preselection
information. Write \(d=2^{22}\) and \(q=1+dk\) prime with
\(k\ge K=985067364020125696\). Condition on the ordinary
sign of every field. At each q use independent uniform
higher coordinates modulo k for the 115 fields, and a fresh
vector at each q. The five-set index is the sum over its
fields plus a fixed translation. If its prescribed sign
permits a strike, a single residue is forbidden. This is
the [fresh-lift hypothesis](gfn_aligned_octet_supply.md#conditional-deep-supply).
Allow any finite set of q and row-specific endpoints.
Assume row i is positive when it survives its gates and a
terminal thinning independent of all these vectors. Denote
its marginal probability by \(p_i\le p_*=1/2000000\). A
lower bound on the marginal would be insufficient here.

Give the policy a binary failure on every paid test. Let
\(F_i\) denote selection of i on that path, which must
respect all budgets even for impossible histories. Up to
the first genuine success this simulation and the actual
test path coincide. For at most b distinct paid jobs from
at most M eligible rows, gross success is bounded by
\[
 \sum_i p_i\,\Pr(F_i\mid i\text{ positive}),\qquad
 \sum_i\Pr(F_i)\le b.
\]
This needs no independence between prime labels. For a
row with positive probability its conditioning removes
only its forbidden residue at each compatible q. A
zero-probability row makes no contribution.

## Sparse observations at one position

At a compatible q let U be its unconditional vector law,
C the law given that i is struck, and S the law given that
it survives. On any transcript the signed difference is
\(S-U=(U-C)/(k-1)\). Set \(m={115\choose5}=153476148\).
Fix all other vectors and the policy's random coins. The
test function can take any value in \([0,1]\). Use the
[adaptive expansion](finite_prime_probe.md#four-rows-suffice-for-the-whole-transcript)
to write a node as its miss continuation plus an equality
indicator times a difference of two continuations. In the
two continuations freeze the row at its hit value or at
permanent miss, respectively. Future repeated queries are
simulated. Each chosen indicator is on a distinct row.
Both terms in the final difference lie in \([0,1]\).

Stop expanding at the first chosen indicator on i or
the third chosen indicator on other rows. A leaf with
at most two other indicators agrees under U and C by
three-row independence. For an i-ending term of length
j, the C probability is zero because the guessed value
is off-target. The U probability is \(1/k^j\). Assign
the other rows, the j ordinals on their respective rows
and the signs of the previous continuations. Following
miss branches up to the specified ordinals reconstructs
each term even when the order is adaptive. The contribution
to the absolute difference under U and C is at most
\[
 \sum_{j=1}^3 2^{j-1}{m-1\choose j-1} H^j/k^j.
\]

The remaining terms have three other indicators. Each
triple has at most \(4H^3\) terms. Its unconditional
atoms have probability \(k^{-3}\). Under C, ordinary
atoms have the same probability and determinant-two
atoms at most twice as much. For the fixed row i the
number of signed rectangles \(R_i\) and determinant-two
quartets \(T_i\) containing it are
\[
 R_i=16299925400,\qquad T_i=81645785100.
\]
To count, let a, b, c be multiplicities on opposite
edge pairs and e the common intersection in the
[quartet classification](finite_prime_probe.md#four-rows-suffice-for-the-whole-transcript).
Partition the five fields on i into e, a, b, c. Choose
and partition \(5-e\) fields outside i into a, b, c.
Sum over the two or three positive edge types respectively
and divide by six for the order of the other rows.
The [driver](finite_prime_exposure.py) also checks
\(mR_i=4R\) and \(mT_i=4T\).

For a signed rectangle the conditional probability can
be \(k^{-2}\). However only **\(12H^2\)** terms per
such triple can contribute under C. Choose which of
the three rows is last, two earlier ordinals and two
continuation signs. These determine the path through
the second indicator. Fixing i and these two coordinates
forces exactly one value of the remaining coordinate,
including the translation. Along the resulting miss path
that value can be queried only once. This bound holds
even when the previous continuation simulates a miss
on a selected equality. It is the atom in the product
of indicators that must be compatible.

Adding these charges, dividing by \(k-1\), and allowing
every integer \(k\ge K\) gives a bound D on the sum
of the sparse changes for row i. With \(u=K-1\),
\[
 D=\sum_{j=1}^3\frac{2^{j-1}{m-1\choose j-1} H^j}{j u^j}
 +\frac{12H^2R_i}{2u^2}
 +\frac{4H^3(2{m-1\choose3}+T_i)}{3u^3}.
\]
Here \((k-1)^{-j}-k^{-j}\ge j/(k^j(k-1))\)
by the binomial theorem. In the last numerator we
allow the ordinary charge on signed rectangles too.
This upper estimate permits arbitrary values of other
vectors and prior queries, with the same H at every q.

## Buying full observations after sparse answers

At each of at most T adaptively chosen q, grant the
selector every higher coordinate. It can use any function
of them and combine all its observations. Count the first
direct test of a paid candidate's forbidden residue at
a compatible q as such a reveal. Sparse guesses on any
row may precede the decision. Later direct tests at that
q are free. If no true residue exists, every guess may
be sparse.

Change U to S at compatible positions one at a time.
At an intermediate stage multiply the indicator of
\(F_i\) by \(1-1/k\) at each already changed position
where the policy has taken a full reveal. This path
weight lies in \([0,1]\). At the next change, freeze
the other vectors. Split the test function at this q
into the paths with and without a full reveal.

* On paths with a reveal, \((1-1/k)S\) is exactly U
  restricted to survival of i. The weighted contribution
  cannot increase. This is a pointwise comparison and
  includes all subsequent choices.
* On other paths, stop with value zero at the first
  request to reveal this q. This gives a bounded function
  of its sparse transcript only. The increase is bounded
  by the sparse charge for q.

Telescoping costs at most D. If A bounds the sum of
\(\log(k/(k-1))\) over every allowed set of at most
T compatible reveals, the final weight is at least
\(e^{-A}\). Therefore
\[
 \Pr(F_i\mid i\text{ positive})\le e^A(\Pr(F_i)+D),
 \qquad
 \Pr(\text{success})\le e^A p_* (b+MD).
\]
This handles stopping and choices based on the sparse
answers at the same q. Granting an uncharged full value
at an unbounded number of positions would invalidate
the exposure budget.

## Counting the most valuable positions

For \(B=512S_i\) the eligible product satisfies
\(S_i<2^{150}\) by the [surviving extrema](gfn_aligned_octet_quota.md#proof-and-survivor-checks).
Every q is 1 modulo eight. The necessary quadratic sign
is \((q/S_i)=(-1)^k\). Each unit modulo \(S_i\)
therefore selects precisely one of the two lifts of
1 modulo d to a class modulo \(2d\). This gives
\(\varphi(S_i)\) reduced classes modulo \(2dS_i\),
whose totient is \(d\varphi(S_i)\). All field primes
are smaller than q.

Use the [Montgomery–Vaughan Brun–Titchmarsh inequality](https://doi.org/10.1112/S0025579300004708)
for primes up to \(d(t+1)\), first in the single
progression and then in those sign-compatible classes.
For \(J=2^{151}>2S_i\), the number N(t) of compatible
positions from K through t satisfies
\[
 N(t)\le\frac{4(t+1)}{\log(t+1)},\qquad
 N(t)\le\frac{2(t+1)}{\log((t+1)/J)}\quad(t>J).
\]
For any chosen set of at most T of these positions,
integrate the derivative of the negative log weight.
With \(c=(K+1)/(K-1)\) take \(X=1024T>J^2\).
The following right side is an admissible A.
\[
 \begin{aligned}
 \int_K^\infty\frac{\min(T,N(t))}{t(t-1)}\,dt
 &\le 4c\log\frac{\log(J^2)}{\log K}
    +2c\log\frac{\log(X/J)}{\log J}
    +\frac{T}{X-1}.
 \end{aligned}
\]
Indeed \((t+1)/(t-1)\le c\), and dropping the +1
in each logarithmic denominator is conservative. Split
at \(J^2\), then use T alone beyond X. Without the sign
test, or when \(K<X\le J^2\), use
\(4c\log(\log X/\log K)+T/(X-1)\) instead.

## Decision and checks

For \(b=15\), \(M=4301440\), the sparse-only bound
at \(H=2^{30}\) is .004483090556, including
\(D<.002080973142\). At \(H=2^{20}\) the value of
D falls below \(3.113410\cdot10^{-12}\). Even with
an additional \(2^{80}\) full observations, gross
success is below .000038587. At \(2^{1600}\) full
observations the signed multiplier is below 60,895.944,
giving **gross success below .456720**. Costs and proof
failure could only lower the deliverable probability at
that job count. These ceilings concern selectors under
the specified distribution of hidden residues.

| Count rule | Last certified exponent of T | Gross bound there | Bound at next exponent |
| --- | ---: | ---: | ---: |
| Unsigned | 950 | .499517244 | .501601820 |
| Signed | 1,667 | .499629989 | .500285026 |

The last certified exponent is specific to the displayed
bound and cutoff. A larger upper bound cannot establish a
successful policy. The counted unit is a distinct prime
position exposed to the selector. An operation computing
a joint property of arbitrarily many hidden positions
without making those observations has a different
information model. Extending the comparison to that case
requires an explicit account of what the operation reveals.
The terminal thinning, marginal cap and fresh lifts are
assumptions. Actual higher characters are deterministic.

The [exact checks](finite_prime_exposure.py) covered 36
adaptive trees with 136 compatible rectangle terms,
96 two-position selective policies, 36 adaptive ones
with a nonzero change, and 276,924 CRT unit cases. The
multipliers and the adjacent exponents used 192-bit
Arb intervals. A separate calculation reproduced the
anchored counts, both principal ceilings and the
weighted replacement. Independent two- and three-position
controls passed 156 replacements. In one panel of 48,
34 failed if the reveal weight was omitted.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u finite_prime_exposure.py
~~~

Single-thread M4 use was .55 CPU / .60 wall seconds,
peak 30,687,232 bytes. A preliminary constant check
used .03 CPU / .05 wall. Separate review including an
alternative expansion took .51 CPU / .55 wall, peak
22,315,008 bytes. No GPU, cloud, observed prime lift
or time saving. Retain the [matched discovery and
proof prices](gfn_ring_sustained.md#combined-cost-at-matched-discovery-odds).
