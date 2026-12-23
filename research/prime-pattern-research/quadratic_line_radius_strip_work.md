# Word error with bounded conditional prime probabilities

## Frozen test · 2026-12-18

Use the [whole signed word](quadratic_line_radius_strip_direct.md)
with distinct nonzero norm-one tags, exactly pairwise
independent flags of marginal \(\rho\), and arbitrary
auxiliary information giving conditional marginal at
most \(L\) at every position. This \(L\) is a probability
cap. Allow adaptive reveals of individual flags. Test
whether the exact lower envelope of mean reads has a
change of slope at error \(\binom n2\rho^2\) for even
\(n\) with \((n+1)L\le1\). Check a construction in
which side information identifies a random matching.

* For widths four and five use the first powers of an
  order-five element over \(\mathbb F_{16}\). Exhaust
  each conditional probability table with denominator
  ten and bit counts at most two at width four, and
  denominator six and bit counts at most one at width
  five. Use every zero-path probe subset and the order
  minimizing actual reads. Allow a free correct answer
  on every hit, and use the most frequent remaining
  word on no hit. Check both supporting inequalities
  before averaging over auxiliary information.
* At even widths 4, 6 and 8 use
  \(L=1/(2n),\ \rho=1/(4n)\), and also \(L=\rho\).
  Verify every unconditional marginal and pair by
  averaging the proposed laws over all matchings.
  Test zero error, the kink, the zero-read endpoint,
  and the midpoint of each piece. Require exact
  agreement with the proposed envelope.
* Compare \(L=1.6\cdot10^{-6}\) and \(L=\rho\) at
  \(n=65536,262144,2^{20},2^{21},2^{22}\) and the
  lower prime marginal from the [hidden-input tests](quadratic_line_radius_strip_probes.md).
  Use zero error and the same .00641966 word-error
  allowance at every width. Give a separate valid
  bound when the small-cap condition fails. Include
  an arbitrary search stopping on the first hit.
  One low-priority thread, exact rationals, no new
  prime data, large powers or accelerators.

For the large-cap case add width four with denominator
five and bit counts at most two. Compare a disjoint-group
construction at the three largest widths. For a first-hit
task test the additional law concentrated on empty,
singleton and all-positive inputs, with success targets
at the two nonzero breakpoints and halfway through
each interval.

## Statement and scope

Write \(K=\sum_{j=1}^n B_j\) for the number of marked
positions, \(V=\sum_j w_j B_j\) for the requested word,
\(D\) for distinct actual reveals and \(\eta\) for the
allowed probability of returning a wrong word. Assume
\[
 \Pr(B_j=1)=\rho,\qquad
 \Pr(B_i=B_j=1)=\rho^2\quad(i\ne j),\qquad
 \Pr(B_j=1\mid Z)\le L .
\]
Here \(Z\) includes all auxiliary inputs, independent
coins and any other arrays given to the predictor. Only
the last bound is conditional. Further information
about the flags is obtained by reading individual bits.
The conclusion also applies to a marker word when the
assumptions use that marker's own probabilities.

Set
\[
 a=nL,\quad c=1+L/2,\quad A=c-a/2,\quad B=c-a/4,
 \quad P=\binom n2\rho^2,\quad h=n\rho-P.
\]
Assume \(0<\rho\le L\le1\). For even \(n\ge2\) and
\((n+1)L\le1\), the **exact minimum** over all laws
with these moments, side information and predictors is
\[
 \boxed{\displaystyle
       \mathbb E D_{\min}=
       \frac{A(h-\eta)_+ +(B-A)(P-\eta)_+}{L}.}
\]
The lower bound works for odd widths as well. Matching
laws below establish sharpness in this information
model. Producing comparable side information from
the signed prime progression is a separate task.

## From actual work to supported answers

Condition on \(Z\). Run the predictor with zero replies
and let \(m\) be the number of distinct positions it
would read. The probability of reaching its \((j+1)\)-st
position is at least \((1-jL)_+\) for \(0\le j<m\)
by a union bound. Consequently for every
\(0\le s\le \min(1,mL)\),
\[
  L\,\mathbb E[D\mid Z]\ \ge\
      L\sum_{j<m}(1-jL)_+ \ \ge\ s(c-s/2).
\]
For the second step keep \(r=\lceil s/L\rceil\)
terms. Their sum times \(L\) is \(rL(c-rL/2)\).
The difference from the right side factors as
\((rL-s)(c-(rL+s)/2)\ge0\) since \(rL\le s+L\).

For any collection of positive support sizes let
\(s_k\) be the conditional probability that \(K=k\)
and some actual query returns one, and put
\(s=\sum_k s_k\) over that collection. The first
positive reply lies on the zero path, so \(s\le mL\).
By Cauchy–Schwarz,
\[
  s^2\le\Big(\sum_k k s_k\Big)\sum_k s_k/k
       \le a\sum_k s_k/k,\qquad
  L\,\mathbb E[D\mid Z]\ge\sum_k (c-a/(2k))s_k .
\]
In particular reveals on one- and two-flag states
cost at least \(A\) and \(B\) per unit probability
respectively in this scaled bound. All reads after
the first hit have been granted for free.

### Paying for wrong answers

Use the collection \(1\le k\le4\) above. The two
polynomials
\[
 q_1(k)=A\left(k-\binom k2\right),\qquad
 q_2(k)=Ak-(2A-B)\binom k2
\]
are dominated by the work coefficients for these
four sizes. Indeed \(q_1\le q_2\);
the first four values of \(q_2\) are
\(A,B,3a/4,5a/2-2c\). At five the value is
\(5(a-c)\le0\), and it decreases thereafter.
The greatest values of \(q_1,q_2\) are \(A,B\).

Every support of sizes one through four has nonzero
word. For the [norm-one tags](quadratic_line_radius_strip_direct.md)
in the quadratic extension of a field of size \(q=2^{32}\),
the sum \(s\ne0\) of distinct tags determines their
product \(s/s^q\). Two different pairs therefore cannot
collide. If \(s\) itself is a tag, scaling the pair
by \(s^{-1}\) gives sum and product one, which requires
an element of order three in the group of order \(q+1\).
This is impossible. These facts also give the unique
singleton-or-pair decoder. The miniature uses \(q=4\).

If the zero-path guess is zero, every missed support
of size through four incurs a word error. For a
nonzero guess at most one singleton can match it,
with conditional mass at most \(L\). Write \(p_k\)
for the conditional support probabilities. Then
\[
 p_0=1-\mathbb E[K\mid Z]+\sum_{k\ge2}(k-1)p_k
     \ge L+\sum_{k\ge2}p_k
\]
by \((n+1)L\le1\). All empty inputs incur error on
this path, covering every possible correct nonzero
guess without a hit. Thus the conditional expected
value of either polynomial is at most the scaled
work plus its maximum times the conditional error.
Now average and use only the unconditional pair law.
This gives both supporting lines
\[
 L\,\mathbb E D+A\eta\ge Ah,\qquad
 L\,\mathbb E D+B\eta\ge An\rho-(2A-B)P.
\]
Taking the maximum of zero and the two work bounds
proves the stated floor.

### A law attaining every point

For even \(n\) draw one of three kinds of side information.

* With probability \(\rho(1-(n-1)\rho)/L\), assign
  conditional probability \(L\) to each singleton.
  The remaining probability is empty. Probe in a
  fixed order and stop on the first hit.
* With probability \((n-1)\rho^2/L\), reveal a
  uniformly random perfect matching. Assign probability
  \(L\) to each edge as the entire set of flags, with
  the remaining mass empty. Probe one endpoint per
  edge, stopping at the first hit. Its partner is known.
* With probability \(1-\rho/L\) reveal the empty state.

Every site has marginal \(\rho\). Each pair is an
edge with probability \(1/(n-1)\) given the matching
type, so its unconditional probability is \(\rho^2\).
The first two types have total nonempty masses
\(h-P\) and \(P\). Conditional expected work on a
list of \(r\) possible groups is
\(r-L\binom r2\), giving exactly \(A/L\) and
\(B/L\) reads per unit nonempty probability. To
spend error, return zero immediately on a random
fraction of matching tasks first, followed by
singleton tasks. This attains the envelope even
at \(L=\rho\), where the side information leaves
every individual conditional marginal unchanged.

## Searching only for the first positive reply

For any \(n,L\) and probability \(z\) of a positive
reply, the reach bound gives
\[
 L\,\mathbb E D\ge \left(c-\tfrac12\min(1,nL)\right)z .
\]
For \(nL\le1,\ n\ge2\), the exact stronger envelope is
\[
 L\,\mathbb E D\ge Az+(1-A)(z-n\rho(1-\rho))_+,
 \qquad 0\le z\le n\rho-(n-1)\rho^2 .
\]
Take all support sizes in the work inequality. Every
hit contributes at least \(A\) and an all-positive
hit contributes one. The mass of all nonempty proper
supports is at most
\(\mathbb E[K(n-K)/(n-1)]=n\rho(1-\rho)\).
The upper success limit follows by majorizing
\([K>0]\) with \(K-(2/n)\binom K2\).

For equality use a singleton type of mass
\(\rho(1-\rho)/L\) as before. Use an all-positive
type of mass \(\rho^2/L\), with conditional probability
\(L\) on all ones and the rest empty. Make every
remaining input empty. This has the required first
and second moments. Search a fraction of the singleton
type first, then probe one site in a fraction of the
all-positive type. An untested proposed position can
be counted by adding one reveal if its flag is checked.

## Larger caps

At any \(L\), let \(t\) be the conditional probability
of a **correct** word on a support of size one or two.
A zero-path nonzero guess can match only one such
support and costs probability at most \(L\). Hence
\(s=(t-L)_+\le\min(mL,1-L)\). The reach bound gives
\(L\,\mathbb E[D\mid Z]\ge (1/2+L)s\).
Since \([1\le K\le2]\ge K-\binom K2\),
\[
 \boxed{\quad \eta + L+\frac{2L}{1+2L}\mathbb E D
                       \ge h .\quad}
\]
This remains valid when \(nL>1\). It uses no extra
debit for three or more flags. When the true density
is so high that \(h\) is negative the result is vacuous.

There is a close witness for the tested large-cap
values. Suppose \(r=1/L\) is integral, \(0<P\le h\le1\)
and \(r+\lceil rP/h\rceil\le n\). With probability
\(h\) give the predictor a list of \(r\) disjoint groups.
Choose the number of pairs by rounding \(rP/h\)
randomly to either neighboring integer with that mean.
All other groups are singletons. Use a uniform permutation
of the sites and mark exactly one uniform group. Reveal
the list but hide which group was chosen. Otherwise
reveal an empty task. Each conditional marginal is zero
or \(L\). By exchangeability the \(P\) total expected
marked pairs and \(h+P=n\rho\) expected flags give
the required moments at every pair and every site.

Probe one member per group and infer the final group
after \(r-1\) misses. Returning zero on a suitable
fraction of the nonempty tasks gives mean work
\((h-\eta)_+((r+1)/2-1/r)\). For the three large
widths \(r=625000\), and at zero and the test error
this exceeds the lower bound by exactly
\((1-h+\eta)(1/2+L)<.500002\) expected reads.

## Finite replay and prices

The [rational replay](quadratic_line_radius_strip_work.py)
enumerated 1,039 and 203 small-cap conditional laws
and 969 large-cap controls. For each zero-path subset
\(S\), let \(u(S)\) be the number of table rows with
zero flags on \(S\). The minimum total reads through
the first hit satisfy
\(d(S)=\min_{i\in S}\{d(S\setminus\{i\})+u(S\setminus\{i\})\}\)
with \(d(\varnothing)=0\). Award a free correct answer
after any hit and pick the most frequent word among
the remaining table rows. All 38,624 law/subset
checks passed. In 3,546 large-cap comparisons a
nonzero guess strictly improved on zero. All 60
extremal work and first-hit targets were attained.
The matching checks used all 3, 15 and 105 perfect
matchings at widths 4, 6 and 8 respectively.

Use \(\rho=(1-2^{-27}).87/2^{23}-2^{-100}\) and
\(\eta=.00641966\). The table gives floors on
expected reads, rounded for display. The last three
rows at \(L=.0000016\) use the larger-cap bound.

| Width | \(L=\rho\), exact word | \(L=\rho\), error \(\eta\) | \(L=.0000016\), exact word | \(L=.0000016\), error \(\eta\) |
| ---: | ---: | ---: | ---: | ---: |
| 65,536 | 65,091.702 | 3,402.816 | 4,012.029 | 209.719 |
| 262,144 | 255,089.649 | 194,007.999 | 13,270.356 | 10,075.283 |
| 1,048,576 | 939,193.856 | 879,110.610 | 32,136.079 | 30,129.929 |
| 2,097,152 | 1,678,224.780 | 1,619,691.663 | 60,576.845 | 58,570.695 |
| 4,194,304 | 2,667,407.276 | 2,612,239.911 | 106,370.941 | 104,364.790 |

For three separate marginal errors at most \(\eta\),
sum the last three rows, conditioning each time on
the other two arrays as part of the allowed information.
At \(L=\rho\) this requires at least 5,111,042.18
expected reveals. At the larger cap the corresponding
floor is 193,065.41. The [conservative acquisition
budget](quadratic_line_radius_strip_probes.md) of
18,381,627 seconds leaves at most 3.597 or 95.210
seconds per expected read respectively, including
the cost of obtaining the side information. This
price already charges raw positions, the 75-day
reserve, a proof and independent verification.
The required bit error is sufficient for the
three-word scheme. A strategy directly identifying
a prime can have a different error requirement.

These are bounds at a specified marginal. No empirical
claim about conditional probabilities after a production
sieve follows from the auxiliary laws. A new measurement
returning several correlated positions at once or a
direct aggregate lies outside the single-reveal model.
No predictive training, inference or proof of a target
prime took place.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B quadratic_line_radius_strip_work.py
~~~

The M4 used .12 user and .01 system seconds, .17 wall
seconds and 16,482,304 bytes peak RSS.
