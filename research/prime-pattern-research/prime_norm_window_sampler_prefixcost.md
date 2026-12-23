# Concentration of the original first-strike prefix cost

Use the [third-band share](prime_norm_window_sampler_thirdshare.md)
on 768 segments, with all early residues through \(P=2^{24}\) and
the first strike per address through \(Z=2^{32}\). In the
[forecast](prime_norm_window_sampler_forecast.md) the compensator is
\[
 C_0=B_0+\sum_{P<p\le Z} t_p(3r_p-2r_p^2).
\]
Here \(t_p=\log_2p\), and \(r_p\) is the distinct live root count
divided by \(p\). On the true uniform draw, outside the flat-segment
exception of probability below \(2^{-39}\), this is bounded above by
one random variable of **mean below 215,976,084** and **standard
deviation below 52,100**. The repeated-index correction is included.
For \(T>215976084\) use
\[
 \Pr(C_0>T)\le 2^{-39}+
 \frac{52100^2}{52100^2+(T-215976084)^2}.
\]

| Compensator threshold | Probability below |
|---:|---:|
| 216,100,000 | .150220 |
| 216,200,000 | .051358 |
| 216,300,000 | .025219 |
| 216,500,000 | .009793 |
| 217,000,000 | .002583 |
| 218,000,000 | .000663 |

A stopped-record transfer still needs the reference deviation,
the missed-square allowance, the intercept windows and any later
observation costs. The missed and centered variance bounds are
2,845,000,000 and 2,224,000,000 respectively. These estimates give
a sharper rejection tail. Three million spare bits after all charges
remain unproved.

## Majorant and moments

Keep the same 255 tangent intervals and \(c_p=t_p(3-4v)\) from
the third-band share. Use \(Q_1-Q_2+Q_3\) from the forecast,
adding \(B_0+\sum_p2t_pv^2\). In its mixed triple correction
\(U\), omit addresses in segments that are flat modulo the
corresponding prime, still ignoring survival. This yields the
asserted majorant outside the same exception. Put \(S=768\),
\(w=16384\), \(N=Sw\), and \(A_p=\prod_{2^{20}<l<p}(1-1/l)\)
over primes. Work with the original random walk, with
\(\lambda<3.014\cdot10^{-9}\).

The complete-residue calculations below use the forecast's wrap
boxes for all four coordinates. Each new product involves up to
six addresses, at most two collision primes and the same order-200
Bonferroni comparison on earlier survival. In a box the constants
of the affine forms and the equalities at repeated indices are fixed.
Average box endpoint errors before summing, as in the forecast.
The aggregate errors are below \(2^{-100}\) for each moment,
including after conversion to variance. For \(Q_r,\ r=2,3\), write
\[
 B_r=\binom wr S^r\sum_p c_p A_p^r/p^r,\qquad
 \beta_r=r/(P\cdot.624^r).
\]
Then \((1-\beta_r)B_r\le E Q_r\le B_r\) up to these errors.
The earlier repeated-index estimate for the product at different
collision primes gives the factor
\[
 J_r=(1+4/P)
 (1+2.33r^2(.5/N+(2^{-20}+\lambda)/w)).
\]
Indeed the reciprocal mass below \(Z\) is under .5, so even the
\(1/K\) box term in the walk agreement estimate fits the allowance
for \(\lambda\). The diagonal calculations below replace only the
same-prime part of the second moments.

At one address the survival indicators are nested. For \(p\le q\)
their covariance is \(A_q(1-A_p)\). For each successive interval
let \(m\) upper-bound its total \(c_p/p\), and \(b\) the cumulative
bound before this interval. Let \(L,H\) bound survival below at
exit and above at entry. The interval contributes at most
\((2bm+m^2)H(1-L)\) to one address's variance. Sum and multiply by
\(N(1+\lambda)/(1-\lambda)\) for the grid, using independence at
distinct indices on one row under complete residues and the walk
bound across rows.

For \(Q_2^2\) at the same collision prime, two pairs with four
different indices have joint live collision probability \(A_p^4/p^2\)
by the four-coordinate Vandermonde matrix. This part fits inside the
corresponding diagonal of \(B_2^2\). Two pairs sharing one index
still have two independent collision equations at three distinct
indices. Identical index sets require at least one equation. Ignore
survival in these last two cases. There are at most \(w^3 S^4\)
ordered pair-of-pair choices sharing one index and
\(\binom w2 S^4\) sharing both. Thus
\[
 \mathrm{Var}(Q_2)\le(J_2-1+2\beta_2)B_2^2+
 S^4\sum_p c_p^2\left[\binom w2/p^3+w^3/p^4\right].
\]

## Mixed triples

Write \(U^*\) for the mixed sum before clipping. A mixed triple
specifies a repeated index on two different rows and a third
address at another index. There are at most \(N^3/(2w)\) choices.
Let
\[
 f_p=\frac{N^3c_p}{2w p^3},\quad F=\sum_p f_p,\quad
 D=\sum_p\sqrt p\,f_p,\quad
 h=1+\frac{2Z\lambda}{(S-1)(1-\lambda)}+2^{-100}.
\]
After averaging over row pairs, equality of the repeated-index
values at \(p\) costs at most \(h/p\) by the original walk covariance
bound. Conditional on translations and wraps the third address
contributes \(1/p\) under complete residues. Consequently
\(E U\le E U^*\le hF<271\). Dropping flat segments costs at most
\(3/p^3\) per triple by the union bound over the three rows, giving
\(E(U^*-U)\le3F/P\).

For different collision primes \(p,q\), the third addresses of
two mixed triples each contribute their usual \(1/p,1/q\) after
freezing translations and wraps. For the remaining two repeated-index
equalities, consider the two intervals of transitions between each
pair of rows. For equal intervals the probability of both equalities
is at most \(h/\sqrt{pq}\) averaged over the common interval, by
Cauchy. The fraction of such pairs is \(1/\binom S2\).

For distinct intervals choose one transition in the first outside
the second, swapping their names if needed, and any transition
in the second. Condition on everything except the two independent
intercept jitters, uniform in \([0,2^{36})\). In an interval the
final minus initial intercept equals a fixed displacement reduced
to \([0,K)\), plus the sum of the chosen jitters inside, minus
zero, one or two copies of \(K\). This follows by starting at
any initial value in \([0,K)\) and using \(2^{37}<K\). It holds
even if that initial value depends on a chosen jitter outside
the interval. Each of the two equality tests therefore admits
at most three congruences. Bound the jitter in the second interval
first, then the unique one in the first for every admissible
second jitter. The joint probability is at most
\(9(1+2^{-4})^2/(pq)\). The off-diagonal part of \(E U^2\) is thus
at most
\[
             M=9(1+2^{-4})^2 F^2 + hD^2/\binom S2 .
\]

For the product \(Q_{3,p}U_q\), \(p\ne q\), remove the clipping
and drop any survival conditions at \(q\). At \(p\) the first
triple has three distinct indices, so its collision probability
is independent of translations and wraps. Its earlier survival
factors at the other primes are likewise independent of them
in the complete-residue calculation. The off-diagonal sum is at most
\((1-1/P)^{-3} B_3 E U^*\). After subtracting \(E Q_3 E U\),
the excess is at most \((4/P+\beta_3+3/P)B_3hF<20 B_3 hF/P\).

At one prime the clipped distinct and mixed triples are disjoint
subsets of all triples of nonflat addresses at one residue.
Use the [same generating function](prime_norm_window_sampler_thirdshare.md)
for their combined diagonal \(D_3\), charging it once. Overall
\[
 \mathrm{Var}(Q_3+U)\le
 (J_3-1+2\beta_3)B_3^2+D_3+M+40 B_3 hF/P.
\]
Add the three standard deviations by the triangle inequality.

The [192-bit replay](prime_norm_window_sampler_prefixcost.py) checked
7,058 small interval and wrap cases. One low-priority single-threaded
run used 2.31 user and .05 system seconds, 2.44 wall seconds and
117,342,208 bytes peak RSS. Including preliminary checks, seven
timed runs used 14.22 user and .37 system seconds, 15.19 summed
wall seconds and 117,489,664 bytes peak RSS. The computations used
only generated miniature cases and numerical enclosures.
