# Starting proof attempts before the final sieve finishes

## Schedule and probability model

Use the [near-square positions](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearprice.md)
of a single scan. At successive completed sieve depths let
\[
       A_1\supseteq A_2\supseteq\cdots\supseteq A_D,\qquad
       X_j=|A_j|
\]
be the lists of survivors and their lengths. Here \(D\) indexes
the final list. The lists can have any joint law. For example
their means and variances can use the [finite-start
bounds](prime_near_supply.md).

Take \(m_j\) test slots at depth \(j\), in nondecreasing order of
depth, with \(M=\sum_j m_j\) and \(b=m_D\). Count planned slots
on the path where every test fails. At each slot choose uniformly
among the currently eligible positions never previously tested.
Use fresh randomness independent of the sieve and the modeled
prime flags. A real run can stop at the first success. For the
shortage estimate below, use available slots even on a scan that
cannot supply all \(M\) attempts.

Condition first on the sieve data through the last depth. The
**density model** assigns independent success flags of probability
\(p\), \(0<p<1\), to the distinct positions in \(A_D\). Other
positions fail. An independent model with every final probability
at least \(p\) also satisfies the upper bound on failure by
coupling. These are assumptions about primes after screening.
The choice probabilities and shortage inequalities need no
independence of survival at different depths or positions.

For the conditional statement, the schedule may be fixed by
the complete sieve data and external timings before exposing
the random draws of positions. At each step all earlier lists
must contain the current list. The proof uses symmetry of earlier
choices under any permutation of the current list. Changing
the schedule upon learning which earlier picks survived a later
sieve can break that symmetry. For the unconditional formulas,
fix the schedule independently of the sieve data, or apply the
formulas with moments conditional on a given schedule. One may
condition on independent timing randomness throughout.

## Conditional product

Write \(r_j=X_D/X_j\), assigning zero when \(X_j=0\) for \(j<D\),
and set \(r_D=1\) for the formal product. If \(X_D\ge M\), the
conditional failure probability is at most
\[
    \prod_{j=1}^D(1-pr_j)^{m_j}
           =(1-p)^b F(r),\qquad
    F(r)=\prod_{j<D}(1-pr_j)^{m_j}.                           \tag{1}
\]
Indices with no tests can be dropped.

To prove this, generate the uniform choices on the all-failure
path without revealing any success flags. At a slot using \(A_j\)
let \(R\) count earlier choices in \(A_j\) and let \(H\) count
earlier choices in \(A_D\). Conditional on \(R=s\), the already
chosen positions in \(A_j\) form a uniform \(s\)-subset. Indeed
any permutation of \(A_j\) preserves every earlier list and
the uniform selection rule. Thus \(H\) is hypergeometric with
conditional mean \(sX_D/X_j\). For a given history the next
chance to pick from \(A_D\) is
\[
                   g_s(H)=\frac{X_D-H}{X_j-s}.
\]
All denominators here are positive. Consequently
\(\mathbb E[g_s(H)\mid R=s]=r_j\), regardless of \(s\).

Earlier modeled failures weight this history by \((1-p)^H\).
Both that weight and \(g_s(H)\) decrease with \(H\), so their
conditional covariance is nonnegative. This follows by taking
two independent copies of \(H\) given \(R=s\) and multiplying
the two differences of function values. Hence
\[
 \mathbb E[(1-p)^H(1-pg_s(H))\mid R=s]
       \le(1-pr_j)\,\mathbb E[(1-p)^H\mid R=s].
\]
Average over \(s\) and iterate from the first slot to obtain (1).
This step accounts for sampling without replacement and for the
change in the law of past choices after failures.

## Charging just the missing slots

On any draw the first \(\min(M,X_D)\) scheduled slots can be
filled, since each list includes the whole final list before
previous choices are removed. Apply the same argument to this
prefix alone. Omitting a factor \(1-pr_j\) from a product in
\([0,1]\) increases it by at most \(p\). The conditional failure
bound for all draws is therefore
\[
                 (1-p)^b F(r)+p(M-X_D)_+ .
\]
Write \(\mu_j=\mathbb E X_j,\ \sigma_j^2=\operatorname{Var}X_j\)
and \(\Delta=\mu_D-M\). The unconditional additive charge is
at most
\[
  B_{\rm short}=
     \frac p2\left(\sqrt{\Delta^2+\sigma_D^2}-\Delta\right)
          \le\frac{p\sigma_D^2}{4\Delta}\quad(\Delta>0).       \tag{2}
\]
The first expression applies for either sign of \(\Delta\).
It follows from \(2(M-X_D)_+=|X_D-M|-(X_D-M)\) and
Cauchy–Schwarz. For positive \(\Delta\), rationalize the square
root to obtain the second inequality. Even when the scan is
short, some earlier choices can lie outside the final list and
leave extra usable slots. Formula (2) gives no credit for those.

If the policy instead abandons every short scan, replace (2)
by \(\Pr(X_D<M)[1-(1-p)^M]\), since the formal product in (1)
is at least \((1-p)^M\) also on a short scan.

## Bounding the mean product with first and second moments

Assume \(\mu_D>0\). Set \(\alpha_j=\mu_D/\mu_j\) for \(j<D\).
Then
\[
 \begin{split}
 \Pr(\text{all tests fail})\le B_{\rm short}+(1-p)^b
 \left[
 F(\alpha)\left(1+\sum_{j<D}
      \frac{m_jp\,\sigma_D\sigma_j}
           {(1-p\alpha_j)\mu_j^2}\right)
 +\frac{p^2}{2}\left(\sum_{j<D}
      \frac{m_j(\sigma_D+\sigma_j)}{\mu_j}\right)^2
 \right].                                                   \tag{3}
 \end{split}
\]
When \(\mu_D=0\) the final list is empty almost surely.

For the proof, tangency of \(1/x\) at \(\mu_j\) gives
\[
  r_j\ge X_D(2/\mu_j-X_j/\mu_j^2),\qquad
  \mathbb E(r_j-\alpha_j)\ge
           -\frac{\operatorname{Cov}(X_D,X_j)}{\mu_j^2}
           \ge-\frac{\sigma_D\sigma_j}{\mu_j^2}.
\]
At \(X_j=0\) the numerator \(X_D\) is also zero, so the first
inequality still holds with the specified convention. The
identity
\[
 \mu_j(r_j-\alpha_j)=(X_D-\mu_D)-r_j(X_j-\mu_j)
\]
and \(0\le r_j\le1\) give
\(\|r_j-\alpha_j\|_2\le(\sigma_D+\sigma_j)/\mu_j\).

On the unit cube the partial derivatives at \(\alpha\) are
\(-m_jpF(\alpha)/(1-p\alpha_j)\), and the absolute second
derivatives everywhere are at most \(p^2 m_i m_j\).
For \(i=j\) the exact prefactor is \(p^2m_j(m_j-1)\) if
\(m_j\ge2\), otherwise the derivative vanishes. Taylor expansion
along the segment from \(\alpha\) to \(r\) bounds the absolute
remainder by \(p^2(\sum_j m_j|r_j-\alpha_j|)^2/2\). Take
expectations and use the triangle inequality in \(L^2\).
The linear term uses the lower bound on the mean ratio because
its derivative is nonpositive. This proves (3) without
conditioning the moments on a sufficient final supply.

With interval enclosures on the means, use lower bounds for
\(\alpha_j\) in \(F\) and in each
\(F(\alpha)/(1-p\alpha_j)\) with \(m_j\ge1\). Each is a
coordinatewise decreasing product. Use lower bounds for
\(\mu_j\) in the remaining denominators, a lower bound for
\(\mu_D\) in (2) and upper bounds for standard deviations.
