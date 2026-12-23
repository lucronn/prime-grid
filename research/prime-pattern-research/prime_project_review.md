# A local screen bound for the ordinary cubic graph

## Random line, one primary · 2026-12-19

Keep the [unpermuted cubic graph](prime_project_dimension.md)
on the full [23-shift grid](prime_cube_compact.md).
This argument uses the random quotient and the
actual screen flags in a single XOR class. It
needs neither a bound on the global survivor count
nor extra address randomization.

Write \(q=2^{23}\), let \(P_x\) indicate primality
of the label at slot \(x\), and let \(S_x\) indicate
survival of trial division by primes
\(2^{20}<\ell\le 2^B\), \(20\le B\le30\). Put
\[
 \rho=\prod_\ell(1-1/\ell),\quad
 H_1=\sum_\ell1/\ell,\quad
 p=m/(\varphi(m)\log X).
\]
The [wheel bounds](prime_cube_wheel.md) give
\(.897<qp<.903\). The same two-sided product bounds
give \(H_1\le-\log\rho<.42\), using
\((30/20)(1+1/(2\log^2 2^{30}))/
(1-1/(2\log^2 2^{20}))<1.51\).

For each true pair \(x,y\), put \(s=x+y\) in the
binary field. Of the \(q/2\) unordered pairs of
difference \(s\), remove the true one. Write \(r_{xy}\)
for the fraction of the remaining \(M=q/2-1\)
pairs with both endpoints surviving. Include the
formal pair \(\{0,s\}\) in this fraction when
present and charge any competing singleton in full.
The following bound includes correlation between
the actual pair and the screens, under Dirichlet GRH.
\[
 \mathbb E\sum_{x<y}P_xP_y(r_{xy}-\rho^2)^2
              < .41\cdot44\cdot10^{-6}.                    \tag{1}
\]
Expectations here use independent denominator draws
before the single coupling for distinct denominators.

Let \(Z=\sum_x P_x\). A singleton always succeeds.
For a nonzero true pair, the [line calculation](prime_project_dimension.md)
gives loss at most \(r_{xy}/4+1/(q-1)\). A pair
involving zero succeeds by singleton priority.
Use \(u\le\tau+u^2/(4\tau)\) with \(\tau=.005\) on
\(u=r_{xy}-\rho^2\) at \(Z=2\). Dropping the
restriction \(Z=2\) only on the square in (1) gives
the following lower bound before the usual grid,
ordinary mark and execution costs.
\[
 \Pr(Z=1)+\left(1-\frac{\rho^2+.005}{4}
                   -\frac1{q-1}\right)\Pr(Z=2)-.000226.   \tag{2}
\]
Use the weighted count estimate on the two events.
Transfer that weighted event to the rounded grid
once. Equation (1) already uses rounded shifts.

For a 45-bit word with two ordinary proposals,
choose a fair first pair. Screen it and attempt
one endpoint if both pass. If either fails, try
the other pair directly. A singleton takes priority
without screening. This uses at most **two extra
label screens** and has the same credited success
as ranking all viable pairs on supports of size
one or two, with the stated full singleton debit.
One proposal needs no screen. The [direct projected
update](prime_project_dimension.md) still requires
an independently priced acquisition algorithm.

### A sufficient cutoff

At \(B=25\) the same product bounds give
\(\rho\le(20/25)(1+1/(2\log^2 2^{20}))/
(1-1/(2\log^2 2^{25}))<.804\). Thus the pair
penalty \(c=(\rho^2+.005)/4+1/(q-1)<.162855\).
For a count \(z\) use the degree-seven polynomial
in the binomial basis \(\binom zr\), \(r=1,\ldots,7\),
with coefficients
\[
  1,\quad -1-c,\quad 3c,\quad 2-6c,\quad -5+10c,
       \quad 9-15c,\quad -14+21c .
\]
It agrees with the desired payoff through seven.
For \(z>7\) the alternating partial sums give
\([z(1-2z)/6+c\binom z2]\binom{z-3}5\le0\).

Keep the full previous absolute debits for dependent
five- and seven-sets in the [seven-term estimate](prime_cube_trim.md).
Their negative coefficients have decreased in
magnitude. There are no dependent triples. All
other signs agree with the original estimate.
The decrease of the resulting bound is at most
\[
 c\left[\frac{x^2}2\left(1-x+\frac{x^2}2
    -\frac{x^3}6+\frac{x^4}{24}-\frac{x^5}{120}\right)
                  +10^{-5}\right]< .165c,
 \qquad x=qp_- .
\]
Indeed, for the positive terms of the penalty use
\(\binom qr\le q^r/r!\), dropping any subtracted
dependent counts. For its negative terms use
\(\binom qr\ge (1-21/q)q^r/r!\). The relative
moment factors \(1\pm2^{-25}\) and
\(p_+/p_-\le1+10^{-12}\) then cost less than
\(10^{-5}\) in all, since the absolute exponential
sum \(x^2 e^x/2<2\). Use \(.8995<x<.8996\) from
the [wheel calculation](prime_cube_compact.md).
The weighted event has three count rectangles at
each shift split with weights of magnitude at most
one, so the old transfer allowance suffices.

With the old ordinary debit, zero prior exclusions,
the stated execution allowance and a correctly
acquired word, the resulting conditional floor is
\[
       .52818-.165\cdot.162855-.000226
                              >\mathbf{.5010}.
\]
This exhibits a sufficient screen depth for the
unpermuted graph. The calculation grants no elapsed
time improvement for acquiring the word.

## Proof of the local second moment

For \(j=0,2,4\) and any \(j\) further distinct slots
\(z_i\) disjoint from the true pair, we claim
\[
 \left|\frac{\mathbb E[P_x P_y\prod_i S_{z_i}]}{p^2}
                      -\rho^j\right|\le\epsilon_j,\qquad
 (\epsilon_0,\epsilon_2,\epsilon_4)
                 =(3.3,10,20)\cdot10^{-6}.                \tag{3}
\]
Only \(j+1\) shifts need to be replaced by uniform
ones. First choose a coordinate on which \(x,y\)
differ. As long as two projected indices agree,
add one coordinate separating them. Each addition
increases the number of distinct projections.
Freeze all other shifts. Write \(U\) for the shift
interval length denoted by \(Y\) in the grid proof.

### Uniform shifts and congruence conditions

For a product \(R\) of at most twelve different
secondary primes, \(R\le2^{360}\). Prescribe the
anchor and chosen shift residues modulo \(R\).
The two true labels must be units modulo \(R\).
Orient the first separating bit so that \(x\)
has bit zero. Fix the values of every other shift.
First count the anchors for which \(x\) is prime.
For each such anchor count the first shifts for
which \(y\) is prime. Both counts are on reduced
progressions of step \(mR\), with at least
\(2^{k+448}/R-1\) positions each. The
[two-endpoint bound](quadratic_line_radius_strip_grh.md)
costs at most \(2^{29}\sqrt X\) per progression,
since \(mR<\sqrt X\) and all endpoints, allowing
one extra step, are inside \((X/2,X)\). Relative
to the main term the cost is below \(2^{-393}R\)
using \(p>2^{-24}\). The logarithmic variation is
below \(2^{-28}\) per count. Replacing the residue
frequencies by \(1/R\) costs at most \(R/2^{k+448}\)
relatively per parameter. Thus for any prescribed
set of residue tuples the prime-pair mass equals,
within relative error \(2^{-26}\),
\[
 p^2 (R/\varphi(R))^2
   \Pr_{\rm uniform\ residues}
     (\text{tuple in the set and both true labels units}).
\]
The two true forms have independent uniform values
modulo each \(\ell\mid R\). Conditioning them to be
nonzero cancels \((R/\varphi(R))^2\), and CRT
separates the primes.

For a given \(\ell\), call \(b_\ell\) the probability
that any of the \(j\) other forms vanishes, with
the two true forms conditioned to be nonzero.
The projected indices are distinct. Any three
augmented binary indices have a unit minor. Indeed
reflect bits to send one vertex to zero, then
select a nonzero two-by-two minor of the other two
distinct nonzero binary rows. The determinant is
\(\pm1\). Every single extra form thus vanishes
with probability \(1/\ell\) under the conditioning.
Any two vanish with probability at most
\(1/(\ell-1)^2\) by removing the conditioning in
the numerator. Consequently both \(b_\ell\) and
\(1-(1-1/\ell)^j\) lie between
\(j/\ell-\binom j2/(\ell-1)^2\) and \(j/\ell\).
This proof allows affine dependencies among all
four or six indices.

Use the two Bonferroni truncations of orders 11
and 12 on the events indexed by \(\ell\), keeping
the prime indicators as weights. Their ideal gap
after division by \(p^2\) is at most
\((jH_1)^{12}/12!\). The sum of absolute ideal
terms is at most \(\exp(jH_1)<6\). The product of
the \(1-b_\ell\) differs from \(\rho^j\) by at most
\(\binom j2 H_1/(2^{20}-1)\), by telescoping.
The total uniform error in (3) is therefore bounded by
\[
    6\cdot2^{-26}+\frac{(jH_1)^{12}}{12!}
        +\binom j2\frac{H_1}{2^{20}-1}.                  \tag{4}
\]

### Rounded shifts on the same draw

Apply the [real-frequency transfer](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcycle.md)
to the entire product of flags, **before** expanding
any screen. First replace the separating shift.
For each replaced coordinate the factors split into
functions of \(a\) and \(a+\Delta\). Parseval bounds
the absolute error by \(\sqrt{1+U/K}\,2^{-42}\)
times the two root mean squares on the respective
intervals of lengths \(K,K+U\).

If the coordinate separates the true pair, each
side contains a prime indicator of mean at most
\(h=(1+2^{-26})p\) by the same progression estimate.
If both true flags occur on one side, average the
squared norm of that side over the already uniform
first separating shift. The true flag independent of
that shift has mean at most \(h\) over the relevant
interval. The other has conditional mean at most
\(h\) over the uniform shift. Thus the averaged
squared norm is at most \(h^2\), and Cauchy–Schwarz
gives an averaged norm at most \(h\). The other
side is bounded by one. All enlarged intervals
fit in \((X/2,X)\) in original label units.

In both cases the extra error divided by \(p^2\)
is at most \(\sqrt2\,2^{-42}h/p^2<3.1\cdot10^{-6}\)
per replacement. Adding at most \(j+1\) such terms
to (4) gives (3).

The \(M\) competing pairs are disjoint, so every
off-diagonal term in the square of \(r_{xy}\)
uses four distinct extra slots. On the diagonal
use \(P_xP_y\) alone. Expanding the centered square
and applying (3) gives an upper bound per true pair
of
\[
 p^2\left(\epsilon_4+2\rho^2\epsilon_2+
     \rho^4\epsilon_0+\frac{1+\epsilon_0}{M}\right)
 <44\cdot10^{-6}p^2 .
\]
Summing and using \(\binom q2 p^2<.41\) proves (1).
