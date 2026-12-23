# One polynomial for every odd-square query

## Conditional reduction · 2026-12-19

Use the center, complete-block sampler, notation and Dirichlet GRH
assumption of the [square-shift proof](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryproofshift.md).
The objective is to describe every requested interval using one
unwrapped polynomial at one center, without granting independence
between intervals. The [price calculation](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryanchor.md)
compares this plan against fresh random coefficients in each group.

Write \(X=2^{332981292}\), \(D=2^{111490646}\), \(Z=X/D\),
\(Q_0=6D\), \(B=2^{23}\), \(U=\sqrt Z/2^{250}\). Sample
\(A=Q_0m+5D-1\) in \([X/8,X/4)\) as before, with
\((Q_0 A\mid p)=-1\) at every prime \(5\le p\le B\).
Independently draw \(k_0\in\{2,4,6,8\}\) coefficients for a
**preselected** order \(k_0\), each uniform in \([0,U)\cap\mathbb Z\).
For \(0\le i<2^{23}\) put
\[
 y_i=b_0+b_1i+\cdots+b_{k_0-1}i^{k_0-1},\qquad
 N_i=A-Q_0(2y_i+1)^2 .
\]
With probability at least \(1-.000003\) over the sampled center,
for each such center, all orders and every \(k\le k_0\) **distinct
positions** in that row,
\[
        a^k\le\Pr(\text{all }k\text{ prime}\mid A)\le b^k,
       \qquad a=1.229\cdot10^{-7},\quad b=1.231\cdot10^{-7}.
                                                               \tag{1}
\]
This includes visits giving equal values. It bounds the probability
over fresh coefficients, without conditioning on any observed parity.

## Tightening the common Euler factor

Let \(Q=\prod_{p\le B}(1-1/p)^{-1}\).
The [integer wheel calculation](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryanchor.py)
gives \(28.39506469<Q<28.39506470\). Its lower and upper
enclosures use directed integer rounding with one extra error unit
per prime on the survival product. For \(x\ge B\), set
\[
 H(x)=\sum_{B<p\le x}-\log(1-1/p),\qquad
 v_*=\sum_{p>B}\frac1{(p-1)^2}.
\]
By the [Rosser–Schoenfeld product bound](quadratic_line_radius_strip_square_budget.md),
\[
 H(x)\le\log\frac{\log x}{\log B}
     +\log\frac{1+.002}{1-.002}
     <\frac{\log(x/B)}{\log B}+.005 .
\]
Each jump of \(H\) is at least \(1/p\). Integrating the positive
step function, or summing \(\int_p^\infty dx/x^2=1/p\), yields
\[
 v_*\le\left(\frac B{B-1}\right)^2
       \int_B^\infty\frac{H(x)}{x^2}\,dx
 \le \left(\frac B{B-1}\right)^2
           \frac{1/\log B+.005}{B}<8.1\cdot10^{-9}.
\]

Use \(z=2^{620000}\) and \(T=\sum_{B<p\le z}(Q_0A\mid p)/(p-1)\).
Conditional on any allowed CRT residue \(r\bmod M\), the sampler
takes \(m=r+Mj\) over \(G>2^{209000000}\) consecutive block indices.
In the expansion of \(T^{16}\), a prime with odd multiplicity
makes the mean over a complete joint period zero. Indeed the
character argument is affine with invertible slope at each of
the primes and the distinct primes decouple by CRT.
The incomplete mean costs at most \(z^{16}/G\) per character product.
For all-even multiplicities use the bound one. Every even tuple
admits a pairing of its equal primes. Counting each such pairing
allows an upper bound by the number of perfect matchings times
\(v_*^8\). Since \(\sum_{p\le z}1/(p-1)<17\),
\[
 \mathbb E(T^{16}\mid r)
    \le 2027025\,v_*^8 + 17^{16} z^{16}/G,\qquad
 \Pr(|T|>.0005\mid r)<.0000026 .                             \tag{2}
\]
For the last comparison use
\(2027025(8.1\cdot10^{-9}/.0005^2)^8<.0000025\).
The estimate is uniform in \(r\). The log of the post-wheel
Euler product differs from \(-T\) by at most \(2v_*\).
This is a single center event shared across all bins and groups.

## Finer bins for six and eight moments

The following choices cover all four orders simultaneously.
They replace only the grid and error thresholds in the
[affine circle calculation](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryproofshift.md).
Keep \(P=2^{52000000},R=2^{50000000},z\) and the original \(U\).
Take
\[
 0\le y<2^{165}U,\qquad V=U/2^{1300},\qquad
 1\le\Delta\le2^{644},\qquad p\mid\Delta\ \Longrightarrow\ p\le B .
\]
There are \(2^{1465}\) full bins of length \(V\) and at most
\(2^{1288}\) pairs of a modulus and one residue. Each polynomial
image lies inside this grid since \(i^7<2^{161}\) and there are
at most eight terms. Here \((2y+1)^2\le 2^{-168}Z\) on the integer
grid, giving \(X/16<N(y)<X/4\). The same interior condition holds
on continuous bins with slack in the candidate bounds.

For clarity the following are absolute error bounds using the
notation \(S,W,G_0,V_0,I_0,B_0,E\) of the circle calculation.

* On minor arcs \(8\Delta^2(V/\Delta+1)<\sqrt Z\) still holds.
  Thus \(|W|^2\le2^{44}Z/P\). Since \(\int|S|^2\le2^{60}Z\),
  fewer than \(2^{4800}Z/P\) coefficients have minor error
  \(\ge2^{-2300}\sqrt Z\).
* For \(v=Z|\beta|\), the major arc bounds
  \(|W-G_0 I_0|\le2^8q(1+v)\),
  \(|G_0|\le\sqrt{8\Delta^2/q}\) and
  \(|I_0|\le4\sqrt Z/\sqrt{1+v}\) give
  \(|W|\le2^{650}\sqrt Z/\sqrt{q(1+v)}\).
  The bound \(2^{264}Xq^2(1+v)^2\) on the summed squared prime
  error is independent of the grid. Multiplying it by the
  squared bound for \(W\) and adding the major approximation
  error from \(W-G_0 I_0\) gives
  \(\sum_{(a,q)=1}|E|^2\le2^{1570}XZq(1+v)\).
  In the second term use \(|B_0|\le2^{32}/q\) and
  \(|V_0|\le2Z/(1+v)\). Integrate over
  \(|\beta|\le P/(qZ)\) and use
  \(\sum_{q\le P}1/q\le1+\log P<2^{26}\).
  The squared norm is below \(2^{1610}XP^2\). Fewer than
  \(2^{6300}DP^2\) coefficients have major error
  \(\ge2^{-2300}\sqrt Z\).
* The extension error is bounded by
  \(3\cdot2^{70}\sqrt Z\sqrt{R/P}<2^{-2300}\sqrt Z\).
  All primes of \(\Delta\) are in the wheel. Their local factors
  still agree with the generic ones at admissible centers,
  independently of the chosen residue. In the large-modulus
  argument the combined multiplier is bounded already by
  \(\prod_{p\mid\Delta}(1-1/p)^{-1}\le Q<29\). Thus the
  previous \(2^{300}(Z/z+R)\) bound for exceptions at threshold
  \(2^{-50}\) applies directly. The absolute tail from small
  primes whose product exceeds \(R\) is still below \(2^{-64}\).

As \(V/\Delta\ge2^{-2194}\sqrt Z\), the three Fourier errors
fit in the original \(2^{-49}\) normalized error in equation
(5) there. For a fixed bin and residue the exception count is
below
\[
 2^{4800} Z/P+2^{6300}DP^2+2^{300}(Z/z+R)<Z2^{-619000}.
\]
Divide the union over at most \(2^{2753}\) choices by the
population \(>Z2^{-565000}\). The lost probability is
below \(2^{-51000}\). Combining with (2), the log weight per
integer point on every such progression is between
\(Q\exp(-.000501)\) and \(Q\exp(.000501)\), absorbing the
normalized error and integer rounding. Divide by \(\log X\)
and \(\log(X/16)\) respectively to obtain prime fraction between
\(1.2295\cdot10^{-7}\) and \(1.2309\cdot10^{-7}\).

For any \(k\le k_0\), condition on coefficients of degree at
least \(k\). The Vandermonde image of the first \(k\) coefficients
has determinant of absolute value
\(\Delta=\prod_{j<l}|i_j-i_l|\le2^{23\binom82}=2^{644}\)
supported on the allowed primes. Its inverse has absolute row
sums at most \(8!\,2^{7\cdot161}<2^{1143}\) by cofactors.
Pulling back a bin therefore moves any coefficient by at most
\(2^{1143}V=2^{-157}U\). Enlarge and shrink the coefficient
box by \(2^{-156}U\) on every face. Their integer counts are
within relative error \(2^{-150}\) of \(U^k\).
As in the original proof, the translated lattice on each
whole bin is a disjoint union of products of progressions
modulo \(\Delta\), by the adjugate identity. Use inside bins
for the lower and all meeting bins for the upper. The two
prime rates above, raised to the \(k\)th power with the box
errors, give (1). The total center loss is below .000003.

## One row and dependent parities

For an even order \(t\le k_0\) put
\[
 P_t(w)=\sum_{r=1}^t(-2)^{r-1}\binom wr,\qquad
 F_t(n)=\sum_{r=1}^t(-2)^{r-1}\binom nr
                    \begin{cases}a^r&r\ {\rm odd},\\ b^r&r\ {\rm even}.\end{cases}
\]
For integer \(w\ge0\), \(P_t(w)\le[w\ {\rm odd}]\). Indeed
the full binomial sum equals the indicator. Using
\(\sum_{w\ge0}\binom wr z^w=z^r/(1-z)^{r+1}\) on its tail gives
\[
 \sum_{w\ge0}\big([w\ {\rm odd}]-P_t(w)\big)z^w
   =\frac{2^t z^{t+1}}{(1-z)^t(1-z^2)} .
\]
All coefficients are nonnegative. For prime visits \(W\) on
any preassigned \(n\) positions, (1) bounds each binomial
moment by summing over distinct index sets. Thus
\(\Pr(W\ {\rm odd}\mid A)\ge F_t(n)\) at each good center.

Partition the first \(2^{23}-2^{23-g}\) indices into \(g\)
successive groups of lengths \(2^{22},2^{21},\ldots,2^{23-g}\).
For a subset \(S\) of groups let \(W_S\) count prime visits
in their union. Pointwise,
\[
 [\text{some group has odd prime count}]
   =2^{1-g}\sum_{S\subseteq\{1,\ldots,g\}}[W_S\ {\rm odd}] .
\]
If there is an odd group, toggling it pairs even subsets with
odd ones. Otherwise every summand vanishes. The subset lengths
are exactly \(s2^{23-g}\) for \(0\le s<2^g\), once each. Hence
a conditional lower is
\[
            2^{1-g}\sum_{s=0}^{2^g-1} F_t(s2^{23-g}).         \tag{3}
\]
These subsets only enter the proof. The reader queries groups
in order until one is odd and then bisects that group, taking
at most 23 answers. There is no conditioning of (1) on earlier
answers. For fresh coefficients per group the different group
events are independent given \(A\), allowing the separate
lower \(1-\prod_j(1-\max(0,F_t(2^j)))\) instead.

Deduct the center loss once. The original ordinary false-mark
and trace-four distance charges remain below \(2\cdot10^{-7}\)
and \(2^{-900000}\) since the enlarged grid retains the same
candidate size, progression, wheel and maximum position count.
Also deduct sampling, reader and earlier-discovery risk. All
queries have the form
\[
 [q^A]\,X(q)^7\sum_{i\in I}q^{6D(2y_i+1)^2}
\]
for a contiguous interval \(I\) in one polynomial row.
The row costs \(k_0\log_2 U\) uniform bits plus center setup.
No training or fitted ranking is used. The high coefficient,
decoding, retries, final proof and independent verification
still require an end-to-end price. This derivation used no
production powers, arithmetic runs or new labels.
