# The cost of capturing a bundle's prime hits

## Protocol · 2026-12-20

Use the [bundle disclosure and square majorant](prime_norm_window_bundles.md)
on the 56 guarded quartets. Try extending the 22-answer
obstruction beyond 29 quartets per bundle. Charge each selected
slot a fixed \(\lambda=.437\) times its trimmed probability
cap, whether that slot adds coverage or duplicates other hits.
Test the resulting maximum over **every** subset. Use the
remaining mass of each slot outside the other quartets and
the second moment of this mass over independent translations.
Try to halve the ordinary bounded-differences variance using
invariance under a common shift.

Analytic prediction before miniature replay: through size 34
the resulting upper bound including truncation is below .50,
with gross bound near .49984 at \(34+22\). The same test
should fail at \(35+21\). Reject the extension at any size
whose upper bound reaches .50. Keep all constants and the
disclosure order of the bundle calculation.

On a cycle of eight sites exhaust the independent shifts and
all subsets of six slots in three quartets. Include duplicate,
overlapping, empty and short slots and fractional padding.
Check the exclusive-mass identity, the bound using all chosen
slots, both moments against displacement correlations,
one-coordinate conditional means and the variance bound.
Require the duplicate-counting and missing-displacement
controls to fail somewhere. Exhaust a rational grid of the
two-bundle packing inequality and require a counterexample to
an excessive price. Round all physical upper bounds outwards
with rational arithmetic. Use a single low-priority offline
thread, no production labels or model selection.

## Charging a slot even when it overlaps

Assume the same Dirichlet GRH input and \(j+2\ell\le61979578\)
as in [the bundle calculation](prime_norm_window_bundles.md).
Put \(s=.017569,\ p=s/131072,\ t=2^{22}p=32s\) and \(a=t/2\).
Condition on all the wheel, low and high words and the
partition, before revealing the relative middle words.
Each slot is now a fixed set \(T\) in the middle-word cycle
of length \(H\), trimmed to measure at most \(p\).
All measures and Fourier coefficients use uniform probability.
All slots of quartet \(i\) translate by the same shift \(u_i\).
The shifts are independent uniform before disclosure. Revealing
their differences in each bundle leaves a uniform common
rotation there, independent between bundles.

In a bundle of \(b\) quartets use the random variable
\[
 D_b=\max_{\mathcal L}
 \frac{|\bigcup_{T\in\mathcal L}(T+u_{i(T)})|
       -\lambda p\,\#\mathcal L}{1-\lambda}.
\]
The bars denote **measure**, and the empty list is allowed.
The union counts even exact duplicate sets only once.
The maximum ranges over every subset of slots, including
subsets too large for the answer budget.
For a list costing \(x=p\,\#\mathcal L\) with hit probability
\(y\) we have
\[
             y\le x,\qquad y\le\lambda x+(1-\lambda)D_b .
\]
With all public inputs fixed, any 22-answer tree nominates
at most \(2^{22}\) slots across all its leaves. The union
of these nominations has total cost at most \(t\).

If every bundle has \(y\le a\), packing all the mass into
two parts of size \(a\) bounds success by \(t-a^2\).
Indeed transferring mass from a smaller part to a larger
one decreases the product of failure probabilities.
If a bundle has \(y\ge a\), the union bound in the other
bundles and independence give
\[
 y+(1-y)(t-x)=t-a^2+(y-a)^2-(1-y)(x-y).
\]
The final penalty is at least
\((1-t)(1-\lambda)(y-D_b)_+/\lambda\ge t(y-D_b)_+\)
since \(\lambda=.437\le1-t\). The derivative of
\((y-a)_+^2\) on \([0,t]\) is at most \(t\). Thus the score
above \(t-a^2\) is at most \((D_b-a)_+^2\).
For the other bundle one may always use its full padded
union probability \(C\) in place of its priced maximum.

## Variance of the priced maximum

Deleting quartet \(i\) can only decrease \(D_b\). In any
maximizing list the contribution to the union from its
\(k\) selected slots is at most \(kp\), so the decrease
after charging them is at most \(kp\le s\).
Holding the other shifts fixed therefore puts \(D_b\) in
an interval of length \(s\). The conditional variance from
resampling that coordinate is at most \(s^2/4\).

In the product Fourier expansion, the sum of these expected
conditional variances counts each squared nonconstant
coefficient once per nonzero coordinate of its frequency.
Invariance under simultaneous translation requires the sum
of the frequencies to vanish. Hence every nonconstant term
is counted at least twice, and
\[
                       \operatorname{Var}D_b\le bs^2/8.
\]

## Mean from singly covered points

For each quartet pad its trimmed union \(A_i\) to the function
\[
 f_i=1_{A_i}+\frac{s-|A_i|}{1-|A_i|}1_{A_i^c}.
\]
At each site, imagine independent Bernoulli covers with the
translated probabilities \(f_i\). A real hit forces a cover.
Let \(B\) be the integrated probability of at least two
covers for the given shifts. The normalized part of a
slot outside **other quartets** is
\[
 e_T=p^{-1}\mathbb E_x 1_T(x-u_i)
                      \prod_{j\ne i}(1-f_j(x-u_j)).
\]
At a site with exactly one cover, a selected union hit
requires a selected hit in that quartet. Use a union bound
on those slots, and allow all multiply covered sites for free.
Maximizing the resulting additive score gives
\[
 (1-\lambda)D_b\le B+p\sum_T(e_T-\lambda)_+.
\]
This is valid even when several slots in one quartet hit
the same site. Writing \(m=b-1,\ r=(1-s)^m\), independence
of the shifts gives
\(\mathbb E B=1-(1-s)^b-bsr\) and
\(\mathbb E e_T=\tau r\), where \(\tau=|T|/p\le1\).

### One Selberg replacement in the slot moment

Put \(q=1-2s\) and \(J_i(d)=\mathbb E_x f_i(x)f_i(x+d)\).
Write \(J_T\) for the same correlation of \(1_T\).
The [bundle bound](prime_norm_window_bundles.md) gives
\(\mathbb E J_i=s^2,\ 0\le J_i\le s,\ \mathbb E J_i^2\le15s^4\).
Expansion in nonnegative powers, with \(J_i^k\le s^{k-2}J_i^2\)
for \(k\ge2\), gives
\[
 M_m=q^m+m q^{m-1}s^2+
      15s^2\big((1-s)^m-q^m-m q^{m-1}s\big)
 \ \ge\ \mathbb E_d(q+J_i(d))^m .
\]
Independence of the other shifts gives the exact identity
\[
 \mathbb E e_T^2=p^{-2}\mathbb E_d
           J_T(d)\prod_{j\ne i}(q+J_j(d)).
\]
Hölder with measure \(J_T(d)\,d\mathbb P(d)\) bounds the
product by the largest integral with one factor raised
to \(m\). Separate its constant \(q^m\) before applying
the sieve. For \(G(d)=(q+J_j(d))^m-q^m\) we have \(G\ge0\),
\(\widehat G(0)\le M_m-q^m\) and
\(\sum_\xi|\widehat G(\xi)|=G(0)\le1\), since the
correlation has nonnegative Fourier coefficients.

In \(\mathbb E_{x,d}1_T(x)1_T(x+d)G(d)\) replace just
the second indicator by the slot's nonnegative Selberg
majorant. Its mean is at most \(13p\) and each nonzero
Fourier coefficient has modulus at most \(13p\,2^{-22}\).
Since \(|\widehat{1_T}|\le\tau p\), this proves
\[
 \mathbb E e_T^2\le \tau^2 q^m+\tau R,\qquad
 R=13(M_m-q^m+2^{-22}).
\]
The variance bound \(\tau R-\tau^2(r^2-q^m)\) increases
on \([0,1]\) because \(M_m\ge r^2\) by Jensen. Thus one
may use \(V=R-r^2+q^m\) throughout. Applying Cauchy to
\(|e_T-\lambda|\) and using monotonicity in the mean yields
\[
 \mathbb E D_b\le d_b=
 \frac{1-(1-s)^b-bsr+
 \tfrac12 bs\left(r-\lambda+\sqrt{(r-\lambda)^2+V}\right)}
      {1-\lambda}.
\]

## The two bundles and the numerical boundary

Sizes through 29 are treated in the [original calculation](prime_norm_window_bundles.md).
When the largest size \(b\) is 30 through 35, disclose
the extra relative shifts needed to merge the remaining
\(c=56-b\) quartets into a single bundle. This can only
help the selector. Its full padded coverage \(C_c\) has
mean \(1-(1-s)^c\) and variance at most \(M_c-(1-s)^{2c}\)
by the same displacement identity and Hölder.

For the upper bound put \(X=D_b+d_b-\mathbb E D_b-a\)
and \(Y=C_c-a\). The constant added to \(D_b\) before
centering at \(a\) is nonnegative. These variables are
independent before the relative shifts are revealed. Set
\[
 x=d_b-a,\quad y=1-(1-s)^c-a,\quad
 v=bs^2/8+M_c-(1-s)^{2c}.
\]
Using \(\max(X_+^2,Y_+^2)\le
(X^2+Y^2+|(X-Y)(X+Y)|)/2\) and Cauchy, the gross upper
bound is
\[
 t-a^2+\frac{x^2+y^2+v+
   \sqrt{((x-y)^2+v)((x+y)^2+v)}}2 .
\]
The final column adds the original expected trimming
debit \(2^{-17}+7340032/H<2^{-17}+2^{-100}\).

| Bundles | Mean cap | Gross upper | Including trim |
|---:|---:|---:|---:|
| 30 + 26 | .370814140817 | .495153544599 | .495161173993 |
| 31 + 25 | .379178524217 | .495501017827 | .495508647222 |
| 32 + 24 | .387412492992 | .496588284970 | .496595914365 |
| 33 + 23 | .395530077367 | .498087768790 | .498095398184 |
| 34 + 22 | .403545434756 | .499838401144 | .499846030539 |
| 35 + 21 | .411472788765 | .501771323112 | .501778952506 |

This excludes the 22-answer, single-nomination schedule
through size 34 even with free training, inference, testing
and proof. The [later denominator bound](prime_norm_window_bundles.md)
extends the calculation through 40. The bound concerns the
specified disclosures and draw. It gives no runtime
improvement for a successful search.

## Miniature replay

Run `nice -n 15 python3 -B prime_norm_window_private_slots.py`.
The [replay](prime_norm_window_private_slots.py) tested
512 shift triples and 32,768 lists. All six first and
second slot moments agreed exactly, and conditioning on
any single shift left the mean score fixed. The measured
variance was \(41333151/5193220096\). Counting duplicates
changed all 512 full unions, and dropping off-diagonal
displacements changed four slot moments. The packing
inequality held on 1,238 grid cases, with 92 failures
at the excessive price .95. The physical table uses
rational arithmetic, square roots rounded up at 20 decimal
places and final entries rounded up at 12.

The low-priority M4 run used 0.04 user CPU seconds and
17,498,112 bytes maximum RSS. These are exact checks of
the inequalities on small inputs. The parent calculation
independently reviewed the conditional argument and
used its slot price in the larger-group calculation.
