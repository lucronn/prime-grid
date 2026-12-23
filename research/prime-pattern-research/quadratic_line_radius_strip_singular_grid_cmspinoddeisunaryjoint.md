# Intersecting quadratic supports chosen from wheel signs

## Protocol · 2026-12-19

Start from the [exact occupied-position count](quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryoccupied.md).
The two original imaginary forms have identical
support on the physical norms. For each successive
wheel prime \(5,7,11,13\), use the quadratic sign
of the norm on that grid to choose one more
independent support condition containing every
prime. Take all ideal classes. Test the cumulative
intersections \(t=1,\ldots,5\) including the original
Eisenstein condition. A prime-researcher independently
proposed the same sign choice at five, predicted a
joint mean between 47 and 81 on the original 681
grids and supplied two explicit extra forms.

For both the original 681 and the
[extended 7,997 and 603 draw plans](quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryprice.md),
seek finite bounds under Dirichlet GRH for occupied
positions, counting repeated physical addresses.
Use the full grid law and preserve all sieve history,
starts, rank capacities and proof conditions. Predict
a singular exponent \(2^{-t}\) in the weighted series.
Seek an upper below twice the prime lower at five
tests. Check the old mean against the new bounds at
one test. Avoid fitting a cutoff to the result.
Give the original per-grid constants as well as
the new batch prices.

Test the Euler factors for all local sign patterns
through degree eight, changing the correction as
a control. On miniature signed grids with five in
the wheel, compare the two adaptive forms for five
to ideal counts from elementary small labels, include
imprimitive inputs, and require strict thinning on
each branch. Test the additional ideal conditions
on miniatures coprime to all four small primes.
Check all primes, preservation of the ordinary
marks, and a deliberately reversed sign. Reject
any exact discrepancy. Use one small low-priority
arithmetic process at a time.

If the mean ratio is below two, test whether the
first nonempty grid and a uniformly selected joint
position can put more than half the probability
on a prime. Allow more draws than the old tag cap
when no global tag is needed. Use only proven
bounds on within-grid dependence. Charge .002
joint read risk, input errors, distance exceptions,
one proof and replay. Separate the cost of this
sampling plan from the open task of finding a
jointly occupied position and certifying empty
queries.

## A choice made once per grid

Take \(\alpha=\chi_8,\ \beta=\chi_{-3},\ \tau=\chi_{-4}\).
Every physical position \(N\) has
\[
           \alpha(N)=\beta(N)=1,\qquad \tau(N)=-1 .
\]
Let \(P=5\cdot7\cdot11\cdot13=5005\) and write
\(\lambda_p(n)=(n/p)\) for each of these four primes.
Both strides are multiples of \(P\), so for each
\(p\mid P\) the bit \(e_p=[\lambda_p(N)=-1]\)
is available from the original local wheel digits
and is the same at every position. Define
\[
       \gamma_p=\lambda_p\tau^{e_p}\beta^{a_p},
        \qquad a_p\in\{0,1\},\qquad \gamma_p(-1)=-1 .
\]
The last condition fixes \(a_p\) uniquely. This is
an imaginary quadratic character on the units and
\(\gamma_p(N)=1\). Its primitive conductor uses
only primes dividing \(6P\). With \(t\) tests require
positive ideal count \(b_\eta(N)=(1*\eta)(N)>0\)
for \(\eta=\beta\) and the first \(t-1\) of the
\(\gamma_p\) in increasing order of \(p\).

**Every prime passes all five tests.** A prime
on the grid has two ideals above it in every one
of these fields. Each test asks whether an integral
ideal of norm \(N\) exists in **any** ideal class.
Locally, every inert prime must occur to even
exponent. A single principal form can miss a prime
in a different class. Replacing \(\gamma_p\) by
\(\lambda_p\tau^{e_p}\) leaves the intersection
unchanged because \(\beta\) already equals one on
every prime to odd exponent in a surviving norm.
All ordinary odd marks survive as well. Each has
\(N=p_0h^2\) with a rational prime \(p_0\), and
every chosen character must equal one
on that prime. Thus the possible saving concerns
*locating positions* before computing multiplicities.

For clarity the two tests at five are especially
small. The positive counts, each \(b_{\gamma_5}(N)/2\),
are
\[
\begin{array}{c|c|c}
 e_5& \text{discriminant}&\text{equation}\\\hline
 0 & -15& u^2+15v^2=N\\
 1 & -20& u^2+5v^2=2N .
\end{array}
\]
For \(-15\) the Minkowski bound is below three.
Two splits nonprincipally, since
\(x^2+xy+4y^2\) misses two. The generator
\((1+\sqrt{-15})/2\) of norm four is indivisible
by two, so the two primes over two are in the
same class of order two. A nonprincipal ideal of
norm \(N\) would give a principal norm \(2N=2\bmod3\),
impossible since the norm form is \((x-y)^2\bmod3\).
Odd norm forces even \(y\) in this form, giving
the displayed equation. For \(-20\) the bound is
also below three. Two ramifies nonprincipally and
the norm \(N=3\bmod4\) cannot be principal. Multiplying
by the ideal over two is a bijection to principal
ideals of norm \(2N\). Both coordinates are then
odd. In both branches the only units are the signs,
and no coordinate can vanish by the nonsquare
condition and coprimality. The four sign choices
therefore give two ideals per positive pair,
including at nonprimitive inputs.

For example \(511=2\cdot20^2-17^2\) and
\(2263=2\cdot38^2-25^2\) have two old Eisenstein
pairs each. Both fail the test at five in their
respective branches. The toy examples use a wheel
containing only five.

## Series and finite error

Use \(D=2^{111490646},\ K=166490646,\ Q=6DP\).
Each wheel contains every prime of \(P\).
For one branch \(\mathbf e\) put
\[
    E=\langle\alpha,\beta,\lambda_p\tau^{e_p}
                :p\text{ included}\rangle,\quad
    |E|=2^{t+1},\quad \kappa=2^{-t}.
\]
Independence follows from the distinct primes in
the conductors and independence of the first two
characters. On the original reduced class modulo
\(6D\) the branch selects \(\varphi(P)/2^{t-1}\)
classes modulo \(Q\). Every member of \(E\) equals
one on every selected class.

Twist \(a(n)=(1*\alpha)(n)\) times the joint
support indicator and \([(n,M)=1]\) by
\(\xi\bmod Q\). At \(p\nmid6PM\), with \(z=\xi(p)p^{-s}\),
the local series is
\[
 \begin{cases}
 (1-z)^{-2},& \eta(p)=1\text{ for every }\eta\in E,\\
 (1+z^2)/(1-z^2)^2,&\alpha(p)=1\text{ and some sign fails},\\
 (1-z^2)^{-1},&\alpha(p)=-1.
 \end{cases}
\]
In the last two cases exactly half of \(E\) is
negative at \(p\). Hence
\[
 F_\xi(s)=\left(\prod_{\eta\in E}L(s,\xi\eta)\right)^\kappa
                                    G_\xi(s).
\]
The infinite correction in \(G\) uses
\((1+z^2)/(1-z^2)\) in the middle case only.
At wheel primes outside \(6P\), \(G\) deletes the
powered local product using \((1-z)^2\) when all
signs pass and \(1-z^2\) otherwise. All characters
in the product are taken modulo \(Q\).

Use Dirichlet GRH for analytic continuation with
a slit from one to \(\sigma=33/64\). For
\(\xi\in E\) the series all equal \(F_1\) since
nonzero terms have every sign positive. Other twists
are regular. The total singular character weight
per branch on summing the selected classes is
\[
     \frac{\varphi(P)}{2^{t-1}}\,
                  \frac{2^{t+1}}{2D\varphi(P)}=\frac2D .
\]
Apply the [smoothed fourth moment](quadratic_line_radius_strip_singular_grid_cmspinoddeisunarymean.md)
with this \(Q\). At most six conductor primes
can be absent in an imprimitive character, so the
interval-sum bound there holds with 64 in place
of two by inclusion-exclusion. The mean absolute
powered product is bounded by the square root of
the fourth moment by Hölder since \(\kappa|E|=2\).
The infinite correction costs at most \(33^2\),
the finite one at most \(2^{2\omega(M)}\). Even
allowing \(2^{20}\) for all branches and classes,
\(2^{4000+6\omega(M)}Q^{1/3}X^\sigma\) bounds
the total vertical error. For the larger wheel
\(\omega(M)=142543\), and this error divided by
\(X/D\) is below \(2^{-10000000}\).

Put \(\mathcal L=\log X,\ A_{\mathbf e}(s)=(s-1)^\kappa
F_1(s)\) with the branch understood. This is real
and positive on \([\sigma,1]\). With the same
smoothing \(w_\pm\) and \(\epsilon=2^{-400}\) as
in the [one-condition proof](quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryoccupied.md),
the boundary jump, real orientation factor one
half and grid population \(\delta X/(4DqB)\)
give the enclosing means for \(S_t\), the count
of jointly occupied positions on one grid,
\[
 \frac{4qB\sin(\pi\kappa)}{\pi\delta}
  \sum_{\mathbf e}\int_0^{1-\sigma} e^{-\mathcal L r}
   A_{\mathbf e}(1-r)\widehat w_\pm(1-r)\,r^{-\kappa}dr
                       + O_{\le}(2^{-1000}).
\]
Here \(O_{\le}(u)\) has absolute value at most \(u\).

For \(s\in[1-10^{-5},1]\) every nonprincipal
small character in use has period dividing
\(C=24P=120120\) on the units with zero elsewhere.
Its derivative in absolute value is below 180.
Indeed the first period costs at most
\(C^{1-s}(1+\log C)\log C\), and summation by
parts with partial sums starting at \(C\) costs
at most \(C^{1-s}(\log C+2/s)\) afterwards.
The [calculation](quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryjoint.py) below bounds
all 127 nonprincipal values at one above .742.
The regularized principal logarithmic derivative
costs less than 20 including all six Euler deletions.
The wheel and infinite corrections together cost
less than 850 by the original derivative estimates.
Thus \(16384\) bounds the absolute logarithmic
derivative including the transform. On the remaining
slit \(A_{\mathbf e}(s)\le C^2\,33^2\) by periodic
summation, and \(\widehat w_\pm(s)<4\). The factor
\(e^{-10^{-5}\mathcal L}<2^{-3300}\) makes this and
the extended comparison tails negligible even after
the population and branch factors.

Use \(\sin(\pi\kappa)\Gamma(1-\kappa)/\pi=1/\Gamma(\kappa)\).
With \(H_t=\sum_{\mathbf e} A_{\mathbf e}(1)/\delta\)
the result is
\[
 \boxed{\displaystyle
 \frac{7qB H_t}{2\Gamma(\kappa)(\mathcal L+16384)^{1-\kappa}}
        -2^{-256}
  < \mathbb E S_t <
 \frac{7qB H_t}{2\Gamma(\kappa)(\mathcal L-16384)^{1-\kappa}}
        +2^{-256}.}                                             \tag{1}
\]
The normalization uses the same original or
extended wheel on both sides. There is no random
loss from selecting a branch.

## Numerical enclosures

The principal residue is \(\varphi(C)/C\).
For all other small characters group the reduced
residues \(a\bmod C\) by their seven signs
\(\alpha,\beta,\tau,\lambda_5,\lambda_7,\lambda_{11},\lambda_{13}\).
Use the first eight periods of the harmonic sum
and add at \(x=8C+a\)
\[
  \frac1C\left(-\log(1+a/(8C))+\frac C{2x}
                         +\frac{C^2}{12x^2}\right).
\]
The omitted constant is independent of \(a\) and
disappears in every nonprincipal sum. Euler–Maclaurin
bounds the omitted term by \(1/(120\cdot8^4 C)\)
using the alternating remainder for the harmonic
sum, obtainable by integrating the signed remainder
of the expansion of \(1/(1-e^{-v})\). Truncating the
logarithm at degree six costs at most
\(1/(7\cdot8^7 C)\). Round in units of \(2^{-80}\).
The per-class arithmetic error is below 40 such
units. The total including both truncations is
less than \(3\cdot10^{-6}\) per signed sum. A
seven-stage Walsh transform obtains all sums using
integer additions and subtractions.

For each branch take the \(2^t\)-th root of the
product of its values including the residue.
Divide by the four local density factors for
\(p\mid P\). At every other wheel prime the ratio
of the deletion to its density is one except for
split primes with a failed sign, where it is
\((p+1)/(p-1)\). Group the latter by residue modulo
24 and their four signs. The infinite correction
is between one and \(65536/(65536-3)\) since its
logarithm is at most
\(\sum_{j>65536}2/(j^2-1)<3/65536\).
For \(k=16384\), log convexity gives
\(k^\kappa\le\Gamma(k+1+\kappa)/\Gamma(k+1)
\le(k+1)^\kappa\). Thus \(\kappa\prod_{j=1}^k(1+\kappa/j)\)
divided by these powers encloses \(1/\Gamma(\kappa)\).
All positive products and successive square roots
are rounded outwards. Use
\((2K-2)\log2<\mathcal L<2K\log2\) with the
[prior log bounds](quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryoccupied.md).

| Tests | Original per 16,384-wide grid | Original 681 | Extended 7,997 at 1,024 | Extended 603 at 16,384 |
|---:|---:|---:|---:|---:|
| 1 | 5.243819–5.244643 | 3,571.040–3,571.602 | 2,620.926–2,621.338 | 3,162.023–3,162.520 |
| 2 | .087704–.087721 | 59.726–59.738 | 47.991–48.001 | 57.899–57.911 |
| 3 | .011038–.011041 | 7.517–7.519 | 6.321–6.323 | 7.626–7.628 |
| 4 | .003885–.003887 | 2.645–2.647 | 2.275–2.277 | 2.745–2.747 |
| 5 | .002299–.002301 | 1.566–1.567 | **1.362720–1.362990** | 1.644–1.645 |

These are bounds on means, including every
physical occurrence of repeated norms. The
one-test row encloses the tighter earlier result.
The two-test row confirms the independent estimate
47–81 for 681 draws. At five tests the per-grid
uppers used for sampling on the extended wheel are
.000170438 and .002727002, respectively. Both are
less than twice their lower prime means. Evaluating
the five supports separately would still require
processing the individual lists.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryjoint.py
~~~

All 1,116 local coefficients matched. Omitting the
correction broke 228. At \(M=5\) the two miniature
shapes \((k,d,s)=(6,3,2),(7,4,3)\) gave 4,478
selected positions, 226 with nonprimitive real
coordinates. Both adaptive representation formulas
held, with 496 and 264 positions removed from the
old support on the respective branches. Reversing
the sign lost every one of the 1,445 primes.

Among the 3,249 positions coprime to all of \(P\)
the five successive intersections kept 2,051,
1,703, 1,587, 1,555 and 1,549. All 1,549 ordinary
marks remained. Their final equality on these small
inputs gives no general converse. This last check
chooses signs per position where a miniature stride
lacks a production wheel factor. The production
strides fix all four signs. One low-priority run
used .33 M4 CPU seconds, .35 wall and 30,195,712
bytes peak RSS.
