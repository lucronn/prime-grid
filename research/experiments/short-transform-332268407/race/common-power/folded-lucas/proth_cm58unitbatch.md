# Which unitary divisor terms can a polynomial move cancel?

For the [25-bit sieve](proth_cm58band25.md), take any subset
\(I\) of its 13,332,059 surviving indices. Put
\[
  u=166\,096\,403,\qquad s_i=3073+6i,\qquad Z_i=2^u s_i,\qquad
  n_i=1+58 Z_i^2,\qquad 0\le i<2^{26}.
\]
A term at \(i\) is a positive triple \((d,e,Z_i)\) with
\(de=n_i,\ \gcd(d,e)=1,\ d<e\). The [reflected word count](proth_cm58unitchain.md)
gives the simultaneous identity
\[
 \#\{i\in I:n_i\text{ prime}\}\equiv |I|+
       \#\{(d,e,Z_i):i\in I,\ d>1\}\pmod2 .
\]
One possible way to evaluate the second count is to pair terms
using transformations of the determinant equation.

For polynomial moves of degree at most two with coefficient
bound \(2^{25}\) as specified below, **only 1,035 of the
166,096,410 possible values of \(\lfloor\log_2 d\rfloor\)**
can support a move between distinct nontrivial terms.
Every term outside those windows can reach only itself or a
trivial term, and no trivial term can reach a nontrivial one.
This applies even when choosing a new polynomial for each step.
A reversible walk or matching with such moves therefore leaves
every outside term isolated. The windows describe sizes. They do
not assume a uniform distribution of divisors across those sizes.

There is also a counting consequence. If just one maximal prime
power of a label lies between \(2^{167}\) and \(2^{2\,965\,800}\),
at least half of that label's unordered unitary pairs are isolated.
[Integer replay](proth_cm58unitbatch.py)

## Allowed moves

Apply a triple of polynomials \(P,Q,R\in\mathbb Z[X,Y,Z]\)
of total degree at most \(t\). The sum of absolute coefficients
of each polynomial is at most \(H\), and the positive integer
denominator \(m\) satisfies \(m\le H\). Evaluate
\[
        (d',e',Z')=(P,Q,R)(d,e,Z)/m
\]
and permit exchanging the first two coordinates. Require the
result to be a valid term on the screened list. No condition is
imposed on the polynomials at other inputs. The labels and
the choice of terms can influence the coefficients. This includes
many-to-one steps, even ones that are not global isometries.
A pairing requires a permitted step in each direction.

This surface \(XY-58Z^2=1\) has rational lines. For example
\((X,Y,Z)\mapsto(X,Y+116aZ+58a^2X,Z+aX)\) preserves it.
The [ternary isometry bound](proth_diffusion_fareyhyperboloid.md)
concerns a different surface. The [aggregate slope method](proth_diffusion_fareyaggregate.md)
groups by residue data, and the [hashed progression sum](proth_diffusion_fareyhash.md)
counts a supplied divisor's contributions across labels. The
question here is whether terms from different divisors can be
matched directly across the finite pool.

## A single valid jump forces two identities

Use \(M=402\,656\,251\) and let \(c\) be the bit length of
\[
             \max(60H^2\,59^{2t},\,2MH\,59^t).
\]
Write \(T=\log_2 Z\) and assume \(T>c+12t\).
Consider the following exceptional windows for the source term
\[
 \left|q\log_2 d-rT\right|\le c,\qquad
 1\le q\le4t,\qquad 0\le r\le q,\qquad (q,r)=1.                \tag{1}
\]
Outside the windows substitute \(Y=(1+58Z^2)/X\) formally in
the two polynomials
\[
             P Q-m^2-58R^2,\qquad s_iR-ms_jZ,
\]
where the target is at label \(j\). Both vanish at \(X=d,Z=Z_i\).
The resulting Laurent polynomials have coefficient mass less
than \(2^c\), since each occurrence of \(Y\) costs at most a
factor 59. Their monomials \(X^aZ^b\) have
\(-2t\le a\le2t,\ 0\le b\le4t\).

Any two distinct monomials evaluated at this source differ in
magnitude by a factor greater than \(2^c\). Indeed, when their
\(X\) exponents agree this follows from \(T>c\). Otherwise
order them by \(X\) exponent. The log ratio is
\(q\log_2 d-rT\) with \(1\le q\le4t\). For \(r<0\) it exceeds
\(c\). For \(r>q\) use \(d<8Z\), giving a value below
\(3q-T<-c\). The remaining cases follow from (1), reducing
the fraction first. A nonzero Laurent polynomial with the given
coefficient bound thus has a leading evaluated monomial larger
than the absolute sum of every other term. Both polynomials
must vanish identically after substitution.

## Classifying the identities

Put \(\lambda=s_j/s_i>0\). The Laurent identities give
\[
    R/m=\lambda Z,\qquad (P/m)(Q/m)=1+58\lambda^2 Z^2.
\]
The right side is irreducible in
\(\mathbb Q[X,X^{-1},Z]\). Its units are \(aX^k\) for
\(a\in\mathbb Q^\times\), so up to exchange,
\[
             P/m=aX^k,\qquad Q/m=a^{-1}X^{-k}(1+58\lambda^2Z^2).
\]
The coefficient of \(X^{-l}\) for \(l>0\) in any substituted
polynomial is divisible by \((1+58Z^2)^l\). This forces \(k\ge0\)
from \(P\) and \(k\le1\) from \(Q\). If \(k=1\), then \(\lambda=1\).

The numerator and denominator of \(a\) in lowest terms have
magnitude at most \(H\). Indeed the coefficient of \(X^k Z^0\)
in the substituted \(P\) uses only the constant part 1 of
each power of \(1+58Z^2\). For \(k=0\) a target factor is a
positive integer at most \(H\). For \(k=1\) the numerator and
denominator of \(a\) must divide \(e\) and \(d\), respectively.
Thus when \(H\le2^{25}\), the first case gives a trivial target,
and the second gives the same unordered pair on the same label.

The trivial source \(d=1\) needs a separate check. Set
\(X=1,\ Y=1+58Z^2\) in the same two polynomials. The bound
\(T>c\) forces identities in \(Z\) alone by the same argument.
Irreducibility forces a constant factor, again at most \(H\),
so the target is trivial. The same proof for a larger coefficient
bound exposes factors supported on the corresponding numerator
and denominator. The isolation statement uses the screened bound.

## Windows over every actual multiplier

For \(H=2^{25}\) we have \(u+11<T<u+29\). For each reduced
\(r/q\) in (1) enclose \(\lfloor\log_2 d\rfloor\) by the integer
interval
\[
 \left[\left\lfloor\frac{r(u+11)-c}{q}\right\rfloor,\ 
       \left\lfloor\frac{r(u+29)+c}{q}\right\rfloor\right]
            \cap[25,u+31].
\]
The replay verifies disjointness and sums lengths inclusively.

| Degree \(t\) | \(c\) | Windows | Covered bins |
|---:|---:|---:|---:|
| 1 | 68 | 7 | 411 |
| 2 | 80 | 23 | 1,035 |
| 4 | 103 | 81 | 2,816 |
| 8 | 151 | 325 | 9,214 |
| 16 | 245 | 1,261 | 31,799 |
| 32 | 433 | 5,023 | 117,895 |

For degree two the first two intervals are 25–80 and
20,762,041–20,762,064. Between them every nontrivial term
is fixed under the reversible moves.

## Counting isolated terms on one label

Let \(t=2\) and consider all subsets of the maximal prime-power
blocks of \(n_i\). A subset product has logarithm \(x\) and its
smaller factor has logarithm \(\min(x,L-x)\), where
\(L=\log_2 n_i=2T+\delta,\ 5<\delta<6\).
If (1) holds, \(x\) belongs to a window
\[
                     [\rho T-80,\rho T+86)
\]
for a reduced rational \(\rho\in[0,2]\) of denominator at most
eight, allowing both orientations. Distinct such rationals
are at least \(1/56\) apart. The gaps between windows are at
least \(T/56-166>2\,965\,800\).

Choose \(k\) maximal prime-power blocks, each at least \(2^{167}\)
and with combined product at most \(2^{2\,965\,800}\).
Fix the selection on all other blocks. The \(2^k\) possible
subset logarithms can meet only one window. Two nested distinct
subsets differ in logarithm by at least 167, so those inside
the window form an antichain. Sperner's theorem bounds their
number by \(\binom{k}{\lfloor k/2\rfloor}\). Complementation
preserves (1), hence the fraction of all unordered unitary
pairs forced to be isolated is at least
\[
                  1-2^{-k}\binom{k}{\lfloor k/2\rfloor}.
\]
This is \(1/2\) for one block, and \(93/128\) for eight.

### A reference incidence calculation

Take the [shared uniform-unit comparison](proth_diffusion_fareybudget.md)
independently at each split prime
\(2^{167}<p\le2^{2\,965\,800}\), lifting the common multiplier
uniformly modulo \(p^2\). For one label the two simple roots
leave \(2(p-1)\) out of \(p(p-1)\) multipliers with \(p\)
occurring exactly once. The probability of no such prime is at
most \(\exp(-\sum 2/p)\). This is a model of strikes in that
band. The actual prime factors at the fixed exponent are unknown.

Using \(a=167\log 2,\ b=2\,965\,800\log 2\), partial summation
of the [split-prime estimate](proth_diffusion_fareybalance.md)
\(\left|2\sum_{p\le z,\ {\rm split}}\log p-z\right|
  \le0.7z/\log z\) with decreasing weight \(1/(z\log z)\) gives
\[
    \sum 2/p\ \ge (1-0.7/a)\log(b/a)-1.4/a^2>9.72538 .
\]
The last subtraction accounts for the upper endpoint of the
error interval at the lower limit of summation. The expected
number of labels lacking a hit in this comparison is below 797
out of 13,332,059. This uses linearity of expectation across
labels. The combinatorial isolation bound applies whenever the
specified block is present.

## Independent checks and scope

Use a reduced exponent \(u=751\) with an actual pool multiplier
\(s=29^4=707281\). Put \(x=29\cdot2^{167}\), so
\(n=1+x^9\). Every integer from 2 through 4096 was tested as
a divisor, with no hit. The unitary divisors
\(d_1=x+1,\ d_2=x^2-x+1\) both fall outside (1) for
\(H=4096,\ t=2\). The replay checks the inequalities by
integer comparisons. For coefficient mass and denominator
through three, all quadratic coordinate values were enumerated.
Each of these two sources had 1,561 distinct values, and the
only valid output triples over the whole multiplier range were
the same pair and the trivial one. The trivial source had 377
values and only its own output.

At degree six, \(d_1\) moves inside the exceptional windows.
A nontrivial jump actually occurs. The outputs
\[
       (d_1-1)^3+1,\qquad
       (d_1-1)^6-(d_1-1)^3+1,\qquad Z
\]
give a different unitary pair on that label. The coefficient
mass stays below 4096. The replay also enumerated all subsets
in 40 short-window antichain examples.

The result limits pairwise cancellation by these polynomial
steps. A summation that uses a global identity, division by
variable polynomials, or intermediate states outside the
incidence set requires separate analysis. No discovery speedup
was measured. The single-thread nice-19 M4 replay used 0.018541
CPU seconds, 0.16 elapsed and 29,442,048 peak resident bytes.
Exploratory checks were additional. GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_cm58unitbatch.py
~~~
