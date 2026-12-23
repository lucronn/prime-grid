# What additive sums of the six power characters can detect

I tried the first 64 terms of a Jacobi sum with a known value at
primes. Ranking by the partial sum put a prime ahead of a composite
in **45.29%** of pairs on one reduced panel and **52.67%** on a
second panel, counting ties by halves. The direction reversed.

There is an exact limit on the complete sums for **squarefree**
[grid labels](grid_parallel_pelldiskmiddenserectangle.md). With k
arguments adding to one, all nonconstant character sums agree with
the prime predictions up to **one common sign**. That sign is positive
whenever k is odd or the number of prime divisors is odd. Every
difference between counts of two of the \(6^k\) unit patterns then
agrees exactly with the prime prediction.

At \(1,729=7\cdot13\cdot19\), all 2,765 nonconstant entries tested
with two, three and four arguments matched the prime predictions.
The two-argument histogram has 22 fewer occurrences of **every**
unit pattern than the prime formula. The discrepancy is the total
number of pairs of units.

[Replay](grid_parallel_pelldiskmiddenserectadd.py) ·
[Multiplicative character constraints](grid_parallel_pelldiskmiddenserectsymbol.md) ·
[Two-argument Mersenne calculation](grid_census_jacobisum.md)

## A short deterministic sample

The quadratic term
\[
 B(n)=\sum_{x\bmod n}\left(\frac{x(1-x)}n\right)
\]
equals \(-1\) at grid primes and \((-1)^{\omega(n)}\) on squarefree
labels, since \(n=1\bmod4\). I scored each position by summing only
\(x=2,\ldots,65\), with lower scores first. For
\(n=1+2^a3^b\) the replay used \(a=6,10,\ldots,322\) and the two
disjoint rows of b values below, stepping by four. It required coprime
exponents, exactly one divisible by three and survival through 4,096.
All 1,210 labels were classified by the deterministic base-five
criterion and cross-checked with FLINT's probable-prime test.

| b range | Primes | Composites | Twice the wins / twice the pairs |
|---|---:|---:|---:|
| 5 to 161 | 41 | 540 | 20,053 / 44,280 |
| 165 to 321 | 25 | 604 | 15,906 / 30,200 |

This comparison concerns that specific prefix. The exact results
below concern complete sums and fresh uniform samples.

## The prime prediction at every arity

Write \(n=1+3t^2\), where t is a positive multiple of six, and
\(\delta=\sqrt{-3}\), \(\pi=1+t\delta\),
\(\omega=(-1+\delta)/2\). Assume n is squarefree. Each prime q
dividing n is one modulo six. Choose the prime above q where
\(\delta=3t\bmod q\), and define \(\chi_q(x)\) as the cube root
of unity reducing to \(x^{(q-1)/3}\) for units. Let \(\eta_q\)
be the quadratic character and put
\[
 \rho_q=\chi_q^2\eta_q,\qquad \rho=\prod_{q\mid n}\rho_q .
\]
Thus \(\rho_q^2=\chi_q,\ \rho_q^3=\eta_q\).
Extend every character by zero on nonunits, including \(\rho^0\).

Take \(k\ge2\), exponents \(a_i\in\{0,\ldots,5\}\) with at least
one nonzero, and \(s=\sum a_i\bmod6\). To compute a prediction use
formal quantities \(A^3=-\pi n,\ C^2=n\) and the list
\[
 (G_0,\ldots,G_5)=
 \left(-1,-\pi C/A,A,C,n/A,-AC/\pi\right).
\]
Define
\[
 P(a)=\begin{cases}
   \prod_i G_{a_i}/G_s &s\ne0,\\
   -\prod_i G_{a_i}/n &s=0 .
 \end{cases}
\]
The remaining exponents of A and C are multiples of three and two,
respectively, since their exponents in \(G_j\) are \(-j\bmod3\)
and \(j\bmod2\). Thus no choice of radicals enters the prediction.

For r distinct prime divisors,
\[
 \boxed{
 \sum_{\substack{x_1+\cdots+x_k=1\bmod n}}
 \prod_i \rho^{a_i}(x_i)
    =(-1)^{(r-1)(k-1)}P(a).}
\]
Unit coefficients and a unit right side in the linear equation
are allowed by scaling each variable, with the corresponding
character factors on the right.

The all-zero exponent vector has a different value
\[
 U_k(n)=\prod_{q\mid n}\frac{(q-1)^k-(-1)^k}{q}
\]
by additive orthogonality. When the boxed sign is positive, Fourier
inversion therefore shifts all unit-pattern counts by exactly
\[
 \frac{U_k(n)-((n-1)^k-(-1)^k)/n}{6^k}
\]
relative to the prime prediction. For \(n=1,729,\ k=2\) the unit
totals are 935 versus 1,727.

## Derivation

For a prime divisor q take the generator \(\pi_q\) of the chosen
prime ideal normalized to one modulo two and modulo \(1-\omega\).
The units realize the six possible pairs of unit residues exactly
once. The [normalization](grid_parallel_pelldiskmiddenserecteta.md#why-the-coefficient-is-exact)
and \(\pi=1+t\delta\) give \(\prod_q\pi_q=\pi\).
Then
\[
 J_q(2,3)=\sum_x\chi_q(x)\eta_q(1-x)=-\pi_q.
\]
Indeed the Jacobi sum has norm q. Modulo the chosen prime it vanishes
by expanding \(x^{(q-1)/3}(1-x)^{(q-1)/2}\), of degree below \(q-1\).
Modulo two the signs disappear, leaving the cubic sum missing x equal
to one. Modulo \(1-\omega\) the cubic values at units become one,
leaving the quadratic sum missing x equal to zero. Both give minus one.
Also \(J_q(2,2)=\chi_q(4)^{-1}J_q(2,3)\), by counting the preimages
of \(z=4x(1-x)\).

Let \(g_j\) be the Gauss sum of \(\rho_q^j\) for the standard
additive character modulo q. Additive orthogonality gives the
same displayed formula as P with the local \(g_j,q\). When the total
exponent is nonzero, the denominator is \(g_s\). When it is zero,
the sum over nonzero additive frequencies gives the factor \(-1/q\).
The zero frequency vanishes because some exponent is nonzero.
Writing \(A_q=g_2,\ C_q=g_3\), the two Jacobi identities and
\(g_jg_{6-j}=\rho_q^j(-1)q\) for \(j\ne0\) give
\[
 (g_0,\ldots,g_5)=
 \left(-1,-\pi_q C_q/A_q,A_q,C_q,q/A_q,-A_qC_q/\pi_q\right),
 \quad A_q^3=-\chi_q(4)^{-1}\pi_q q,\quad C_q^2=\eta_q(-1)q .
\]
Now multiply across q. The aggregate quadratic sign at minus one
is positive, and \(\prod_q\chi_q(4)=1\) by cubic reciprocity at two
on the primary associate \(-\pi\), since \(6\mid t\).
Putting \(\sigma=(-1)^{r-1}\), take \(A=\sigma\prod_q A_q\)
and \(C=\sigma\prod_q C_q\). These satisfy the formal power
relations, and \(\prod_q g_j=\sigma G_j\) for all six indices.
The Chinese remainder theorem gives the boxed sign in both cases.

## How much can uniform sampling show?

Draw a uniform tuple with sum one and read the k symbol values,
including a flag for every nonunit. Compare with keeping those exact
flags and replacing the symbols at units with independent uniform
sixth roots. For squarefree n, total variation distance is at most
\[
 \frac12(1+\sqrt6)^k n^{-(k-1)/2}
       < 2^{-166096403}
\]
on the full grid. The first expression is largest at \(k=2\)
there, and \(n>2^{332192812}\).

To see this, fix a set Z of nonunit coordinates. For each such
coordinate expand its indicator as \(1-\rho^0(x)\). In a nonconstant
Fourier entry on the other coordinates, any term with one free
coordinate vanishes. The equation determines that coordinate, leaving
an independent nontrivial character sum. The remaining term is the
boxed answer times \((-1)^{|Z|}\), putting exponent zero in the
vacated positions. Its absolute value is at most \(n^{(k-1)/2}\)
by the Gauss sum magnitudes. The constant term agrees exactly with
the comparison distribution for this Z.

Divide by the \(n^{k-1}\) tuples. Parseval and Cauchy–Schwarz bound
the sum of absolute differences in this block by
\(6^{(k-|Z|)/2} n^{-(k-1)/2}\). Summing over Z and halving proves
the estimate. For fresh independent draws it adds over the number
of samples, even if the next arity and unit scalings depend on the
previous answers. This measures only the symbol values beyond the
nonunit flags. The sample addresses are hidden in this comparison.

## Direct histogram checks

The replay counts pairs by their sum, appends a single coordinate
for triples and combines two pair tables for quadruples. It uses
integer Fourier transforms in the basis \(1,\delta\), including
zero flags. Each arity tests \(7^k-2^k\) nonconstant entries.

| Label | Matches at k=2 | Matches at k=3 | Matches at k=4 | Measured TV at k=2 |
|---|---:|---:|---:|---:|
| 109 | 45 | 335 | 2,385 | 0.132773 |
| 433 | 45 | 335 | 2,385 | 0.061137 |
| 973 | 0 | 335 | 0 | 0.039540 |
| 1,729 | 45 | 335 | 2,385 | 0.029192 |
| 15,553 | 0 | | | 0.009418 |

The full table checked 11,105 entries. The small labels have
\(t=6,12,18,24,72\) and include a proper three-prime product.
Square factors change the local characters and lie outside the
closed formula.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmiddenserectadd.py
~~~
