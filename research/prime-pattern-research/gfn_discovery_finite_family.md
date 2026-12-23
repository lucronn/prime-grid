# Actual prime fractions on finite projective families

## Protocol before the finite checks · December 21, 2026

The [nonlinear bound](gfn_discovery_family_nonlinear.md)
addresses complete periods. Can a nonuniform collection
of finite lines have a very different prime fraction?
Use the existing [wide physical family](structure.md#wide-interval-deep-sieve-bound)
as one benchmark. The wide interval contains \(2^{81118}\)
positions. The short production grids have much smaller
free coordinates.

Within each component use arbitrary integral pairs U,V and
a finite interval of consecutive integers t. Require
\(\det(U,V)\ne0\) and \(10^{99999999}\le\Phi_m(U+tV)
\le2^{340000000}\) throughout the interval. Allow
\(3\le m\le10000\), \(d=\varphi(m)\le4096\). Keep the
primitive outputs surviving trial division through
\(B=2^{84}\). Allow arbitrary mixtures of the components,
including nonlinear dependence of U,V and the interval
on earlier parameters or observed data. Within a component
first use the uniform distribution on surviving positions.
Also consider a conditional position distribution up to
six times uniform and uniform sampling of distinct dyadic
cyclotomic candidate values.

The primary prediction is an **actual prime fraction below
1/150** at length at least \(2^{81118}\). Reject the
50%-in-a-year route within the model if the cap times the
number of allowed paid choices is below .5, even granting
free screening. Give sensitivity bounds at length exponents
20,000, 1,000,000 and 80,000,000. Charge the 26.11-day
provisional test and independent replay separately. Estimate
the supply of distinct eligible-size inputs and the work of
a literal trial-prime screen. Use no prime-density conjecture.

Use the additive large sieve at exponent
\(\lfloor\log_2(\text{length lower bound})/2\rfloor-20\).
Reserve 35 bands of 84 bits for the common sieve. Bound
the remaining denominator by a power series from equal
log-width bands and the explicit progression theta bound.
Check the analytic rounding by rational arithmetic and by
direct series recurrence at the first two lengths.

For miniature controls use all indices from 3 through 24,
then 25 through 48, the first 12 positive primes, signed
and singular reductions of integral lines and direct trial
division on the small bounded outputs where affordable.
Check polynomial roots, local exceptions, incomplete-period
counts, denominator weights, squarefree products, the
prime-count inequality and the distinct-value claim. Keep
one short interval as a counterexample to extrapolation.
Require every arithmetic assertion to pass. These are exact
checks with no training, fitted ranks or holdout selection.
Use one low-priority offline thread and no target powers.

### Follow-up after the first bound

The original calculation passed at 0.006616982615. Independent
review confirmed the sharper small-modulus theta constant
1/840 in the same theorem. Before testing it, retain the
positive excess over the coefficients \(1/j\) rather than
dropping it. Use the first 83 bands for a lower bound on
the total excess and its first moment to limit the truncation
loss. Test whether the 81,118-bit cap falls below .00465
and whether 12 attempts with up to 12-fold conditional bias
still fall short of 50%. Keep the first result and the
other three lengths. No additional prime samples.

### Follow-up on the prefix reserve

An independent reviewer suggested averaging the bit charge
of the prefix after the 12-job check. Retain the first-moment
argument for the later bands, prove that the expected prefix
charge is below nine bands and test the stronger criterion
of **13 attempts** at twelvefold conditional bias below .5.
This gives a full 365.25 days for the primaries even with a
free independent replay. Use all four previous lengths and
increase the allowance for earlier withdrawals to \(2^{20}\)
values to cover the longest trial count. This follow-up is
analytic, with no new data or prime labels.

## Result

The actual prime fraction in the \(2^{81118}\) case is at
most **0.004320719335**. The first bound was 0.006616982615.
Even thirteen draws at up to twelve times uniform conditional
probability per position have success probability at most
**0.4994934243**. Uniform draws require at least 161 primary
tests to reach 50% under this bound. At 26.11 days per test
and one independent replay, that is at least **11.580616
T4-years**. These are lower bounds on effort, with no
assumption of independent divisibility events or prime labels.
The proof applies uniformly over the coefficients and
interval. The short production grids with 40- or 159-bit
base parameters lie outside the length and degree conditions.

## Divisibility on a finite line

Write \(N\ge2^\ell\) for the number of consecutive t values,
\(h=340000000\), \(F=\Phi_m\) in homogeneous form,
\(D=\det(U,V)\), and \(w=\operatorname{lcm}(2,m)\).
Here \(d=\varphi(w)\le w/2\). Use \(\ell\) from the four
lengths in the protocol. The determinant of any two adjacent
output pairs is D and their difference is V. The earlier
[height inequality](gfn_discovery_family_gap.md#degree-and-height)
therefore gives
\[
 0<|D|\le(8/3)2^{2h/d},\qquad
 0<F(V)\le2^{h+2d}.
\]
These two bounds require only the two raw outputs. They
hold before testing coordinate primitivity.

Let \(\nu(q)\) count t modulo q where \(F(U+tV)\)
vanishes. If a prime up to B divides every value, this
component is empty after screening. If a prime divides
all four coefficients it is empty after primitivity.
Exclude those cases. For any fixed divisor in \(B<q\le z\)
in the sieve below the prime count is zero, since all
values exceed z. Otherwise the following rules apply.

* For \(q\nmid mD\), the line covers each direction once
  except \([V]\). Nonzero roots of F in projective space
  are elements of order m, never the direction at infinity.
  Thus \(\nu(q)=d\,{\bf1}_{q\equiv1\bmod w}
  -{\bf1}_{q\mid F(V)}\).
* At \(q\mid D\) the nonzero outputs point in one direction.
  If this direction is a root there is a fixed divisor.
  Otherwise only the origin can strike, at most once.
* At \(q\mid m,\ q\nmid D\), remove all q factors from m
  to get \(m'\). In characteristic q the cyclotomic
  polynomial is \(\Phi_{m'}^{\varphi(m/m')}\), by reducing
  the quotient defining the extra prime-power factor.
  Hence there is at most one root for \(m'\le2\).
  Otherwise roots require \(m'\mid q-1\) and there are
  at most \((q-1)/2\) since \(q-1\) is even. In all cases
  \(\nu(q)/q\le1/2\).

## The size of the screened population

Let \(P=\prod_{q\le B}(1-\nu(q)/q)\). We first verify
\[
 \lambda=\sum_{q\le B}\nu(q)/q\le-\log P<18,\qquad
 P>2^{-26}.
\]
All logarithms without subscripts are natural. A factor
of 32 in \(1/P\) covers the at most five prime divisors
of m. A further factor of 180 covers every factor with
only one lost residue. To see the latter bound, compare
the product of \((1-1/q)^{-1}\) through B to the Euler
product at \(1+1/60\), itself at most 61 by the integral
test. The difference of the logs is at most
\(\sum_{q\le B}\log q/(60(q-1))\). From the multiples in
\(B!\) and \(\theta(B)\le B\log4\) one has
\(\sum_{q\le B}\log q/q\le\log B+\log4\). The theta
bound follows by bounding each dyadic band by the log of
its central binomial coefficient. The remaining sum is
at most \(2\sum_{n\ge2}\log n/n^2\le1+3\log(2)/2\)
by integration from two. The resulting product is below
180.

For the other primes \(q=1+jw\), use the upper root
count d. Through \(256w\), the log loss is at most
\(\sum_{j=1}^{256}1/(2j-1)\le1+\log(511)/2\).
Above that point use
[Brun–Titchmarsh](https://doi.org/10.1112/S0025579300004708)
in the form \(\pi(t;w,1)\le2t/(d\log(t/w))\).
The sum of \(d/q\) there through B is at most
\[
 2\log\frac{\log(B/w)}{\log256}+\frac2{\log(B/w)}
 \ \le\ 2\log(84/8)+\frac2{69\log2}
\]
by partial summation, since \(w<2^{15}\). Multiplying
this last bound by \(512/511\) covers the log loss in
that part. Both parts together cost less than 9 in the
log, proving the stated bounds on P and \(\lambda\).

Use inclusion–exclusion through orders 158 and 159. For
an intersection involving j primes the number of residue
classes is the product of their root counts. On N consecutive
integers each class count differs from its mean by at most
one. Since \(\sum_{q\le B}\nu(q)\le 2^{96}\), the actual
survivor fraction before primitivity differs from P by
at most
\[
 159\,2^{96\cdot159-\ell}+\frac{18^{159}}{159!}.
\]
Here the second term is the gap between the two independent
Bonferroni truncations of the product. A common coordinate
divisor above B must divide D, removing at most \(1/q+1/N\)
of the positions for each such q. The extra loss is at most
\((h+2)(1/B+1/N)/84\). For \(\ell\ge20000\) both errors
together are less than \(10^{-9}P\).

Thus at least \((1-10^{-9})NP>N/2^{27}\) positions
survive the two requirements. The polynomial has degree
d with leading coefficient \(F(V)>0\), so each value
has at most d preimages. There are at least \(N/2^{39}\)
distinct surviving values. This establishes ample input
supply whenever a qualifying line exists. The count is
an input count, with no lower bound on the number of primes.

## A denominator for the actual prime count

Put \(Z=\lfloor\ell/2\rfloor-20\), \(z=2^Z\) and
\[
 G(z)=\sum_{\substack{a\le z\\ a\ {\rm squarefree}}}
        \prod_{q\mid a}\frac{\nu(q)}{q-\nu(q)} .
\]
The number of prime positions is at most \((N+z^2)/G(z)\).
Indeed for each q the centered function
\((\nu(q)-q{\bf1}_{q\mid F(U+tV)})/(q-\nu(q))\)
has both mean square and value on the prime set equal to
\(\nu(q)/(q-\nu(q))\). For a squarefree a, multiply
these functions over its prime factors. Its Fourier
support consists only of primitive fractions of denominator
a by the Chinese remainder theorem and the zero means.
By Cauchy–Schwarz and Parseval the sum of squared exponential
sums of the prime set on those fractions is at least the
square of its size times the corresponding term of G.
Include frequency zero for \(a=1\). Distinct fractions
have separation at least \(z^{-2}\). The
[additive large sieve](https://doi.org/10.1112/S0025579300004708)
gives the asserted bound.

First use the part of a supported through B. Without
truncation its total weight is \(1/P\). After normalization,
each prime is included independently with probability
\(\nu(q)/q\) in this **auxiliary weight distribution**.
The probability of 36 or more selected primes is bounded
by
\[
 \delta=\frac{18^{18}\,18!}{36!}
\]
using the 18th falling factorial moment of their number.
The remaining weight is at least \((1-\delta)/P\)
and its products cost at most \(35\cdot84\) bits each.

### Later primes grouped by bit length

Let \(J=\lfloor Z/84\rfloor-35\). For \(2\le j\le J\)
take band \(B^{j-1}<q\le B^j\) and charge \(84j\)
bits per selected prime. Use the explicit bound
\[
 |\theta(x;m,1)-x/d|<\frac{x}{160\log x}
\]
for these endpoints and the whole intervening interval,
using \(3\le m\le10000,\ x\ge8\cdot10^9\).
[Bennett, Martin, O'Bryant and Rechnitzer, Theorem 1.2](https://arxiv.org/pdf/1802.00085#page=5)

For \(s=(j-1)\log B,\ t=j\log B\), partial summation
against \(1/(x\log x)\) gives
\[
 \left|\sum_{\substack{e^s<q\le e^t\\q\equiv1\bmod m}}
 \frac dq-\log(t/s)\right|
 \le\frac d{160}\left(\frac1s-\frac1t+
                  \frac3{2s^2}+\frac1{2t^2}\right)
 <\frac{.47}{j(j-1)} .
\]
The endpoints cost \(s^{-2}+t^{-2}\) inside the parentheses.
For the final inequality use
\(d(1/\log B+3.5/\log^2 B)/160<.47\).
The split primes here are odd and therefore are also
1 modulo w.

The sum of \(\nu(q)/q\) can lose at most
\[
 \frac{d\log_2|D|+\log_2 F(V)}{84B}
 \le\frac{3h+5d}{84B}
\]
from the nominal split root sum, even charging the entire
exceptional support in each band. Selecting fewer than
\(2^{21}\) primes excludes at most a further \(2^{21}d/B\)
from the choices at the next step. Both losses together
are less than \(\epsilon=10^{-14}\).

Use \(\log(j/(j-1))\ge2/(2j-1)\). Each successive
choice in the band therefore has available weight at least
\[
 L_j=\frac2{2j-1}-\frac{.47}{j(j-1)}-\epsilon>0 .
\]
Here the true weights \(\nu(q)/(q-\nu(q))\) dominate the
fractions used above. The total weight of r-element subsets
of the band is at least \(L_j^r/r!\), by ordered choices
without repetitions. Only \(r\le J<2^{21}\) is needed.
Thus the part supported above B contributes at least
the sum through degree J of the series
\[
 F_*(X)=\exp\left(\sum_{j=2}^J L_j X^j\right).
\]
Every product admitted by the bit charges and the prefix
reserve is at most z.

### A closed bound for all four lengths

Multiply \(F_*\) by
\[
 A(X)=\exp\left(X+\sum_{j=2}^J(1/j-L_j)_+X^j\right).
\]
The product dominates \((1-X)^{-1}\) coefficient by
coefficient through degree J. Moreover \(A(1)<e^{1.086}\).
Indeed \(2/(2j-1)-1/j\) equals
\(((j-1)/(2j-1))/(j(j-1))\). The numerator in this
expression exceeds .47 from j=9 onward, so it suffices
to sum the deficits for j=2 through 8 and charge
\(2^{21}\epsilon\) in total. All coefficients are
nonnegative. Summing through J yields
\[
 G(z)\ \ge\ \frac{1-\delta}{P}(J+1)e^{-1.086}.
\]
After division by the lower bound on actual survivors,
the prime fraction is at most
\[
 \frac{(1+2^{-40})e^{1.086}}
      {(1-\delta)(1-10^{-9})(J+1)}.
\]
The unknown P cancels between the two finite estimates.

## Sharper progression and moment bounds

For \(3\le m\le10000\) the published constant in the theta
estimate is \(1/840\) at every \(x\ge8\cdot10^9\). Keep the
same proof with .09 replacing .47, since
\(4096(1/\log B+3.5/\log^2 B)/840<.09\).
[Bennett, Martin, O'Bryant and Rechnitzer, Theorem 1.2 and (1.10)–(1.12)](https://arxiv.org/pdf/1802.00085#page=5)

For now keep the 35-band reserve. Use the new \(L_j\) in
\(F_*\) and put
\[
 b_j=L_j-1/j
     =\frac1{j(2j-1)}-\frac{.09}{j(j-1)}-\epsilon,
 \qquad R(X)=\exp\left(\sum_{j=2}^J b_j X^j\right).
\]
Each \(b_j>0\) because \(1/3-.09>2^{42}\epsilon\) and
\(J<2^{21}\). Write \(R_k=[X^k]R\). Through degree J,
\(e^X F_*(X)=R(X)/(1-X)\). Thus
\[
 \begin{aligned}
 e\sum_{n=0}^J[X^n]F_* &\ge\sum_{k=0}^J(J+1-k)R_k\\
 &\ge R(1)\left(J+1-\sum_{j=2}^J j b_j\right).
 \end{aligned}
\]
Extending the weighted sum to infinity adds only nonpositive
terms. Its two parts are \((J+1)R(1)\) and \(-R'(1)\).
At every tested length \(J\ge83\). Use
\[
 g=\sum_{j=2}^{83} b_j>.29,\qquad
 \sum_{j=2}^{J}j b_j\le\sum_{j=2}^J\frac1{2j-1}
 \le\tfrac12\log(2J-1)<M(J),
 \quad M(J)=.35\,\operatorname{bitlength}(2J-1).
\]
The integral starts at 1. This replaces \((J+1)e^{-1.086}\)
in the denominator by \(e^{g-1}(J+1-M(J))\).

## Averaging over the prefix

Under the exact normalized prefix weights, let
\(T=\log_B a\) for the prefix product a. Then
\[
 \mathbb E T=\sum_{q\le B}\frac{\nu(q)\log q}{q\log B}<9.
\]
Primes through \(2^{33}\) contribute at most \(18\cdot33/84\)
by the bound on \(\lambda\). Larger primes where at most one
residue strikes contribute at most \(1+2/84\) by the factorial
estimate above. All remaining primes split. For \(x\ge2^{33}\),
\(d\,\theta(x;m,1)\le x(1+4096/(840\cdot33\cdot.69))\).
Partial summation against \(1/x\), dropping the subtracted
lower boundary, bounds the last contribution by
\[
 \left(1+\frac{4096}{840\cdot33\cdot.69}\right)
 \frac{1+51\cdot.70}{84\cdot.69}.
\]
The three upper bounds sum to less than 8.865.

Put \(u=Z/84,\ K=\lfloor u\rfloor\). Define \(R,F_*\)
through band K in the preceding argument. For a fixed prefix
only sum coefficients through \(J_a=\lfloor u-T\rfloor\).
The same coefficient identity and extension to infinity
give at least \(e^{g-1}(u-T-M(K))\) in the later bands.
This holds even for \(J_a<83\) since the moments still use
all K bands. Whenever the right side is negative, including
the case of an oversized prefix, the trivial lower bound
zero suffices. Each product has a unique prefix. Averaging
over all prefixes now gives
\[
 G(z)\ge P^{-1}e^{g-1}(u-9-M(K)),\qquad
 p_0=\frac{(1+2^{-40})e^{1-g}}
 {(1-10^{-9})(u-9-M(K))}
\]
as a denominator lower bound and a prime fraction upper bound,
respectively. The auxiliary prefix loss \(\delta\) disappears.

## Adaptive selection and distinct values

Allow withdrawal of up to \(2^{20}\) previously tried candidate
values before a draw. At most \(2^{20}d\) positions vanish in
any chosen component. As a fraction of the surviving positions
this is below \(2^{-100}\) even at the shortest length. Apply
the factor \(1/(1-2^{-100})\) to each of the three caps and
call the resulting bound p.

Condition on all pre-draw history, including prior failures and
the component just chosen. Suppose each remaining primitive
screened position on that line has probability at most C times
uniform on **all** such remaining positions. The conditional
prime probability is at most \(Cp\). Chaining the conditional
failure probabilities gives
\[
 \Pr(\text{at least one prime in b draws})
 \le 1-(1-Cp)^b\quad (Cp\le1).
\]
With only marginal bounds on the sequence of choices along
the all-failures path, a union bound still gives \(bCp\).
Line choices may be arbitrary functions of earlier results,
and their images may overlap. A rule sampling a union of
overlapping lines must independently justify the conditional
bound. Further filtering or a trained ranker can concentrate
the position law above C, as can fixing a narrower parameter.
Those policies require a separate calculation.

For dyadic m, \(F=X^d+Y^d\) is strictly convex on a nonconstant
real affine line, since d is even and at least one coordinate
varies. Each value has at most two preimages. Uniform sampling
of distinct values on such a line therefore permits \(C=2\),
even after the earlier withdrawals. For increasing positive
X and \(Y=1\) the values are distinct and \(C=1\) suffices.

## Arithmetic results and prices

The first cap uses the conservative progression bound and
the second uses \(1/840\) with the 35-band reserve. The last
averages over all prefix weights. All caps round upward to
twelve decimal places, including the withdrawal allowance.

| Length exponent | J | K | First cap | Second cap | Averaged cap |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 20,000 | 83 | 118 | .035290573945 | .025031742169 | .018981497622 |
| 81,118 | 447 | 482 | .006616982615 | .004572727704 | .004320719335 |
| 1,000,000 | 5,917 | 5,952 | .000500913858 | .000343741433 | .000342054219 |
| 80,000,000 | 476,155 | 476,190 | .000006225708 | .000004268785 | .000004265668 |

For uniform positions the first column pair below uses
\(\lceil1/(2p)\rceil\) from the union bound. The next two
use the conditional minimum
\(\lceil\log 2/(-\log(1-p))\rceil\). The replay bounds
\(\log2\) below by the first 16 terms of twice the atanh
series at \(1/3\). It bounds the hazard above by four terms
plus \(p^5/(5(1-p))\). Years are lower bounds rounded down
to six places using \((n+1)26.11/365.25\), counting one
independent replay on a successful path.

| Length exponent | First tests | T4-years | Second tests | T4-years | Averaged tests | T4-years |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 20,000 | 15 | 1.143764 | 28 | 2.073073 | 37 | 2.716440 |
| 81,118 | 76 | 5.504366 | 152 | 10.937248 | 161 | 11.580616 |
| 1,000,000 | 999 | 71.485284 | 2,017 | 144.257303 | 2,027 | 144.972156 |
| 80,000,000 | 80,313 | 5,741.269103 | 162,376 | 11,607.565968 | 162,495 | 11,616.072717 |

At 81,118 bits, the first cap gives a union bound of
.47642274828 for 12 attempts with \(C=6\). The second gives
.4919768344 for 12 conditional attempts with \(C=12\).
At parity, 13 attempts and a replay take 365.54 T4-days.
Even giving the replay for free, the averaged cap gives
.4994934243 for 13 attempts with \(C=12\).

The pricing assumes the provisional T4 rate for every form.
The lower bounds grant free generation, screening, selection,
features, training, inference, witness search and additional
certification work, with zero retries. They measure the budget
needed to allow enough attempts on the failure path, with a
replay reserved for success. Stopping on an early hit can
reduce realized spending. These estimates depend on the
hardware assumption. The arithmetic caps do not.

## Supply and costs outside the bound

Take \(X=2^s t,\ Y=1,\ m=2d\), with
\(3\cdot2^{s-2}\le t<2^s\). Examples \((s,d)\) are
\((81120,2048), (1300000,128), (83100000,2)\).
The lengths \(2^{s-2}\) cover the last three rows respectively
and the first example also covers the shortest row. Here
\(F=X^d+1\), with \(t=0\bmod q\) avoiding a fixed divisor for
each q. The coordinate pair is primitive. Since \(2^{1000}>
10^{301}\), the checks \(d(2s-1)\cdot.301>99999999\) and
\(2sd<340000000\) suffice for the height window. On these
examples, a successful full test with a suitable Jacobi
nonresidue can itself constitute a rigorous proof.
[Construction and proof](structure.md#common-construction-and-proof)

Uniform rejection sampling takes fewer than \(2^{27}\) raw
positions in expectation per survivor before withdrawals and
fewer than \(2^{28}\) after them. A literal screen trying all
eligible split primes separately on a survivor would require
more than \(2^{64}\) modulus checks in just the interval
\((2^{80},2^{84}]\). Indeed the first theta estimate, division
by an upper bound on \(\log q\) and subtraction of all possible
determinant and leading-coefficient exceptions give more than
\[
 \frac{B}{d\cdot84\cdot.70}
 \left[\frac{15}{16}-\frac d{160}
 \left(\frac1{84\cdot.69}+\frac1{16\cdot80\cdot.69}\right)\right]
 -\frac{3h+5d}{80}>2^{64}.
\]
Batch screens have a different cost model. No target screen,
model training, inference or proof was run. The existing
campaign receives 0% savings and a 1× speedup from this result.
Its conditional 50% prices are 112,524.691365 T4-years at
nominal density and 113,642.000729 in the .99 stress case.
[Current campaign prices](gfn_discovery_survival.md#joint-support-and-revised-50-price)

## Reproduction and checks

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B gfn_discovery_finite_family.py
~~~

The two index ranges gave 2,112 and 2,304 local counts,
5,632 and 6,144 CRT subsets, 450 and 498 symmetric subset
bounds, 150 and 166 large-sieve inequalities and 26 fixed
divisor cases each. Direct trial division on 3,028 positions
with values from 38 to 100,000 counted 672 prime positions,
including repeated values. For \(t^2+1,\ t=4,5,6\), screening
through 11 leaves 17 and 37, both prime. This short interval
illustrates the need for a length condition. These finite
checks support the derivation without estimating enrichment
or fitting a model. The original coefficient sums at the
first two lengths exceeded 28.801113 and 151.940145 by
downward fixed-point recurrence.

An independent implementation used Möbius inversion and
checked 47,242 point residues, 50,784 affine lines through
primes at most 19 and 128 squarefree tables. Independent
series multiplication gave 28.80111324412 and 151.94014598358.
Separate 70- to 75-digit decimal arithmetic reproduced the
caps and trial counts, with \(g=0.291372746622345\) to the
shown precision and the prefix expectation bounded above
by 8.864033. The 13-attempt conditional bound calculated from
the rounded cap was 0.49949342422733052522 to the shown
precision. The proof and constants were reviewed separately.

Four offline Apple M4 runs at low priority used 2.15 CPU /
2.19 elapsed seconds in total, with peak RSS 20,496,384 bytes.
The final replay took .63 CPU / .64 elapsed seconds. Independent
checks used .34 CPU / .40 elapsed seconds, peak RSS 20,201,472
bytes. No cloud or GPU use. The next decisive question is
whether a cheap selector can concentrate mass inside short
components or above the conditional caps on wide components.
Such a selector needs a fresh comparison on equally screened
unseen intervals, including its generation and full proof costs.
