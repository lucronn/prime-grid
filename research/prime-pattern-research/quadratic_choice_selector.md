# An upper bound for a shortlist that can make arbitrary mistakes

[Protocol, sampling and prices](quadratic_dyadic_choice.md) ·
[Reproducible controls](quadratic_choice_selector.py)

Take \(A=2^{166096417}-1\), \(R=2^{24}\), and
the accepted uniform spacing draw. Cut
\(\beta=x+2^k y\), with \(k=43250000\) and
\(0\le x<2^k\). Keep all complete columns.
Since \(V>2^{86502887}\), both side lengths are
at least \(2^k\), and the two incomplete columns
cost below \(2^{-100}\) in raw probability.

On this full rectangle let \(F_s(x,y)\) be the
indicator that slot \(s\) is shortlisted. Require
at most \(m\) slots per cell, even at rejected
inputs, and real rank at most \(r\) for each
indicator. Any such extension to rejected inputs
suffices. Predictions can have arbitrary false
positives or false negatives. The probability of
at least one prime on the list is bounded as follows.

| \(m\) | \(\log_2 r\) up to | \(b\) | \(y_*\) | Upper probability |
|---:|---:|---:|---:|---:|
| 1 | 13,899,900 | 6,950,000 | 18,100,000 | 49.802% |
| 9 | 1,199,900 | 600,000 | 21,300,000 | 49.549% |
| 12 | 879,900 | 440,000 | 21,300,000 | 48.889% |

These are separate ceilings at different ranks.
The one-year projection allows nine full attempts
plus replay with the reserve and eleven plus replay
without it. The last row grants a further attempt.
Fix a random seed first and then average. Binary
failure feedback is covered by using the entire
list the algorithm would try if every answer were
negative. A prime found on a shorter path occurs
on this list. Additional information from failed
tests must be incorporated in the predictor itself.

## Centered product and its spectrum

Put \(Y=2^{y_*}\). Use split primes \(2^b<p\le Y\)
avoiding \(A\). At each such prime, \(N_s\) has two
distinct roots in \(\beta\), since \(Hs\) is invertible.
Write \(I_p\) for membership in these roots,
\(g(p)=2/(p-2)\) and \(C_p=(I_p-2/p)/(1-2/p)\).
Use products \(g(d),C_d\) on supported squarefree
integers, including one. Put
\[
 G(v)=\sum_{d\le v}g(d),\qquad G=G(Y),\qquad
 W_s=\left(G^{-1}\sum_{d\le Y}\mu(d)C_d\right)^2 .
\]
On a prime the value is one, since all candidates
exceed \(Y\). The weights are nonnegative everywhere.
Under complete residues \(C_p\) has mean zero and
\(C_p^2=g(p)+(1-g(p))C_p\). The constant Fourier
term is \(1/G\). This need not equal the average
on the finite rectangle.

At a reduced frequency of denominator \(d>1\), each
prime of \(d\) occurs on the left only, right only
or both with its nonconstant term. Its nonzero Fourier
coefficient has absolute value at most \(g(p)\)
by the two roots. All other primes must occur in both
factors with the constant term and cost at most \(G\)
in total per assignment. Thus \(d\le Y^2\) and
\[
       |c_{a/d}|\le 3^{\omega(d)}g(d)/G
                     \le d^{-1+3/b}/G,
\]
since \(6p/(p-2)\le8<p^{3/b}\). This replaces an
absolute Euler-product loss in the expanded square.

Use uniform probability inner products on each side.
For all frequencies with denominators at most \(Q\),
the reduced frequencies on each side are distinct
and \(Q^{-2}\)-separated. Multiplication by \(2^k\)
preserves denominators and distinctness since they
are odd. The additive large sieve on each side and
Cauchy–Schwarz give an operator norm at most
\((1+Q^2/2^k)\max|c_{a/d}|\) on any such band.
[Derivation and reference](selector_sieve.md)

Up through \(2^{k/2}\), the nonconstant terms
cost at most \(2^{4-b}/G\) together. Above that,
the band \(2^j<d\le2^{j+1}\) costs at most
\(2^{3+j-k+3j/b}/G\). Even at \(j=2y_*\) the
exponent plus 26 is below \(-b\) in all rows.
There are fewer than \(2^{26}\) bands. Therefore
\[
            \|W_s-1/G\|_{\rm op}<2^{5-b}/G .
\]
By the nuclear norm inequality and Cauchy–Schwarz
across slots, the probability on the raw rectangle
is bounded by
\[
 \sum_s E[F_s W_s]\ \le\
 (m+2^{5-b}\sqrt{Rrm})/G\ \le\ (m+2^{-31})/G .
\]
We used \(\sum_s E F_s^2\le m\). Add the incomplete
columns and divide by the full acceptance lower
bound 0.99996. This uses no independence or
conjecture about prime locations.

## A lower bound on the truncated normalization

The [earlier convolution](quadratic_fiber.md)
loses too much at the new lower cutoff. Here
is a log-weighted alternative, with constants
checked independently by prime-researcher.

Let \(\chi=(2/\cdot)\) be the character modulo eight,
\(f=\mathbf1*\chi\) with **all** positive integers
in the first factor, \(\ell=L(1,\chi)\) and
\(S(v)=\sum_{n\le v}f(n)\). Then
\[
 |S(v)-\ell v|\le5\sqrt v,\qquad 0.623<\ell<0.624 .
\]
For the first claim truncate the character variable
at \(D=\lfloor\sqrt v\rfloor\). Floor errors cost
\(D\), the complementary intervals of character
sums cost \(2D\), and the infinite tail costs
\(2v/(D+1)\), since interval sums have absolute
value at most two. For the second see the
[finite character estimate](quadratic_support.md).
Partial summation gives
\[
 \left|v^{-1}\sum_{n\le v}f(n)\log n-\ell\log v\right|<11.
\]
Indeed the main correction is at most \(\ell\)
and the error is at most
\((5\log v+10)/\sqrt v\le10\).

The convolution identity \(f\log=f*(\Lambda(1+\chi))\)
follows from its two Euler factors. We have
\(\psi(v)\le4v\log2<3v\) by summing the dyadic
central binomial bounds through the next power of two.
Partial summation gives
\(\sum_{n\le v}\Lambda(n)/\sqrt n\le6\sqrt v\).
Replacing \(S(v/n)\) by its main term in the identity
thus costs at most 60 after division by \(v\).
After dividing by \(\ell\), the prime two and the
higher powers cost below 7 using
\(2\sum_{n\ge2}\log n/(n(n-1))<6\) by integration.
Consequently
\[
 \left|\sum_{\substack{p\le v\\\chi(p)=1}}
            2\log p/p-\log v\right|<125 .
\]
Omitting \(p\mid A\) above \(2^b\) costs at most
\(2\log A/2^b<1\). For \(1\le v\le Y\) the
retained prime sum is at least
\((\log v-T)_+\) with \(T=b\log2+2001\), using
even 1,000 at each endpoint.

For the mass excluding multiples of \(p\), write
\(G_{\neg p}(v)\ge G(v)/(1+g(p))\). Split
\(\log v=\log(v/d)+\sum_{p\mid d}\log p\)
in the defining sum. This gives the identity
\[
 G(v)\log v=\int_1^v G(t)\,dt/t+
       \sum_{p\le v}g(p)\log p\,G_{\neg p}(v/p).
\]
The prime term is at least
\(\sum_{d\le v}g(d)(\log(v/d)-T)_+\)
by exchanging the finite sums, since
\(g(p)/(1+g(p))=2/p\). With \(H(u)=G(e^{Tu})\),
\[
 uH(u)\ \ge\ \int_0^u H(w)\,dw+
                     \int_0^{(u-1)_+}H(w)\,dw .
\]
The equality solution \(D\) is one through \(u=1\)
and \(D'(u)=D(u-1)/u\) afterwards. To see \(H\ge D\),
write \(E(u)=\int_0^u(H-D)\). It is nonnegative
through one. On each following unit interval,
\((E(u)/u)'\ge E(u-1)/u^2\) almost everywhere.
Induction and the original inequality give the
pointwise comparison including jumps. By induction
on the derivative, \(D(u)\ge(1+u)/2\).

The last two rows have \(u=\log Y/T\) above
35.32950 and 48.09285, giving \(G>18.16475\)
and \(G>24.54642\). For the first \(u>2.6\) and
\[
 D(2.6)=1+\log(2.6)+\int_0^{0.6}
              \frac{\log(1+x)}{2+x}\,dx>2.00805 .
\]
Use \(\log(2.6)>0.95\) and integrate
\((x-x^2/2)(1/2-x/4)\). All reported probability
roundings use rational bounds.

For comparison, the old split Euler product at
\(L=2^b\) can be bounded at these \(b\)'s by
shifting to \(1+\epsilon\), \(\epsilon=1/(2\log L)\).
The log shift costs at most
\(2\epsilon\sum_{p\le L}\log p/(p-1)\le1+5/\log L\)
by the [factorial bound](quadratic_prefix.md).
The shifted product is at most
\(\zeta_{\rm odd}(1+\epsilon)L(1+\epsilon,\chi)/
\zeta_{\rm odd}(2+2\epsilon)\).
Using the [character and zeta estimates](quadratic_support.md),
the old denominator including the inert powers
and omitted factors is at most
\(2.719\cdot1.000008\cdot0.625\cdot1.234
\cdot1.000001\log L/1.233<1.71\log L\).
Here the derivative bound gives the character
estimate even at the largest shift, and the odd
zeta lower bound follows already from terms
through 2,047. The resulting coarse bounds
\(1.71m\log L/(0.3115\log Y-1)\) all exceed one.
The delay estimate is decisive at these cutoffs.

## Checks and scope

The [one-core control](quadratic_choice_selector.py)
verified 512 log-weighted identities and lower
bounds, 2,988 nonconstant coefficients, eight
rectangles and all 4,096 binary masks across them.
It includes an omitted divisor of 511, products
through 17, 119 and 161, and strides one and 16.
Numerical Fourier and singular-value tests used
absolute tolerances up to \(10^{-10}\). The target
exponents and caps use rational inequalities.

A public transcript of \(C\) bits with fixed lists
at its leaves gives rank at most \(2^C\) by
summing rectangles. For a single 24-bit slot index,
if the individual bit matrices have binary ranks
\(r_j\), at most \(2^{\sum r_j}\) combined row
types occur. Thus the one-hot indicators have
real rank at most that number. A similar statement
applies to a fixed number of encoded guesses,
including any validity bits. A fast nonlinear
program or a cheap sieve may produce very high
rank. The theorem gives a restriction on prediction
from two separated inputs under this sampling law,
with no general running-time lower bound. It also
leaves open designed starts and other sampling laws.
