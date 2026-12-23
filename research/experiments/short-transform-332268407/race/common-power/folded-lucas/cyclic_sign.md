# A deterministic decision bit from the square-sign calculation

For \(n\equiv7\bmod8,\ n\ge7\), let \(H=(n-1)/2\) and use the ring
\(R=\mathbf F_2[X]/(X^n-1)\). Subscripts on coefficients are taken modulo \(n\).
The following **single bit** detects primality on the [Riesel block](proof.md)
and on Mersenne inputs of odd prime exponent.

\[
 \boxed{\quad [X^{-16^{-1}}]\prod_{j=2}^{H}(1+X^j)\quad}
\]

Here \(16^{-1}\) is the inverse **modulo \(n\)**. For a Riesel number
\(n=k2^m-1\), the requested index is \(n-k2^{m-4}\). Equivalently,
count modulo two the subsets of \(2,\ldots,H\) whose sum has that residue.
The [implementation](cyclic_sign.py) starts with a single set bit, then
XORs the vector with its own cyclic shift by \(j\) at each step.

On the three [small blocks](stream_signs.md) it gave all 10 prime and 22
composite decisions correctly in 0.315 seconds on one low-priority Mac
CPU thread, including trial division for comparison. At the target size,
even one vector would occupy **more than \(2^{332192835}\) bytes**.
Extracting one bit efficiently remains open. The [record](cyclic_sign.json)
includes the full small decisions and bounds.

## Exact scope and proof

For general \(n\equiv7\bmod8\) the bit is 1 precisely on **prime powers**.
Proper powers are impossible on the target families. Even powers conflict
with the residue modulo eight. If \(a^r=k2^m-1\) with \(r>1\) odd, then
\((a^r+1)/(a+1)\) is odd, so \(a\ge2^m-1>\sqrt n\). This also covers
\(k=1\). The small control \(343=7^3\) illustrates the scope.

In characteristic two, \(X^n-1\) has \(n\) distinct roots. Define
\(P\in R\) to take value 1 on primitive \(n\)th roots and 0 on the others.
The product \(\prod_{j=1}^{n-1}(1+X^j)\) equals \(P\). At a primitive
root the factors give all the other roots subtracted from 1, yielding the
derivative of \(X^n-1\) at 1. At a root of order \(d<n\) the \(d\)th
factor vanishes.

Pairing \(j,n-j\), and writing \(S=H(H+1)/2=(n^2-1)/8\), gives
\[
 \left(\prod_{j=1}^H(1+X^j)\right)^2=X^S P,\qquad
 X\prod_{j=1}^H(1+X^{16j})=P .
\]
For the second equality raise the first to power eight, using \(P^2=P\).
Dropping \(j=1\) in the second product leaves a polynomial \(F\)
including the leading \(X\). It equals \(1/(1+X^{16})\) on primitive
roots and 0 at all other roots. At 1 there is still a vanishing factor.

Summing \(F\) over all \(n\)th roots gives its constant coefficient,
because \(n\) is odd. Each inverse pair of primitive roots contributes 1.
Thus the answer is \(\varphi(n)/2\bmod2\). Two distinct prime divisors
force \(4\mid\varphi(n)\), while a prime power in this residue class has
\(\varphi(n)\equiv2\bmod4\). Rescaling exponents by \(16^{-1}\) gives
the displayed test.

## How a square-sign calculation produces the same bit

This part assumes \(3\nmid n\), as on the target block. Set \(q=X^{-8}\).
Take the Rogers–Szegő polynomials over \(R[z]/(z^4-1)\).
\[
 H_0=1,\quad H_1=1+z,\quad
 H_{i+1}=(1+z)H_i+z(1+q^i)H_{i-1}.
\]
The following equality gives a new prediction of the sign from the square.
\[
 W=X[z^0]H_{n-1}
 =P\sum_{0<x<n,\ x\equiv1\bmod4}X^{x^2}.
 \tag{1}
\]
The projector \(P\) changes the original [square-root count](all_pairs.md)
on composites. Equation (1) supplies a different one-sided screen.

To verify it, first work with an unrestricted \(z\). The coefficients
of \(H_i\) are the Gaussian binomial polynomials \({i\brack j}_q\).
The recurrence follows by the two Pascal identities, or direct substitution
of the quotient \(\prod_{l=1}^j(1-q^{i+1-l})/(1-q^l)\) before specialization.
Expanding \(\prod_{l=0}^{i-1}(1+wq^l)\) by induction gives coefficients
\(q^{j(j-1)/2}{i\brack j}_q\).

At \(X=\alpha\) of odd order \(d\mid n\), \(q\) has order \(d\).
In the expansion at \(i=n-1\), group \(n/d-1\) full periods and a
tail of length \(d-1\). Each full period gives \(1+w^d\). The weights
\(q^{j(j-1)/2}\) are periodic in \(j\) modulo \(d\), so removing them gives
\[
 H_{n-1}(z;q)=(1+z^d)^{n/d-1}H_{d-1}(z;q).
\]
For \(d<n\) the exponent is at least four and the fourth power is
zero in the truncated ring. For \(d=n\) the quotient above reduces to
\(q^{-j(j+1)/2}\). Multiplying by \(X\) gives \(X^{(2j+1)^2}\).
Taking the terms with \(4\mid j\) gives the squares of \(8a+1\) for
\(0\le a<(n+1)/4\). Those above \(n\) can be reflected by subtracting
from \(2n\), giving exactly the missing residues 5 modulo 8. This proves
(1). When \(3\mid n\) the period count can be two, and all 21 such
controls through 511 failed this projector identity.

There is a three-register implementation. Write \(\mu_i=1+q^i\).
Start \(A_0=C_0=1,\ B_0=0\), then for \(1\le j\le H\) set
\[
 A_j=\mu_{2j-1}A_{j-1},\qquad
 B_j=C_{j-1}+\mu_{2j-1}B_{j-1},\qquad
 C_j=A_j+\mu_{2j}C_{j-1}.
\]
In the truncated ring \(H_{2j}=z^j A_j+(1+z)^2 z^{j-1} B_j\) and
\(H_{2j+1}=(1+z)z^j C_j\bmod (1+z)^3\), by induction.
Since \(H\equiv3\bmod4\), \(W=XB_H\). The odd exponents \(-8(2i-1)\)
are \(16H,\ldots,16\) modulo \(n\). This gives \(XA_H=P\) and,
**one step earlier**, \(XA_{H-1}=F\). The latter is the deterministic
bit calculation above. It only needs the first register.

## A bound for any predictor given the square

Test \(0\le t<n\) by comparing \([X^{t^2}]W\) with
\(s(t)=[t\bmod4\in\{1,2\}]\). For a prime \(P=\sum_{j=1}^{n-1}X^j\),
and the sum in (1) has an even number of terms. Thus the prediction
counts roots of \(t^2\) in the residue class 1 modulo 4. The roots
\(t,-t\) give exactly the required bit, including zero handled separately.

For any coprime split \(n=ab,\ 1<a<b\), take \(h=1\bmod a,\ h=-1\bmod b\).
Every function of the square has the same value at \(t,ht\).
Let \(D\) be the probability the two ordinary signs differ for uniform \(t\).
An error occurs with probability at least \(D/2\).
The exact count is
\[
 nD=4\sum_{i=1}^{(a-1)/2}\left\lfloor bi/a+1/2\right\rfloor,\qquad
 \left|D-\frac{1-a^{-2}}2\right|\le\frac{1-a^{-2}}{2b}.
\]
Indeed \(s(t)\) is the negative-cosine bit of \(4^{-1}t/n\), using
the modular inverse. The two phases have the form \(x/a\pm y/b\)
for independent uniform CRT coordinates. The product of cosines has
the sign of \(\cos(4\pi x/a)+\cos(4\pi y/b)\). Fold \(2x,2y\) to distances
\(i,j\) from zero on their grids. Disagreement requires \(i/a+j/b>1/2\),
giving the floor sum. The centered residues of \(bi\) modulo \(a\) have
absolute values \(1,\ldots,(a-1)/2\) once each. Bounding the total
rounding error by their sum divided by \(a\) gives the inequality.

On the [sieved survivors](sieve.json), \(a>2^{27}\) and \(b>\sqrt n\).
The pass probability is below \(3/4+2^{-56}\) for a composite.
With independent uniform starts, 309 readings suffice for a false pass
below \(2^{-128}\), or below \(2^{-105}\) anywhere among five million
inputs by a union bound. A cheap replacement only needs to predict the
prime signs exactly using the square and modulus. The argument depends
on the restriction to the square. The original root \(t\) would trivially
supply the answer.

## How short can a replacement polynomial be?

Suppose a binary polynomial \(U\) satisfies
\(U(\alpha)+U(\alpha^{-1})=1\) at **every** primitive \(n\)th root.
Then \([X^0]PU\) gives the same decision bit. Reduce exponents modulo \(n\),
drop the constant, and cancel contributions from opposite exponents.

* If the resulting list contains a nonunit exponent, one gcd gives a
  proper divisor. If it contains only units and \(n\) is squarefree,
  **every opposite pair of units must be used**. For nonsquarefree
  \(n\) a unit-only list is impossible.
* Even allowing nonunits, the shortest list has \((q-1)/2\) terms
  for \(q\) the least prime factor of \(n\).

For the first claim in the squarefree case, form the evaluation matrix
of all unit exponents on all primitive roots. CRT makes it a tensor
product of matrices at the individual primes, up to permutations.
Each local matrix has entries \(\zeta^{ij}\) for \(1\le i,j<q\)
and a primitive \(q\)th root \(\zeta\). Dividing row \(i\) by \(\zeta^i\)
gives an invertible Vandermonde matrix. The unique expansion of 1 is
the sum of all the columns, since the sum at each prime is 1. For
\(q^2\mid n\), multiplication by a \(q\)th root of unity permutes
the primitive roots. Summing a putative identity over the \(q\) shifts
of any one primitive root kills every unit exponent but leaves 1.

For the second claim put \(V=1+U(X)+U(X^{-1})\). Suppose it has fewer
than \(q\) terms, including the constant. Choose a primitive \(\zeta\).
For each nonzero exponent \(i\) choose an exact prime power \(Q_i\mid n\)
that fails to divide it. Put \(r_i=n/Q_i\). The function
\[
 f(j)=\zeta^{cj}\prod_{i\ne0}(\zeta^{r_i j}+\zeta^{r_i i})
\]
kills every nonzero support position and is nonzero at zero. We can
choose \(c\) so all frequencies in this expansion are units. Modulo
each prime \(l\mid n\), only terms assigned to its exact power can
affect the frequency. They share the same \(r_i\) and give at most
\(q-1<l\) distinct shifts including zero. Avoid their negatives by CRT.
The sum of \(f\) on the support is therefore a linear combination of
zero values of \(V\) at primitive roots, a contradiction. Equality
is achieved by \(U=\sum_{i=1}^{(q-1)/2}X^{in/q}\).

For the Riesel block, \(\varphi(n)/n>0.9\) by the factor-size bound.
Thus any unit-only list for this identity needs over \(2^{332192836}\)
terms. A direct scalar calculation or implicit representation lies outside
this explicit-list bound.

## Checks and cost

The small replay covered 175,957 starts on 171 inputs, including 79 primes,
91 inputs with at least two different prime factors and the proper power 343.
Among the 101,589 starts on the 91 mixed inputs the square-only test
rejected 50,360. The first register's deterministic decision agreed with
the prime-power criterion on every input.

The independent check uses that the coefficient of \(P\) at \(i\) is 1
exactly when \(\gcd(i,n)=n/\operatorname{rad}(n)\). Indeed summing
\(\alpha^{-i}\) over primitive roots and applying inclusion-exclusion
over prime divisors gives the parity of
\(\sum_{d\mid\gcd(i,n)}d\mu(n/d)\). At each exact prime power \(l^e\)
this is odd precisely when \(i\) has valuation \(e-1\). Convolving
that mask with explicit squares verified (1). A four-register recurrence
confirmed the reduction on 43 inputs. Binary elimination checked 53,186
unit columns on 255 odd moduli, and enumeration tested 52,252 inverse-pair
masks for the minimum list size.

The full replay took 0.54 seconds on the Mac. It exercises small controls.
The single-register algorithm requires \(H-1>2^{332192837}\) shifts per
Riesel survivor, each over \(n\) bits. The lower bound concerns explicit
polynomial masks. Efficient extraction of just the desired coefficient
would need further structure.

    rtk proxy nice -n 19 python3 -B cyclic_sign.py
