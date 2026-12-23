# Low bits of the seven-bin score and a two-sign Mersenne test

For \(M=2^p-1\) and p prime at least 5, let
\(b_d(u)=[(u/d)=-1]\) for units u and odd \(d\mid M\), using the Jacobi
symbol. Write \(L(y)=[[y]_M>M/2]\) and \(P_v(y)=L(y)(1-L(vy))\).
All sums over x below run from 1 through \((M-1)/2\).
For any units u and v the single bit
\[
 B(u,v)=\bigoplus_x \big(P_v(x^2)\oplus P_v(ux^2)\big)
       =\bigoplus_{q^e\parallel M}
          \left(\left\lceil e/2\right\rceil\bmod 2\right)b_q(u)b_q(v)
\]
must equal \(b_M(u)b_M(v)\) at a prime. The probability of a discrepancy
for two independent uniform units is **at least 1/4 for every composite
outside \(M=q t^4\) with q prime**. The entire test has a direct
formulation using four leading-bit reads per square. Enumerating the
squares still costs exponential time.

[Replay](principal_mersenne_seven_low.py) · [Original six scores](principal_mersenne_quarter.md) · [Square multiplicities](principal_mersenne_runs.md#crt-calculation)

## Proof of the two-sign identity

Fix a nonzero residue y. Every nonzero component modulo \(q^e\) of y
requires even valuation i to be a square, and contributes either zero
roots or \(2q^{i/2}\) roots. A zero component contributes the odd number
\(q^{\lfloor e/2\rfloor}\). Dividing by two for opposite x pairs shows
that only one nonzero component can contribute modulo two.
For this component set \(a=e-i,\ d=q^a\) and write \(y=(M/d)k\) with k
a unit modulo d. The parity of the difference between half-root counts
at y and \(y/u\) is exactly \(b_q(u)\), since multiplying by a nonsquare
toggles the local square condition.

Summing \(P_v\) on k counts the upper-half units sent into the lower
half by v. Its parity is \(b_d(v)\oplus b_{d/q}(v)=b_q(v)\). Indeed,
negation interchanges upward and downward flips, Gauss's lemma for the
Jacobi symbol counts these flips on all opposite pairs, and removing
multiples of q subtracts the count modulo \(d/q\). There are
\(\lceil e/2\rceil\) exponents \(a=e,e-2,\dots>0\), as required.

### Exact probability

Index coordinates by \(q^e\parallel M\). Put
\(a_q=\lceil e/2\rceil\bmod2,\ c_q=e\bmod2\). The discrepancy over the
binary field has matrix
\[
 D=\operatorname{diag}(a)+cc^{\mathsf T}
\]
on the local character vectors of u and v. These are independent uniform
vectors by the Chinese remainder theorem. For rank R, the first vector
gives a nonzero row with probability \(1-2^{-R}\), and that row gives
one against half the second vectors. A nonunit draw can first be checked
by gcd. Since \(M\equiv7\bmod8\), c is nonzero. Vanishing off-diagonal
entries require c supported at exactly one q. The diagonal then requires
its exponent to be 1 modulo 4 and all others 0 modulo 4, giving exactly
the stated exception. For squarefree M with k prime factors the rank is
k for even k and \(k-1\) for odd k, so every squarefree composite has
rejection probability at least \(3/8\).

## First variable bit of the seven-bin score

The [quarter-count construction](principal_mersenne_quarter.md#six-sums-with-a-larger-guaranteed-signal)
defines \(H_1(u)\) and \(H_7(u)\). For \(r=7\), or more generally any
prime \(r\equiv3\bmod4,\ r>3,\ r\nmid M\), let \(W_r(j)\) be the integer
weight of the jth sawtooth bin. It has
\(W_r(0)=h(-r)\), odd, and
\(W_r(j)-W_r(j-1)=(-j/r)\) for \(1\le j<r\). Oddness also follows by
pairing the terms in \(r W_r(0)=-\sum_{a=1}^{r-1} a(a/r)\) modulo two.
Hence \(W_r(j)\equiv 1+j\bmod2\). The weights are symmetric under
\(j\mapsto r-1-j\).

For \(y=x^2/M\), the bin index is
\(\lfloor r^2y\rfloor-r\lfloor ry\rfloor\).
Its sum modulo two equals \((H_1(r)-H_1(1))/2\bmod2\). To see this,
replace r outside the floor by one modulo two. Expand the remaining
difference of floors using the sawtooth. Both arguments are integral
at the same x, the linear part sums to
\((r^2-r)(M^2-1)/24\), even since \(M\) is coprime to six, and the
sawtooth part is \((H_1(r)-H_1(r^2))/2\).
The latter uses \(H_1(r^2)=H_1(1)\) by permuting x.
Counting the zero input once and each opposite pair twice gives
\[
 \frac{H_r(1)-h(-r)}2\equiv b_r(M)+\frac{M-1}2+
 \frac{H_1(r)-H_1(1)}2\pmod2 .
\]
Since \(H_1(u)=\sum_x\operatorname{sgn}\sin(2\pi ux^2/M)\), the
last quotient is the [one-bit run parity](principal_mersenne_runs.md)
at r. It equals \(\sum_{q\equiv7\bmod8}\lceil e/2\rceil b_q(r)\)
modulo two. Using reciprocity and \(h(-7)=1\) yields
\[
 \boxed{\frac{H_7(1)-1}2\equiv
  \sum_{q\equiv1\bmod8}e\,[(q/7)=-1]+
  \sum_{q\equiv7\bmod8}\lfloor e/2\rfloor\,[(q/7)=1]\pmod2 .}
\]
In particular this bit repeats a known one-bit run test with its prime
prediction removed. The two-input test above accesses more information.

## How the next bits split by prime class

Let \(B_+(u,v)\) and \(B_-(u,v)\) restrict the local sum for B to
\(q\equiv1\) and \(q\equiv7\bmod8\) respectively. The following integer
quotients give those bits modulo two, where v is a positive unit and
\(\|z\|\) is distance to the nearest integer.
\[
\begin{aligned}
 B_+(u,v)&\equiv\frac12\sum_x
  \big(\lfloor v\|x^2/M\|\rfloor-\lfloor v\|ux^2/M\|\rfloor\big),\\
 B_+(u,r)&\equiv \frac{H_r(1)-H_r(u)}4,\\
 B_-(u,v)&\equiv \frac{H_1(1)-H_1(u)-H_1(v)+H_1(uv)}4.
\end{aligned}
\]

For the first two lines use any even kernel F on residues and consider
\(\sum_x (F(x^2)-F(ux^2))/2\). Group the residues y up to sign,
writing \(y=(M/d)k\) with \(0<k<d/2,\ (k,d)=1\), where d has one prime
power for each nonzero component of y. For the folded kernel in line
one, the parity of its sum over such k is \(b_q(v)\) at \(d=q^a\)
and zero if d has two or more prime factors. In fact the unrestricted
sum of \(\lfloor vk/d\rfloor\) for \(1\le k<d/2\) is \(b_d(v)\)
modulo two. Pairing residues up to sign gives this parity plus
\((v-1)(d^2-1)/8\), which is even as \(d\equiv\pm1\bmod8\).
Inclusion–exclusion on primes dividing d now gives the claim by
additivity of \(b_d\) in d. For line two the kernel
\(W_r(\lfloor r\{ry/M\}\rfloor)-W_r(0)\) gives the same parity at
\(v=r\) because multiplication by r permutes the unit opposite pairs,
the bins are symmetric, and \(W_r(j)-W_r(0)\equiv j\bmod2\).

Here is why division by two works. At one nonzero component with
\(q\equiv1\bmod8\), both signs of y are squares or neither is.
Their combined half-root count changes by twice an odd number exactly
when \(b_q(u)=1\). At \(q\equiv7\bmod8\), exactly one sign is present
whenever its valuation is allowed, for either multiplier. With at least
three nonzero components all half-root counts are divisible by four.
With exactly two, the half-root count for one sign, divided again by
two, is odd precisely when both square conditions hold. If neither prime
admits a nonsquare \(-1\), both signs have the same status and cancel.
Otherwise the two local square bits, up to simultaneous change by the
bits of \(-1\), have two possible classes. Multiplying by u either
preserves those classes or interchanges them for every k. Thus the
difference modulo two is constant over the unit pairs and its weighted
sum vanishes by the preceding kernel calculation. This proves both
positive-class identities including repeated powers.

For the final line set \(F(y)=L(y)\oplus L(vy)\), viewed as zero or one.
This even kernel has the same unit-pair parity by Gauss's lemma.
The integer identity \(2P_v(y)=F(y)+L(y)-L(vy)\) splits B into
the positive-class term and the remaining mixed difference of \(H_1\),
up to a sign that disappears modulo two. The zero-square counts cancel
for all units.

## Measurements

The direct replay compared 934 pairs across 16 moduli with the local
formulas, including repeated powers and the fourth-power exception.
It checked 390 twisted score pairs using eight prime kernels from
7 through 59. At \(M=2047\), \(u=3,v=7\) gave
\(B_+=1,\ B_-=0\) against a prime prediction of zero. At
\(M=8388607\) both bits and the prediction were zero.

For all 19 composite cases at prime exponents from 5 through 113, the
replay enumerated both local character vectors using the known small
factorizations. Eighteen gave rejection rate \(3/8\), and \(p=113\)
gave \(15/32\). The fixed pair 3 and 7 caught 10 of 19. The joint
replay used about 0.51 CPU seconds on one low-priority thread. These
checks verify the algebra at small sizes. A fast evaluator at prize
size remains open.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B principal_mersenne_seven_low.py
~~~
