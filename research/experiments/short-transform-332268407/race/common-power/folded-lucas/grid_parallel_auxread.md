# Counting and locating prime labels from two divisor sums

For any subset of the [694,031,743 smooth labels](grid_parallel_smoothcount.md), the two exact valuations below give the number of prime labels. Given the first 49,150,668 bits of the odd parts of both sums, one can recover up to 856 positions in the same batch. The [replay](grid_parallel_auxread.py) decoded 856 planted positions in 1.384 CPU seconds. Obtaining the two sums at prize scale remains open. The timing measures only the decoding step.

## The two inputs

Use the smooth family parameters \(m=160044210,\ R=2^m,\ H=12L,\ W=1+RH^2\). The bit length of L is 3,026,094. For each selected smooth j coprime to six with \(289\le j<2^{33}\), let
\[
 N_j=1+RWL^2j^2,\qquad B=\prod_j N_j .
\]
These are distinct, satisfy \(N_j=17\bmod24\), and have no prime divisor through two million. B includes all repeated factors.

Let \(\chi(d)=(3/d)\) denote the quadratic character modulo twelve for integers coprime to six. Choose any odd positive K and set \(\Delta=-2^{m-1}L^2K\). Define
\[
 F(B)=\sum_{d\mid B}\chi(d)d,\qquad
 U(B)=\sum_{c\mid B}\Delta^{\omega(c)}F(B/c),
\]
where \(\omega(c)\) counts distinct prime divisors. F is the negative of a positive-index [eta quotient coefficient](grid_record_eta.md). Direct evaluation can use
\(2^{\omega(c)}=\sum_{a\mid c}[\gcd(a,c/a)=1]\) since each prime power in c goes entirely to one side.

For \(q^e\parallel B\) put \(x=\chi(q)q\) and \(A_r=\sum_{i=0}^r x^i\).
Both functions are multiplicative by the divisor definitions, and
\[
 F(q^e)=A_e,\qquad U(q^e)=A_e+\Delta\sum_{r=0}^{e-1}A_r .
\]

## Separating the prime labels

Use \(s=110730960,\ Q=2^s,\ c=R/Q,\ w=Lj,\ u=Hw\). No composite label can have a proper divisor greater than one congruent to either sign of one modulo Q. To see this, use the [signed split](grid_parallel_realnorm.md) with the smaller modulus Q. The two digits \(D=cw^2,\ E=c^2u^2\) obey \(0<D,E<Q/64\) by the bounds in the replay. A split requires
\[
 1+QD+Q^2E=(Qa+\epsilon)(Qb+\epsilon),\qquad
 \epsilon=\pm1,\quad a,b\ge1 .
\]
Here \(a+b\le ab+1\le N_j/(Q-1)^2+1<Q/2\).
The digit D excludes the negative sign and forces \(a+b=D,\ ab=E\) in the positive case. The discriminant \((cwL)^2(j^2-576)\) cannot be square because \((j-1)^2<j^2-576<j^2\).

Consequently a prime label \(q=N_j\) occurs once in B. Since \(\chi(q)=-1\),
\[
 A_1=1-q=-2^mWL^2j^2,\qquad
 2U(q)/F(q)=2+K/(Wj^2).
\]
The expression on the right is an odd 2-adic unit.

For every other prime divisor q of B, \(v_2(x+1)<s\). Moreover \(e<2^{58}\) since \(\log_2 B<694031743\cdot332192871<2^{58}\). For even e, \(A_e\) is odd. For odd e the lifting-the-exponent identity gives
\[
 v_2(A_e)=v_2(x+1)+v_2(e+1)-1<s+58 .
\]
It follows that \(U(q^e)/F(q^e)\equiv1\bmod 2^{m-1-s-58}\), including when factors repeat.

Thus, if h is the number of prime labels, for \(p\le49313191\) we obtain
\[
 \boxed{h=v_2(F(B))-v_2(U(B)),\qquad
 Y=2^h U(B)/F(B)\equiv
 \prod_{N_j\ \mathrm{prime}}(2+K/j^2)\pmod{2^p}.}
\]
Here \(W=1\bmod2^m\). Compute the quotient modulo \(2^p\) by removing the two powers of two before modular division. The valuations alone give h for any batch size. For \(h=1,\ K=1,\ p=35\), the inverse of \(Y-2\) gives \(j^2\bmod2^{35}\). Of its four odd roots, exactly one is positive and below \(2^{33}\).

## Reading multiple positions

Choose \(H_0=856,\ b=67H_0=57352,\ M=2^b,\ K=1+M,\ p=(b+67)H_0+4=49150668\). If \(h>H_0\), the count can guide subdivision with new input sums. For \(1\le h\le H_0\), set \(D=66h\) and form the unknowns
\[
 J=\prod j^2<2^D,\quad P(X)=\prod(X+1+2j^2),\qquad
 Y\equiv P(M)/J\bmod 2^p ,
\]
where all products run over hits. Use the representative \(0\le Y<2^p\).

Each \(1+2j^2<2^{67}\). The elementary symmetric sum of order t is at most \(\binom ht 2^{67t}\), with strict inequality for positive t. Since \(\binom ht\le h^{h-t}\), each coefficient fits in b bits. Also \(P(M)<2M^h\), by \((1+2^{67}/M)^h<2\).

1. Write \(Y/2^p=a/J+P(M)/(J2^p)\) for an integer a. The error term is below \(1/(16J2^D)\). Truncating to the top \(2D+4\) bits adds at most \(1/(16\cdot2^{2D})\) error. Any distinct fraction of denominator at most \(2^D\) has distance at least \(1/(J2^D)\) from \(a/J\). Continued fractions therefore recover its reduced denominator d.
2. Set \(A=dY\bmod2^p=dP(M)/J\). The right side is an integer because \(da/J\) is integral, and it lies below \(2^p\) since \(d\le J\). Rounding \(dM^h/A\) to the nearest integer gives J even if factors cancelled. Indeed the error is \(J(1-M^h/P(M))\le Jh2^{67-b}<1/2\).
3. Take \(JY\bmod2^p=P(M)\) and unpack its base-M digits. Find the roots of P modulo the verified prime \(2^{67}+3\). The negatives of the roots give the distinct integers \(1+2j^2\) directly in that field. Subtract one, divide by two and take integer square roots.

## Verification and cost

- Direct divisor loops verified 27 small subsets. At \(B=17\cdot401\cdot5^2\cdot157\cdot541=14475388225\) with \(\Delta=-8\) both implementations gave \(F=11509478400,\ U=35295264000\).
- With \(m=92,\ L=1\), 108 batches from 12 primes and 36 composites with known factors verified counts from zero to eight, the 35-bit quotient and single-position recovery.
- At \(m=320,\ L=1\), the 194-bit readout recovered both FLINT-proven prime positions \(395,533\) in a batch including the composite at 1039. These two reduced experiments used factorizations to construct the sums.
- Fixed-precision planted tests included the maximum j of 8,589,934,579 and denominator cancellations by 59 and \(59^2\). Construction of the planted 856-position word took 0.819 CPU seconds. Those positions were supplied as input.

Direct divisor enumeration cannot generate the full input within budget. For the full smooth family let T be the lcm. The [shared factor bound](grid_parallel_smoothcount.md) gives \(B/T\mid(2^{34})!\). Pick one label attaining the maximum exponent of each distinct prime in B. The product of the picked labels is divisible by T, so the product of all omitted labels divides \(B/T\). Each label exceeds \(2^{332192810}\), giving at most \(\lfloor34\cdot2^{34}/332192810\rfloor=1758\) omissions. Therefore \(\omega(B)\ge694029985\), and the direct sum for U has at least \(2^{694029985}\) terms. A faster way to obtain the required valuations and odd parts would need separate validation.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_auxread.py
~~~
