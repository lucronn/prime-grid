# An exact prime test from four shifted Jacobi factors

Write \(\chi_n(x)=(x/n)\) for the Jacobi symbol. For \(n>1\)
coprime to six define
\[
 T_a(n)=\sum_{x\bmod n}
 \chi_n(x-1)^2\,\chi_n(x)\,\chi_n(x+a).
\]
The repeated shift deletes the residue \(x=1\) separately at every
prime divisor. Taking \(a=3\) makes the contribution deleted at each
prime exactly \(+1\). The resulting criterion is
\[
 \boxed{n\ \text{prime}\quad\Longleftrightarrow\quad T_3(n)=-2.}
\]
For squarefree \(n\), \(T_3(n)=(-2)^{\omega(n)}\) gives the exact
number of distinct prime factors. For the [Riesel block](../folded-lucas/proof.md),
one bit of the sum suffices, including on inputs with repeated factors.
Evaluating that bit efficiently remains open.

## Local computation and example

At a prime \(q>3\) with \(q\nmid a\), the change of variable
\(u=x/(x+a)\) takes all \(x\ne-a\) bijectively to \(u\ne1\).
The ordinary pair sum is therefore
\[
 \sum_{x\bmod q}\chi_q(x)\chi_q(x+a)=\sum_{u\ne1}\chi_q(u)=-1.
\]
For \(a=1,3,8\), the three positions \(1,0,-a\) are distinct
modulo \(q\). Deleting \(x=1\) subtracts \(\chi_q(1+a)\).
At \(q^e\) the character equals the lifted quadratic character for
odd \(e\), and the unit indicator for even \(e\). Each value modulo
\(q\) repeats \(q^{e-1}\) times. The Chinese remainder theorem gives
\[
 T_a(n)=\prod_{q^e\parallel n} q^{e-1}
 \begin{cases}
 -1-\chi_q(1+a)&e\ \text{odd},\\
 q-3&e\ \text{even}.
 \end{cases}
\]
For \(a=3,8\) the deleted values come from 4 and 9, both nonzero
squares. Each local factor has magnitude at least two, and magnitude
two occurs only at exponent one. This proves the boxed equivalence.
In particular \(2^{\omega(n)}\mid T_3(n)\).

At \(m=6,\ k=29\) the Riesel input \(n=1855=5\cdot7\cdot53\)
has the prime-predicted ordinary pair sum \(-1\). Its four-factor
sum is \(-8\), and the adjacent-shift version \(T_1\) gives zero.
For \(n=175=5^2\cdot7\) the repeated factor gives
\(T_3=5(5-3)(-2)=-20\).

## The one-bit version

Take \(n=k2^m-1\), with \(m\ge4\) even, \(0<k\le 2^m-2\) and
\(k=5\bmod6\). These conditions hold on the entire target block.
Then \(n=7\bmod24\). It cannot be a square, and if \(n=r^e\) with
\(e>1\) odd, \((r^e+1)/(r+1)\) is odd. This would force
\(r\ge2^m-1>\sqrt n\). Thus composites have at least two distinct
prime factors, and all three sums are multiples of four. For primes
the adjacent-shift version also gives \(-2\) since \((2/n)=1\).
Hence
\[
 [n\ \text{prime}]\equiv
 \frac{T_1(n)}2\equiv\frac{T_3(n)}2
 \equiv \sum_{x=1}^{(n-1)/2}\chi_n(x)\pmod2 .
\]
The last sum counts units up to sign modulo two, hence has parity
\(\varphi(n)/2\bmod2\). This is odd for primes \(3\bmod4\) and
even for numbers with two or more distinct odd prime factors.
For a general input \(7\bmod24\) the prime-power exclusion matters.
For example \(343=7^3\) has \(T_3=-98\) and an odd half-interval sum.

## Cost of direct summation and of sign sampling

Here \(m=332192808,\ k=2^{30}+1+6j,\ 0\le j<2^{27}\).
Even the half-interval scan has over \(2^{332192837}\) terms per input.
An individual Jacobi symbol is computable by Euclidean reciprocity.
The complete sum poses the cost problem.

A sampling bound applies to the following observation model. Draw
independent uniform shifts \(x\bmod n\) and report only the sign of
the \(T_3\) summand conditioned on its being nonzero. The shifts,
zero counts and rejected samples are hidden. A zero at a known shift
can expose a proper divisor by a gcd, which this model treats separately.

For a composite [sieve survivor](../folded-lucas/sieve.json), put
\(D=\prod_{e\ \mathrm{odd},\ q^e\parallel n} q\). Since \(n\) is
nonsquare, \(D>1\), and every prime factor exceeds \(2^{27}\).
There are \(\prod_{q^e\parallel n} q^{e-1}(q-3)\) nonzero summands.
The conditional mean is therefore
\[
 \prod_{q\mid D}\frac{-2}{q-3},
 \qquad\text{of magnitude at most}\qquad \frac{3^{\omega(D)}}{D}.
\]
At any comparison prime \(p\ge n/2\) the mean is \(-2/(p-3)\).
Their probabilities of a positive sign differ by at most
\[
 \Delta\le \frac{3^{\omega(D)}}{2D}+\frac3n
        \le \frac{3^{\omega(D)}}D
        \le D^{-127/135}.
\]
The middle inequality follows from \(\omega(D)\ge2\) or
\(n\ge25D\) when the kernel has just one prime. The last inequality
uses \(3^5<2^8\) and \(D>2^{27\omega(D)}\).

For distributions \(P,R\), put
\(d^2=\sum_i(\sqrt{P_i}-\sqrt{R_i})^2\).
Here both sign probabilities lie in \([1/4,3/4]\), giving
\(d^2\le2\Delta^2\). For \(t\) independent signs this squared
distance becomes \(2-2(1-d^2/2)^t\le td^2\). Total variation
is at most the distance by Cauchy–Schwarz. Thus total variation
at least \(1/2\), equivalent to at least 75% optimal accuracy with
equal priors, requires
\[
 t\ge D^{254/135}/8.
\]
This exceeds \(2^{47}\) for every composite survivor and
\(2^{625014669}\) when the survivor is squarefree. The bound
concerns independent signs alone. Structured shifts, known sample
locations, and exact summation algorithms require separate analysis.

## Checks

[check.py](check.py) sums Jacobi symbols literally by binary
reciprocity. It compares all three correlations and the ordinary pair
against local formulas on 340 moduli through 1,023 coprime to six,
including 30 with repeated factors. Independent trial division on three
small Riesel blocks gave 9 primes among 28 positions and agreed with
each one-bit criterion. For three small prime/composite comparisons
it also checks the total variation inequality on 48 exact binomial
distributions. [Results](result.json)

    rtk proxy nice -n 19 python3 -B check.py
