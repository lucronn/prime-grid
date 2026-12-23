# What low precision loses with the seed fixed at three

On the [24-bit count grid](grid_heritage_mark.md), two reduced batches
had the same first **2,472 bits**, last **1,419 bits**, last **32 ternary
digits** and last **four base-11 digits** of their products. Their
projected gcds were 2 and 1, corresponding to one prime and zero primes.
The same seed and exponent were used on both batches.

At full size, if the grid has one to three primes, the same ambiguity
occurs for two batches of \(2^{21}\) labels each. The proof allows
the low modular quotients as well. A separate estimate treats a
streaming algorithm for one ordinary quotient digit. A direct formula
for the single prescribed exponent and full product remains open.
[Offline replay](grid_heritage_fixed.py)

## Fixed parameters

Use the 23 binary choices in the [label construction](grid_heritage_mark.md#defining-the-labels).
Write \(h=48158,\ D=4096,\ A=hD=197255168,\ q=16777259,\ m=3^{15}\),
and \(N_i=1+(Wt_i^2)^D\). The fixed common exponent E has
\(\nu_2(E)=A-1\). Set \(Y=3^E+1\).
For any subset S let \(H_S=\prod_{i\in S}N_i\).
The [prime product identity](grid_heritage_mark.md#obtaining-the-product)
holds with this product in place of the LCM. A prime divisor of the
gcd must equal an entire prime label, and such a prime divides
exactly one label. Thus
\[
                 \gcd(H_S,Y)\equiv2^{k_S}\pmod m
\]
where \(k_S\) counts the prime labels in S.

## Two indistinguishable products

Fix one bit of the index, leaving 22 bits free. On this face write
\[
 N_\epsilon=1+C\prod_{j=1}^{22}v_{j,\epsilon_j},
 \qquad v_{j,b}=u_{j,b}^{2D}.
\]
Here C contains \((W(t_0^*)^2)^D\) and the fixed arm's \(2D\)-th
power. Let \(H_0,H_1\) be the products on the even and odd index
parities of the free bits. Then
\[
         C\prod_j(v_{j,1}-v_{j,0})\mid H_0-H_1 .
\]
As a polynomial in C and the arm variables the difference vanishes
at \(C=0\) and when either choice is made identical at any bit.
The distinct linear polynomial factors are relatively prime, so
their product divides the difference before specialization.

For odd u, \(u^{8192}=1\bmod2^{15}\) by repeated squaring.
Both arms at each bit agree modulo \(m q^2\). Each of the following
parts of the product is therefore identical across the split.

* The low \(A+330=197255498\) binary digits.
* The low 330 ternary digits.
* The low 44 base-q digits.

Every label is a unit at these three primes, so the same holds for
the modular fractions \(Y H_b^{-1}\) at those precisions. The replay
also verifies that the full displayed divisor has at least 332,199,687
bits on all 46 choices of face.

At the high end both products have the identical leading term
\(T=\prod_\epsilon(N_\epsilon-1)\) taken over either parity.
Each free arm occurs \(2^{20}\) times on each side. The lower bound
\(N_\epsilon-1\ge 2^{332193792}\) gives
\[
       1\le H_b/T\le (1+2^{-332193792})^{2^{21}}
                         <1+2^{-332193770}.
\]
The replay uses the logarithm of T and interval arithmetic to
verify that this entire interval shares the first 4,096 binary digits,
including checks for carries across a rounding boundary. Real
approximations of \(Y/H_b\) at coarser relative accuracy also have
overlapping error intervals.

If there are one to three primes, there is a face containing exactly
one. For two or three primes, choose a bit on which two primes
differ and take a side containing one. For a single prime use
any face containing it. Its parity batches therefore give counts
one and zero despite agreement of all the observations above.
This applies to methods that use the batch only through its size
and these product observations. The actual subset indices carry
additional information.

At reduced \(h=352,\ D=4,\ q=11\), the parity sets are \(\{0,3\}\)
and \(\{1,2\}\). The products equal the LCMs in both batches. The
replay checks the difference formula as an exact equality in
absolute value and computes both gcds in full.

## One ordinary quotient digit

For H the full product or LCM, suppose a deterministic machine reads
the A binary digits of any \(0\le e<2^A\), most significant first,
then returns \(\lfloor3^e/H\rfloor\bmod3\). The seed and H are fixed.
If the grid contains a prime, it needs **at least 197,255,116 bits
of state** after the first \(A-52\) digits.

Indeed a prime label has three as a nonsquare and its predecessor has
exact two-part \(2^A\). Consequently \(2^A\mid\operatorname{ord}_H(3)\).
Put \(s=2^{52}\). If two prefixes a,b reach the same state, the
outputs agree on every continuation \(1\le j<s\). For prefix a
these outputs in increasing j are the first \(s-1\) ternary digits
of
\[
                    \frac{3^{as}\bmod H}{H}.
\]
The grid has \(2^{23}\) labels below \(2^{2A}\), so
\(3^{s-1}>H\). The digits uniquely determine the numerator.
Equality of the two numerators forces \(2^A\mid s(a-b)\), impossible
for distinct prefixes. All \(2^{A-52}\) states are needed. A reduced
test uses 13 suffix bits and reconstructs all 16 tested remainders
from their blocks of 8,191 digits.

This argument concerns support for every binary exponent of the
given length. The exponent E selected by the grid is a separate,
fixed input.

## A universal reduction of the operand before the gcd

For this stronger input requirement, allow **arbitrary positive odd
integers H**, without a bit cap. Suppose that \(H\bmod M\) suffices
to evaluate \(\gcd(H,Y)^2\bmod q\) for every such H. Even at the
fixed Y, M must have **more than \(1.929\cdot10^{23}\) bits**.
This quantifies the cost of a universal modular rule. A bounded
list of products has a much smaller domain.

For each odd divisor d of E consider the cyclotomic value
\(\Phi_{2^A d}(3)\), which divides Y. For \(d>1\) it is odd, since
every \(1+3^{2^{A-1}e}\) for \(e\mid d\) has two-adic valuation
one, and the Möbius exponents sum to zero. Every odd prime p
dividing Y has \(2^A\mid p-1\) by order. Use d supported on 18
small primes dividing the selected K, all below 31,000.
Then \(p\nmid2^A d\). Reduction of the cyclotomic polynomial gives
\(\operatorname{ord}_p(3)=2^A d\) because \(X^{2^A d}-1\) is
separable there. The blocks for different d are pairwise coprime.

Let R be the product of those 18 primes. For each \(\ell\mid R\)
the replay checks a positive \(s_\ell\) with
\(\ell^{s_\ell}=1\bmod (q-1)/2\). Use
\[
         d=R\prod_{\ell\mid R}\ell^{s_\ell j_\ell},
      \qquad 0\le j_\ell\le\lfloor(D-1)/s_\ell\rfloor .
\]
These all divide E since \(K^D\mid E\). Set
\(x=3^{2^{A-1}}\bmod q\), whose order divides the odd integer
\((q-1)/2\). The Möbius formula gives
\[
     \Phi_{2^A d}(3)
       \equiv\prod_{e\mid R}(1+x^{e d/R})^{\mu(R/e)}
       =\prod_{e\mid R}(1+x^e)^{\mu(R/e)}\pmod q .
\]
The denominators are units since x has odd order. Only \(2^{18}\)
terms suffice for all **978,208,358,400,000** blocks. Their common
residue is 6,953,653, outside \(\{1,-1\}\). Each block supplies
a distinct prime p with \(p^2\ne1\bmod q\).

Any such p must divide M. Otherwise take \(H=1\) and compare with
an odd integer congruent to one modulo M and every other prime power
in Y, but congruent to p modulo \(p^{1+\nu_p(Y)}\). The Chinese
remainder theorem provides this input and the gcds are 1 and p.
Multiplying the bit bound \(p>2^A\) over the distinct required
primes proves the result. The complete replay took 1.64 CPU seconds.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_heritage_fixed.py
~~~
