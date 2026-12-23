# Composite cubic Jacobi sums and an exact alternative

Use \(N=X^2-X+1\) with odd \(X\) divisible by 3. Put
\(\pi=X+\omega\) for a primitive cube root of unity \(\omega\).
Every prime \(q\mid N\) is \(1\bmod 3\). Let \(r\) count distinct
prime divisors of \(N\). The [cubic criterion](../leading-sparse/proof.md)
gives the stronger conditions for that test and its screened subfamily.

## Why the ordinary sum misses composites

In \(\mathbb Z[\omega]\), choose the prime ideal over each \(q\) sending
\(\omega\) to \(-X\). Its cubic character \(\chi_q\) on the residue field
reduces to \(z^{(q-1)/3}\), with \(\chi_q(0)=0\). Set
\[
 J_q=\sum_{z\bmod q}\chi_q(z)\chi_q(1-z),\qquad
 \chi_\pi(z)=\prod_{q^e\parallel N}\chi_q(z)^e .
\]
This product character is precisely the cubic residue symbol with
denominator \(\pi\). The local Jacobi sum generates the chosen ideal,
has norm \(q\), and is \(-1\bmod 3\), by the field argument in the cubic
criterion. Since \(\pi-\bar\pi=\omega-\omega^2\) has norm 3,
\(\pi\) contains only the chosen prime over each \(q\), to exponent \(e\).
The six units are distinct modulo 3 and \(\pi\equiv\omega\bmod3\).
Consequently
\[
 \prod_{q^e\parallel N}J_q^e=(-1)^{\sum e}\omega^2\pi .
\]
Modulo 2 the involution \(z\mapsto1-z\) gives \(J_q\equiv\chi_q(2)\).
Since \(X\) is odd, the last product reduces to \(\omega\) modulo 2.
Thus **\(\chi_\pi(2)=\omega\) for every input**, including repeated factors.
Evaluating this symbol by reciprocity cannot replace the power test.

For squarefree \(N\), the Chinese remainder theorem gives the exact sum
\[
 J_N=\sum_{z\bmod N}\chi_\pi(z)\chi_\pi(1-z)
     =\prod_{q\mid N}J_q=(-1)^r\omega^2\pi.
\]
Every squarefree input with odd \(r\) has the full prime-predicted value.
This collision persists after reduction modulo any auxiliary ideal. For
a repeated prime \(q^e\parallel N\), its factor in the actual sum is
\(q^{e-1}\) times \(J_q,\bar J_q,q-2\) according as \(e\bmod3=1,2,0\),
because every residue modulo \(q\) has \(q^{e-1}\) lifts.

### Auxiliary field extensions

For a squarefree input lift each local character along the norm
\(\mathbb F_{q^h}\to\mathbb F_q\), then multiply the resulting local
Jacobi sums. For every \(h\ge1\) this gives
\[
 J_{N,h}=(-1)^r(\omega^2\pi)^h.
\]
To prove the local formula, weight a monic polynomial \(f\) of degree \(d\)
by \(w(f)=\chi_q((-1)^d f(0)f(1))\). This weight is multiplicative.
Its generating series over all monic polynomials is \(1+J_qT\), as the
pair of evaluations is uniformly distributed in each degree \(d\ge2\).
Factor the series into an Euler product over monic irreducibles.
The coefficient of \(T^h\) in the formal logarithm, multiplied by \(h\),
is the sum over irreducibles of degree \(d\mid h\) of \(d w(f)^{h/d}\).
Each of the \(d\) roots contributes that norm-lifted character value on
\(z(1-z)\). The logarithm of \(1+J_qT\) now gives
\(J_{q,h}=(-1)^{h-1}J_q^h\), proving the product formula.

Conjugating both characters conjugates the answer. Using opposite
characters gives \((-1)^r\), by the substitution \(z/(1-z)\) in each
field. Replacing the two arguments by \(az+b,cz+d\) with \(ac(ad-bc)\)
invertible changes the equal-character sum by the computable factor
\(\chi_\pi(-(ad-bc)^2/(ac))^h\), by mapping the two roots to 0 and 1.
These particular lifts and twists supply no further distinction.

## A mixed character sum that distinguishes the collision

For the screened family every prime divisor is \(1\bmod24\), and the
size bound \(F>27u^2\) excludes composite prime powers. Define
\[
 S(N)=\sum_{z\bmod N}\left(\frac{z^3+1}{N}\right),
\]
using the ordinary quadratic Jacobi symbol. For prime \(N\),
\(S(N)=X+1\). Indeed, over each field, counting cube roots of \(y\)
by \(1+\chi_q(y)+\bar\chi_q(y)\) gives
\[
 S(q)=\operatorname{Tr}\bigl(\chi_q(4)J_q\bigr).
\]
For the identity, put \(\rho\) equal to the quadratic character.
The nonconstant contribution is the trace of
\(\sum_y\chi_q(y)\rho(1-y)=\sum_z\chi_q(1-z^2)=\chi_q(4)J_q\).
For prime \(N\) this is the trace of \(-\omega\pi\), which is \(X+1\).
For squarefree composites the product of traces includes all local choices
of conjugation. The ordinary cubic sum sees just one such choice.

In fact \(S(N)\equiv2^r\bmod4\) under the divisor restriction, including
repeated factors. Put \(P(z)=z^3+1\). Its three simple roots over the
field have product \(-1\). By Wilson's theorem the product of \(P(z)\)
over nonroots is \((-1)^3/\prod_{P(a)=0}P'(a)=-1/27\).
This is a square since \(-3\) is a square. There are an even number of negative
quadratic symbols, giving \(S(q)\equiv q-3\equiv2\bmod4\).
At \(q^e\) the factor is \(q^{e-1}S(q)\) for odd \(e\) and
\(q^{e-1}(q-3)\) for even \(e\). Both are \(2\bmod4\).
Multiplication over the prime powers proves the congruence.
Thus \(S(N)\equiv2\bmod4\) is an exact primality test in the screened family.

The example \(X=6561\) gives \(N=43040161=97\cdot577\cdot769\).
The cubic sum equals \(6560+6561\omega\), exactly the prime prediction.
The mixed sum is \((-14)(46)(-2)=1288\) versus the prime prediction 6562.
Direct powering yields \(26921090\), whereas the required residue is 43033600.

## Computing the bit without a factorization or a full power

Let \(R\) count positive pairs \((a,b)\) with
\(a^2+3b^2=N,\ b\) even and \(\gcd(a,b)=1\). Then
\[
 R=2^{r-1},\qquad S(N)\equiv2R\bmod4.
\]
In the Euclidean ring \(\mathbb Z[\omega]\), choose one of the two
conjugate primes above each \(q\), to its full exponent. These are all
primitive choices, since taking both would give a rational prime divisor
of the element. Each product has precisely two opposite associates
congruent to 1 modulo 2 because the six units cover the three nonzero
residues twice. Such an associate is \(a+b\sqrt{-3}\) with \(a,b\) of
opposite parity. Its norm is \(1\bmod4\), so \(a\) is odd and \(b\)
is even. Conversely a primitive pair gives a product of this form.
Conjugation pairs the \(2^r\) choices, and each pair yields one positive
solution. Neither coordinate vanishes for these nonsquare inputs.

A direct scan can use \(a\equiv\pm(X+1)/2\bmod96\).
For each local prime power choose a normalized associate as above.
Its norm is \(1\bmod8\), forcing its imaginary coefficient to be divisible
by 4. Conjugating one factor in a product changes the real coordinate
by six times two such coefficients, hence by a multiple of 96.
The known primitive pair \(((X+1)/2,(X-1)/2)\) fixes the residues.

### A shorter search by rational tangent lines

The implementation also computes \(R\) in \(O(N^{1/3})\) arc visits,
with polynomial cost in \(\log N\) per arc. Cover the first quadrant by
two charts \(\alpha u^2+\beta v^2=N\) for
\((\alpha,\beta)=(1,3),(3,1)\), with \(\alpha u^2\le N/2\).
Each integer point lies in one of the charts. Choose \(H\) the largest
power of 2 satisfying \(9H^3\le X-1\), using 1 for tiny inputs.
Split the integer \(u\) range into blocks of width \(H\).

For a block starting at \(u_0\), approximate
\(v(u)=\sqrt{(N-\alpha u^2)/\beta}\) at \(u_0\) by rounding down to
a multiple \(v_0\) of \(1/H^2\). The slope estimate
\(m=-\alpha u_0/(\beta v_0)\) differs from \(v'(u_0)\) by less than
\(1/H^2\) for \(H\ge2\), since \(|v'|\le\sqrt3\) and \(v_0>\sqrt3\).
Use the last continued-fraction convergent \(p/q\) to \(m\) with
\(1\le q\le H\). Its error satisfies \(|qm-p|\le1/H\), since either
it is exact or the next denominator exceeds \(H\).
On this chart \(|v''|\le9/\sqrt N\), so
\[
 |qv(u)-pu-(qv_0-pu_0)|
 \le q/H^2+(1/H+q/H^2)H+9qH^2/(2\sqrt N)<3.
\]
For \(H=1\) only the starting integer occurs and rounding costs less than 1.
Thus seven consecutive integer intercepts centered at
\(\lfloor qv_0-pu_0\rfloor\) suffice. For each line \(qv-pu=k\),
put \(C=\alpha q^2+\beta p^2\) and test the two roots
\[
 u=\frac{-\beta pk\pm q\sqrt{CN-\alpha\beta k^2}}{C}
\]
for integrality and membership in the block. All rounding and intersection
tests use exact integer arithmetic. The block count scales as \(X/H\).

## Checks and limit

[Code](check.py) and [record](result.json) cover 50 direct composite-ring
or field sums, an additional three-factor collision via local sums, and
nine local characters lifted separately to degrees 2 and 3. The 47
squarefree cases included eight composites matching the prime prediction.
The arc method and both direct scans agreed on 201 inputs, including 163
primes and three inputs with repeated factors. The largest example used
27,872 arcs. The arc method still needs on the order of
\(10^{33{,}333{,}333}\) visits at 100 million digits. This evaluation
cannot compete with the original modular exponentiation.

    rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B cubic-jacobi/check.py
