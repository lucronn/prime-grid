# Six powers shared across a grid of inputs

For any subset of the [octic labels](grid_octic.md), six saved powers of seven determine all the exact primality tests. A related aggregate has a **108-bit output** for the [full-grid survivors](grid_octic_strips.md). Computing that output still requires expensive arithmetic in the known implementation. A counterexample below rules out using just the corresponding low bits of the two inputs to the aggregate.

[Replay of the two computations, counterexample and determinant checks](grid_octic_powers.py) · [Cost of storing full residues](grid_octic_batch.md)

## One chain

Use \(D=2^R,\ R=41524074,\ Q=8D^3,\ v=134217731+14j\), with \(0\le j<28758602\). Write
\[
 g(X)=-4+29X-48X^2+44X^3-32X^4+14X^5,\quad
 E_v=(N_v-1)/2=D^3v^3g(Dv),\quad M=\operatorname{lcm}_{v} N_v.
\]
All candidates are coprime to seven. Compute \(Z_i=7^{D^{i+3}}\bmod M\) for \(0\le i\le5\) by \(8R=332192592\) squarings, saving a residue at each of the six indicated positions. With \(g_i=[X^i]g\), form \(P_i=Z_i^{g_i}\) using inverses for negative powers.

For each label start at \(H=P_5\) and apply \(H\leftarrow H^vP_i\) for \(i=4,\ldots,0\), then \(H\leftarrow H^{v^3}\). All these steps may use modulus \(N_v\). Horner's rule gives \(H=7^{E_v}\bmod N_v\). Since \(v<2^{29}\), binary powering of the five \(v\)'s and one \(v^3\) takes at most 226 additional squarings per label, plus multiplications. The [octic criterion](grid_octic.md#a-grid-of-inputs-with-a-deterministic-witness) accepts exactly \(H=-1\bmod N_v\).

The shared chain uses a much wider modulus than one candidate. Even fitting intact candidates into a 16 GB modulus allows at most 385 of them by the [pairwise width bound](grid_octic_batch.md). Saving exponents does not give a comparable saving in arithmetic or memory traffic.

## An aggregate with a small exact output

Alternatively compute each \(H_v\) modulo \(M\) and form
\[
 W=\gcd\left(M,\prod_v(1+H_v)\bmod M\right).
\]
Then \(W\) is exactly the product of the prime candidates. In fact if a prime \(p\mid N_w\) divides **any** factor \(1+H_v\), the order of seven modulo \(p\) has 2-part exactly \(Q\), since \(E_v\) has 2-part \(Q/2\). Hence \(p=1\bmod Q\). The [size inequalities](grid_octic.md#a-grid-of-inputs-with-a-deterministic-witness) exclude any proper divisor \(p>1\) congruent to one modulo \(Q\), since its cofactor would also be one modulo \(Q\). Thus \(p=N_w\). Each prime candidate contributes its own endpoint, and distinct labels give strictly increasing numbers. Each selected prime occurs only once in \(M\).

Writing \(N_v=1+QL_v\), we have \(L_v=-v^3\bmod 2^{R-2}\). For \(b\le R-2\),
\[
 (1-W)/Q\equiv\sum_{N_v\ {\rm prime}} v^3\pmod{2^b}.
\]
The 8,803,028 earlier survivors need at most 111 bits since \(v<2^{29}\). On the final 6,072,399 survivors, rounding every label up to the last label in its block of 65,536 consecutive indices bounds the sum of **all** cubes by
\[
 312899280927587561109715770798607 < 2^{108}.
\]
The [screen replay](grid_octic_strips.py) checks this by summing over the verified mask. Thus the negated 108-bit slice beginning at bit \(3R+3\) of \(W-1\) detects existence exactly. If there is one prime, the integer cube root gives its label. In general one can isolate a prime with at most 23 further subset queries by halving the final population, conditional on a nonzero first response. These are query counts. No efficient procedure for computing that slice at full scale has been established.

## Check on the low bits

At scaled \(R=225\) use labels \(v=134218571+2590i\). Both index sets
\[
 A=\{0,4,7,11\},\qquad B=\{1,2,9,10\}
\]
give four candidates surviving division through 1,048,575. Each group is pairwise coprime, so its lcm equals its product. The two quantities
\[
 (1-M)/Q,\qquad
 \left(\prod_v\frac{1+7^{E_v}}2-1\right)/(2Q)
\]
agree between the groups modulo \(2^{231}\) and differ modulo \(2^{232}\). Yet \((1-W)/Q\) is odd for A and zero for B. A has one prime at \(v=134218571\), B has none.

Indeed the index sets have equal moments up to degree three. The fourth-moment difference in labels is \(720\cdot2590^4\) with 2-adic valuation eight. In \(L_v=-v^3+29\cdot2^{R-2}v^4+\cdots\) this gives a first difference at valuation \(225-2+8=231\). Write \(7^{Q/2}=1+4Qu\) with \(u\) odd by repeated squaring. The second normalized quantity is \(u\sum L_v\bmod Q\), which preserves that difference. A function of these two truncated inputs alone cannot recover the decision. Additional information about individual labels or other residues falls outside this counterexample.

## How few shared powers can suffice?

Consider \(k\le5\) common exponents \(a_m\). Allow each label a row of signed integer corrections \(C_i\) with entries bounded in absolute value by \(H=2^{256}\), asking that \(C_i a\) be a nonzero integer multiple of \(E_{v_i}\). Odd multiples include the Euler witness when the candidate is prime. This is a bound on an integer-exponent construction. It leaves open special coincidences of powers modulo individual candidates and nonlinear methods.

**Near the original chain length, at most five labels.** For \(|a_m|\le 2^{8R+256}\), write \(C_i a=m_i E_{v_i}\). Then \(|m_i|<2^{515}\) since \(E_{v_i}>D^8\). Among six rows there is a nonzero integral dependence with coefficients bounded by \(5!H^5<2^{1287}\), from maximal minors of an independent subset and one extra row. Substitution and division by \(D^3\) give a polynomial vanishing at \(D\) of degree at most five, with each coefficient smaller in absolute value than \(2^{2043}<D\). Reducing modulo \(D\) successively makes all coefficients zero. This contradicts the Vandermonde independence of the six rows \(v_i^3(1,v_i,\ldots,v_i^5)\), since each \(m_i\) and each coefficient of \(g\) is nonzero. The six-power construction above fits the size bounds.

**Longer chains, at most 1,980 labels.** Even with \(|a_m|\le D^{400+1/4}\), the weaker requirement
\[
 C_i a=q_i g(v_i D),\qquad 0\ne q_i\in\mathbb Z
\]
allows at most 1,980 distinct labels. Set \(L=400,\ G_i(X)=g(v_iX)\). The following proof includes a finite computation of monomial independence.

### Lift from integer relations to polynomials

For rational polynomials \(y_i\) of degree below five, impose the \(kL\) linear equations that the coefficients of \(X^{-1},\dots,X^{-L}\) in \(\sum_i y_i(X)C_i/G_i(X)\) vanish at infinity. Every solution satisfies
\[
 \sum_i y_i(D)q_i=0.
\]
To see this, write \(1/(14-32z+44z^2-48z^3+29z^4-4z^5)=\sum b_jz^j\). The coefficient recurrence gives \(14^{j+1}b_j\in\mathbb Z,\ |b_j|\le 12^j/14\). Scale the basis columns to \((14v_i)^L(v_iX)^j\), \(j=0,\ldots,4\). Before multiplication by \(C_i\), coefficient \(-s\) is \(14^L v_i^{L-s} b_{s+j-5}\), with negative indices interpreted as zero. For \(1\le s\le L\) these are integers bounded by \((14V)^{L-1}\), \(V=536838145\). At \(D\) the remaining geometric tail per column has magnitude at most \(2\cdot168^L D^{-L-1}\).

For matrix rank \(d\le kL\), pivot minors supply an integer basis over the rationals for the kernel with support at most \(d+1\) per vector and coordinate bound \(B=(\sqrt d H(14V)^{L-1})^d\) by Hadamard's inequality. Multiplying the tail by \(a\) gives, for each basis vector, an **integer** of magnitude at most
\[
 2(d+1)kHB168^L D^{-3/4}<1.
\]
The numerator is bounded by \(2^{26861471}\) using \(d\le2000,\ 14V<2^{33},\ \sqrt d<2^6\). This proves the asserted vanishing on the whole rational kernel.

Consequently the functional \(\sum_i y_i(D)q_i\) is in the row span of the Laurent equations. Their multipliers define a polynomial vector \(P\) of degree at most \(L-1\) with
\[
 [X^{-1}]\sum_i y_i C_i P/G_i=\sum_i y_i(D)q_i
\]
for arbitrary \(y\). Put \(B_i=(G_i(X)-G_i(D))/(X-D)\). For \(\deg y_i<5\), expansion gives \([X^{-1}]y_iB_i/G_i=y_i(D)\). Pairing by the \(X^{-1}\) coefficient is nondegenerate on residues modulo \(G_i\), since a nonzero remainder of degree \(h\) pairs nontrivially with \(X^{4-h}\). Thus \(C_iP=q_iB_i\bmod G_i\). The vector \(U=a+(X-D)P\) has degree at most \(L\), each \(G_i\) divides \(C_iU\), and \(C_iU(D)\ne0\).

### Count possible input labels

Take a basis \(f_1,\ldots,f_s\) of the rational span of the components of \(U\) with distinct leading degrees. Here \(1\le s\le5\). Let \(\beta\) be a root of the irreducible quintic \(g\). At \(Y=1/v_i\) the \(s\) elements \(f_j(\beta Y)\) of the quintic field are rationally dependent because the nonzero combination \(C_iU\) vanishes there. Their exterior product has nonzero leading coefficient by independence of the corresponding powers of \(\beta\) checked below. Each nonzero term uses distinct powers, so its degree in \(Y\) lies between \(s(s-1)/2\) and \(sL-s(s-1)/2\). After removing the common power of \(Y\), one nonzero coordinate has degree at most \(s(L-s+1)\le1980\) and vanishes at every \(1/v_i\).

### Finite checks

Multiplication by a nonzero power of \(\beta\) normalizes the lowest exponent to zero. Sets of fewer than five exponents extend to five. For \(0<a<b<c<d\le400\), drop the constant coordinate of the four remaining powers, project away the row for \(a\), then compare the directions of \(c,d\) in the quotient by \(b\). The replay checks all **1,050,739,900** normalized sets modulo 1,000,003, resolving 1,057 collisions by direct determinants modulo 1,000,000,007. All determinants are nonzero over the rationals. A separate C++ calculation reproduced the result modulo \(2^{61}-1\).

The scaled Euler control used 785 labels in 141 batches, including 33 with shared factors and 129 with no prime. Direct modular powering and FLINT primality agreed with the individual and aggregate results on 12 primes and 773 composites. Separate mixed batches at \(R=69,78,93\) recovered respectively the cube sums 82,634,344, 125,900,378 and 2,076,261,211 for two, two and three primes. The complete Python replay took about three CPU seconds on one low-priority thread.

~~~sh
python -B grid_octic_powers.py
~~~
