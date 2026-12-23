# Complete residue products at real cyclotomic traces

## Protocol · 2026-12-17

Start from the [locally regularized reciprocal](torsion_image.md).
For the Dickson polynomials \(D_k(z+z^{-1})=z^k+z^{-k}\)
take \(q\) an odd prime and \(n\) coprime to \(6q\).
Let \(a=\zeta+\zeta^{-1}\) with \(\zeta\) primitive
of order \(q\). Write \(\Psi_q\) for the minimal
polynomial, \(F_n(X)=\prod_{0\le x<n}(X-x)\) and
\(Z_q(n)=\prod_{0\le x<n}\Psi_q(x)\bmod n\).
A marked prime means \(p=\pm1\bmod q\).

1. Expand \(q^2/(D_q(X)-2)\) at 2 and all conjugates
   of \(a\). Test whether the regularized logarithmic
   derivatives of \(F_n(a)\) recover the reciprocal
   after subtracting the regular terms at every pole.
   Derive the polynomial lift at each prime power of
   \(n\). Check reflection, doubling, the collapse of
   the conjugate sums and the result of omitting
   regular corrections. Compare against direct
   [local inversion](torsion_reciprocal.py). On
   \(q=5,7,11,13\) check the partial fractions and
   both derivatives on odd prime powers through 343
   coprime to \(6q\), including every conjugate.
   Use small exact quotient rings and CRT. Try to
   eliminate the complete product by fixed fractional
   linear substitutions on the conjugates.
2. Test the stronger scalar prediction
   \(q^{-n}Z_q(n)=((p^2-1)/q)\bmod p^e\) on
   \(p^e\parallel n\), using a Legendre symbol.
   Try deleting all nonunit discriminants to remove
   the normalization. Compare the signed factors over
   split and nonsplit traces, their Jacobi-weighted
   product and the paired identity at \(X^2-2\).
   Check every odd \(3\le n\le511\) coprime to
   \(q=5,7,11,13,17,23\). For prime inputs test
   the split products independently. On the prior
   [40 small positions](torsion_controls.py) compare
   uniform order, TF97, direct product, reflection,
   a quadratic-character mask and a factor-assisted
   diagnostic. Include setup, stopping rule, proof
   and replay. Compare full-layer sizes to actual
   costs and charge any misses. Test the factor-only
   mask by itself and with a linear-time recurrence.
3. For the dyadic conductor \(2^{r+2}\), replace
   \(\Psi_q\) by \(D_{2^r}\). An exploratory table on
   primes below 90 suggested a stable signed power of
   two. Prove the norm including repeats and compare
   with literal products at \(1\le r\le8\) on odd
   \(3\le n\le1023\). Try replacing the complete
   product by a single known Lucas witness. On the
   actual TF28 minus family determine how long a
   Dickson composition from that fixed parameter must
   be to reach any marked zero. Test the exact relation
   to the previous Lucas proofs on the reused TF64
   grid. Bound what can be gained from dropping
   iterations at either end.
4. Give candidate supply, false factors, conditional
   chances, full costs and uncertainty for any new
   surviving route. A shorter output or algebraic
   restatement earns no discount until there is a
   feasible evaluator. All grids are arithmetic
   controls, with no new holdouts, target powers,
   GPU or Colab work.

## Follow-up protocol · 2026-12-17

The normalized product returns a sign even on unmarked
components. Test whether a general fast evaluator for
these signs would imply a randomized polynomial-time
factoring algorithm. This question concerns an oracle
accepting variable prime indices in binary. A single
fixed index or a zero-only oracle is a separate question.

* For two prime factors with different squarefree kernels
  of \(p^2-1\), use the quadratic character of their product.
  Try to avoid any prime-distribution conjecture by counting
  negative values on all integers in a full period, then
  sampling individual dyadic intervals. Include the chance
  of sampling a composite, zero signs and repeated factors.
* When all kernels coincide, try recovering the smallest
  prime by bounding products of Pell traces between
  consecutive perfect powers. Require a proof with no
  prior factorization and test powers and skipped indices.
* Test every odd composite coprime to 6 below 4096. For
  each pair of distinct factors, check the first sign split
  among prime indices from 5 to 257 or record a miss.
  Separately simulate exact sampling masses through 257
  for unequal classes. Check by literal masked products
  for composites through 511 at the first separating prime,
  if any. Include pair tests on primes through 97 with
  common kernels, and stress powers and skipped terms of
  the chains seeded at 5 and 7. Use no large target
  arithmetic or fresh ranking data. A reduction alone
  earns no improvement in discovery odds.

## The full product and two derivatives

Throughout take an odd prime \(q\ge5\), \(d=(q-1)/2\),
\(a_i=\zeta^i+\zeta^{-i}\) for \(1\le i\le d\), and
\(p^e\parallel n\), with \(n\) odd and \(q\nmid n\).
Write \(h=n/p\) and \(\chi_q\) for the Legendre symbol.
For the reciprocal calculation also exclude \(3\mid n\).

First, coefficientwise modulo \(p^e\),
\[
 F_n(X)=(X^p-X)^h .
\]
For a block of length \(p^j\), the next block size
multiplies its shifts by \(t p^j\), \(0\le t<p\).
All linear errors cancel modulo \(p^{j+1}\) since
\(p\mid\sum t\). Higher terms already vanish. Start
from \(F_p=X^p-X\bmod p\) and take successive \(p\)-th
powers, gaining a digit each time. Finally repeat the
length \(p^e\) block. The same lifting argument works
for a product of an integer polynomial on any selected
set of residue classes modulo \(p\).

The trace algebra with defining polynomial
\(\Psi_q=1+\sum_{i=1}^dD_i\) is étale at \(p\).
Indeed the roots come from distinct inverse pairs of
nontrivial \(q\)-th roots. Frobenius permutes them by
\(a_i\mapsto a_{pi}\). They all split for a marked
prime, and none split otherwise. In the first case
\(F_n(a_i)=0\) in every lifted component since each
root is a scalar. In the second case it is a unit.

Let \(I\) denote inversion on units and zero on the
other local components. At a conjugate \(a\) put
\(L=\sum_x I(a-x)\), \(K=\sum_x I(a-x)^2\). Then
\[
 L=F'_n(a)I(F_n(a)),\qquad K=L^2-F''_n(a)I(F_n(a)).
\]
For a split root the two sums over units vanish by
inversion permuting the units and the elementary power
sums at \(p>3\). Otherwise these are the usual
logarithmic derivatives. Differentiating the lifted
polynomial and using \(ph=n\) gives
\(L=-h/(b-a)\), \(K=h/(b-a)^2\), where \(b=D_p(a)\).
The factor \(h\) means the fractions need only be
evaluated modulo \(p\).

### Accounting for removed poles

Write \(H=D_q-2=(X-2)\Psi_q^2\). The differential
equation \((X^2-4)D_q''+XD_q'-q^2D_q=0\), and
its first two derivatives, give
\[
 \frac{q^2}{H(X)}=\frac1{X-2}+
 \sum_a\left(\frac{a^2-4}{(X-a)^2}+\frac a{X-a}\right).
\]
In detail \(H'(2)=q^2\). At \(a\) the coefficients of
orders two and three are \(u=q^2/(a^2-4)\) and
\(v=-au/(a^2-4)\). With order-four coefficient \(w\)
one has \(12(a^2-4)w+15av+(4-q^2)u=0\).
The finite parts of the scaled rational function are
\[
 c_2=-(q^2-1)/12,\qquad
 c_a=q^2(v^2-uw)/u^3=c_2-1/(a^2-4).
\]
The two principal parts exhaust the poles and the
difference tends to zero at infinity. The logarithmic
derivative of \((X^q-1)/(X-1)\) and its derivative
at 1 give
\(\sum_{i=1}^{q-1}\zeta^i/(\zeta^i-1)^2=-(q^2-1)/12\).
Using the permutation \(i\mapsto 2i\) gives
\(\sum_a1/(a^2-4)=-(q^2-1)/24\) and hence
\(\sum_a c_a=(2-q)(q^2-1)/24\).

The regular terms from the *other* poles must also
be removed on each deleted residue class. A sum over
the \(h\) inputs in that class contributes \(h\)
times its finite part modulo \(p^e\). To see this,
center at the lifted pole and sum the Taylor terms
over multiples of \(p\). For each positive degree \(k\)
the sum of \(k\)-th powers over residues modulo
\(p^{e-1}\) is divisible by \(p^{e-2}\) for \(e\ge2\),
by grouping lifts inductively. For \(k=1\) it is
divisible by \(p^{e-1}\) since \(p\) is odd. Thus all
nonconstant terms vanish. The result is
\[
 q^2\sum_x I(H(x))=
 \mathrm{Tr}((a^2-4)K-aL)
 -h\left(c_2+[p\text{ marked}]\sum_a c_a\right).
\]
On unmarked components the trace divided formally
by \(h\) is \(c_2\bmod p\). Indeed with \(a=z+z^{-1}\)
and \(g(z)=z/(z-1)^2\),
\[
 (ab-4)/(b-a)^2=g(z^{p+1})+g(z^{p-1}).
\]
Both exponents permute the inverse pairs. On marked
components the raw trace vanishes. Multiplying by
\(24/q\) recovers the earlier reciprocal identity
\(R=(q^2-1)\sum_{p\ {\rm marked}} n/p\bmod n\).

Scalar reflection gives \(F_n(-a)=-F_n(a)\bmod n\),
with \(L\) odd and \(K\) even. Doubling gives
\[
 F_n(a^2-2)=(a+b)^hF_n(a),\quad
 L(a^2-2)=L(a)/(a+b),\quad K(a^2-2)=K(a)/(a+b)^2 .
\]
Here \(a+b\) is a unit, as an odd-order root cannot
be the negative of another such root or its inverse.
For the first equality, replace \(a^p\) by \(b\)
only after taking the \(h\)-th power, which lifts
congruences modulo \(p\) to \(p^e\). The relations
are homogeneous and leave the starting value unknown.

### Scope of rational substitutions

Suppose a rational map \(P/U\) of degree at most
\(r\ge1\) maps \(a_1\) to \(a_j\), \(1\le j\le d\),
with \(q>6r+3\). For \(j\le2r\),
\(P-UD_j\) has degree at most \(3r<d\), so it is zero.
For \(j>2r\), in the Laurent variable \(z\) the support
of \(P\) lies in \([-r,r]\), disjoint modulo \(q\) from
both shifts by \(\pm j\) supporting \(UD_j\). Altogether
there are at most \(6r+3<q\) exponents. The only
rational dependence among the \(q\) powers of \(\zeta\)
uses all of them equally, forcing \(P=0\), impossible.
Thus the only maps are \(D_j\) of degree at most \(r\).
For Möbius maps and \(q\ge11\) this leaves the identity.
The exceptions include \(a\mapsto-1-a\) at 5 and
\(a\mapsto-1/(a+1)\) at 7. A finite constant-weight
sum of distinct positive-index Dickson pullbacks still
has the primitive \(qj\)-th trace poles at its largest
index \(j\), absent from every smaller term.

## A scalar signed product

The stronger identity is
\[
 Z_q(n)=(-1)^{dn}\operatorname{Norm}F_n(a)
 \equiv q^n\chi_q(p^2-1)\pmod{p^e}.
\]
At \(p\), the norm evaluates to
\(\prod_{i=1}^d(a_i-a_{pi})\) after accounting for
the sign. Each difference is \(s_{(1+p)i/2}s_{(1-p)i/2}\)
with \(s_j=\zeta^j-\zeta^{-j}\) and subscripts modulo
\(q\). For nonzero \(c\), Gauss's lemma gives
\(\prod_i s_{ci}=\chi_q(c)\prod_i s_i\). Pairing
inverse roots gives \((\prod_i s_i)^2=(-1)^d q\).
A zero subscript kills the product. The block lift
raises this answer to \(h\), which is odd, and
\(q^h=q^n\bmod p^e\) by Euler's theorem. Thus the gcd
captures the entire marked prime powers, even for
repeated factors. The squared normalized product is
the CRT indicator of all unmarked components.

Define \(W\) by retaining exactly the \(x\) with
\(\gcd(x^2-4,n)=1\). Locally this deletes
\(\Psi_q(2)=q\) and \(\Psi_q(-2)=(-1)^d\) at the
base prime. Every other prime power contributes an
odd repetition count \((\ell-2)\ell^{a-1}\). Thus
\(W=(-1)^d\chi_q(p^2-1)\bmod p^e\).
It also equals the product with exponents
\((\frac{x^2-4}{n})\), using local inverses at exponent
\(-1\) and the convention that exponent zero gives one.

For the latter claim, on a prime, split and nonsplit
traces with discriminant nonzero parametrize inverse
pairs in cyclic groups of order \(m=p-1,p+1\)
respectively, omitting \(\pm1\). Their products are
\[
 U_m=(-1)^{(m/2-1)d}\chi_q(m/2).
\]
Use a complex primitive \(m\)-th root before reduction.
The product is that of
\(\sin(\pi qj/m)/\sin(\pi j/m)\) for \(1\le j<m/2\).
It vanishes for \(q\mid m\), and otherwise the absolute
values permute. The sign exponent is
\(\sum_j\lfloor qj/m\rfloor=(m/2-1)d-
\sum_{i=1}^d\lfloor mi/q\rfloor\) by counting lattice
points. The last sum gives the sign of \(\chi_q(m/2)\)
by Gauss's lemma.

Let \(W_\delta\) restrict to Jacobi sign
\((\frac{4-x^2}{n})=\delta\). For every other prime
power, the count of positive signs is odd and that of
negative signs even, by pairing \(x,-x\) and retaining
zero. On an unmarked component, if \(e\) is odd,
\(W_\delta=U_{p-\delta\chi_p(-1)}\bmod p^e\).
For even \(e\), the positive mask yields the product
of the two signs and the negative one gives 1.
These are self-inverse. On marked components both
versions of the total product vanish, proving the
weighted formula.

For \(n=3\bmod4,\ n=1\bmod q,\ (n,6q)=1\), the
conditions \(W_-=0\bmod n,\ \gcd(W_+,n)=1\) characterize
odd powers of a single prime. Indeed all factors must
be marked. An even exponent lets a marked root enter
the positive mask by taking zero elsewhere. With two
odd exponents one can choose either sign at the other
prime, since both occur for \(p>3\). The remaining
single odd power must have base \(3\bmod4\) and
\(1\bmod q\), so all roots have negative sign and
lift. Testing perfect powers completes an exact but
expensive primality criterion.

### Reflection and sparse masks

Pairing \(x,-x\) gives the integral identity
\(\Psi_q(x)\Psi_q(-x)=(-1)^d\Psi_q(x^2-2)\)
by permuting the squared primitive roots and comparing
leading terms. The zero input is a unit. The negative
mask on the half interval has size
\[
 \frac14\left(\prod_{p^e\parallel n}p^{e-1}(p-2)
 -\prod_{p^e\parallel n}p^{e-1}
 \begin{cases}-\chi_p(-1)& e\text{ odd},\\ p-2&e\text{ even}.\end{cases}
 \right).
\]
This follows by counting \(y^2=4-x^2\) over each prime,
or equivalently using \(\sum_x\chi_p(x^2-4)=-1\).
Each principal prime hit survives, even in a clean
block product, by taking a root at that prime and zero
elsewhere. Arbitrary marked factors can be lost.

One can force a much sparser mask without improving
the search. For the three TF25 indices, \(d\) is odd.
Set \(G=(X+1)^2\Psi_q(X)\). Require the \(k\) symbols
\((\frac{1+jG(x)}{M})=1,\ 1\le j\le k\). At a prime
hit choose its root, and choose \(-1\) on all other
components. Every symbol is positive. At the hit prime
\(p>k\) these polynomials are pairwise coprime and
have odd degree, so every nonempty subset product is
nonsquare. Fixing the other coordinates, the indicator
is bounded above by the product of \((1\pm\chi_p)/2\)
with the appropriate signs, or vanishes. Expansion and
the Weil character bound give density at most
\(2^{-k}+k(d+2)/\sqrt p\). This bound assumes a hit.
The mask already uses the target polynomial and gives
no efficient enumeration of accepted inputs. The
[earlier short-probe bound](torsion_image.md) applies
to partial products since
\((D_q(x)-2)/(x-2)=\Psi_q(x)^2\) as a polynomial.
Its scope is the stated adaptive gcd model.

## Factoring with variable signed products

**Claim.** Computing \(W(n,q)\bmod n\) on general
inputs coprime to \(6q\), with a variable odd prime
\(q\) given in binary, is equivalent to integer factoring
under randomized expected polynomial-time reductions.
The same holds for \(Z_q(n)\). In one direction,
factor \(n\) and apply the local formulas by CRT.
In the other direction, strip 2 and 3, check primality
deterministically and split composites recursively.
A correct signed answer suffices at each oracle call.
The reduction does not require any hypothesis on primes
in arithmetic progressions.

### Different square classes

Suppose two distinct primes \(p,r\mid n\) give
\(A=(p^2-1)(r^2-1)\) nonsquare. Work for analysis
with \(D=24A<24n^2\). On units modulo \(D\) the
Jacobi symbol \(\chi(t)=(\frac{A}{t})\) is a
nonprincipal quadratic character. Its fundamental
discriminant divides \(4A\) and reduction on units
is surjective. Extend by zero on nonunits.
Exactly \(\varphi(D)/2\) integers in a full period
have sign \(-1\). Each has a prime divisor \(q\)
with \(\chi(q)=-1\). Counting multiples gives
\[
 \sum_{q\le D,\ \chi(q)=-1}1/q
 \ \ge\ \varphi(D)/(2D).
\]
These primes exceed 3. If \(q\mid n\), trial division
has succeeded. Otherwise \(W\) has opposite signs on
\(p,r\), so \(\gcd(W-1,n)\) is a proper factor.
Repeated prime powers are harmless.

Set \(B=2\,\mathrm{bitlength}(n)+5\). Select a uniform
bit length from 1 through \(B\), then a uniform integer
of that length. Skip composites and integers below 5.
Use a deterministic polynomial-time primality test for
the complexity argument. Each prime in the sum has
probability at least \(1/(Bq)\) per raw draw. Since
the \(i\)-th distinct prime factor of \(D\) is at least
\(i+1\), \(\varphi(D)/D\ge1/(\omega(D)+1)\ge1/(B+1)\).
Hence success is at least \(1/[2B(B+1)]\) per draw.
The procedure needs only \(n\), never \(p,r,D\).

An independent prime-researcher argument improves the
bound with a wider range. Extend the character on
units to a completely multiplicative sign \(f\) by
giving every prime dividing \(D\) sign \(+1\). Splitting
off all powers of those primes and using cancellation
in complete periods gives
\[
 \left|\sum_{a\le X}f(a)\right|
 \le\sum_{d\le X,\ \ell\mid d\Rightarrow\ell\mid D}
        \min(D,X/d)
 \le\sqrt{DX}\prod_{\ell\mid D}(1-\ell^{-1/2})^{-1}
 \le 8D^{3/4}\sqrt X .
\]
Here \(\ell\) ranges over primes. Each factor from 7
onward is at most \(\ell^{1/4}\), and the first three
cost a combined factor below 8 after normalization.
Take \(X=\lceil256D^{3/2}\rceil\). At least \(X/4\)
integers have negative sign. The reciprocal prime sum
up to \(X\) is therefore at least \(1/4\). The same
sampler at \(B=3\,\mathrm{bitlength}(n)+15\) succeeds
with probability at least \(1/(4B)\) per raw draw.
This includes the cost in draws of sampling composites.
Only \(O(\log B)\) expected oracle calls per successful
split are needed in this case, since the prime fraction
in bit bin \(j\) is \(O(1/j)\) by the elementary
central-binomial-coefficient bound.

### Common square class

If all \(p^2-1\) have the same squarefree part \(D_0\),
each \(p\) is the first coordinate of a positive
solution of \(x^2-D_0 y^2=1\). All such coordinates
are \(T_m(u)\) for the smallest one \(u>1\), with
\(T_m\) the Chebyshev polynomial of the first kind.
This follows by dividing the positive norm-one units
in \(\mathbb Z[\sqrt{D_0}]\) by powers of the least
one. A prime coordinate forces \(m\) a power of two.
An odd factor \(b>1\) would make \(T_{m/b}(u)>1\)
a proper divisor by the odd polynomial \(T_b\).

Let \(s\) be the smallest prime factor. Then all primes
are \(T_{m_i}(s)\) with \(m_i\) powers of two, including
1. For multiplicities \(e_i\) set \(H=\sum e_i\),
\(K=\sum e_i m_i\). Since \(T_m(s)\ge s^m\) by the
doubling recurrence, \(H\le K\le\lfloor\log_2 n\rfloor\).
With \(\alpha=s+\sqrt{s^2-1}\), use
\(\alpha^m\le2T_m(s)\le(\alpha+\alpha^{-1})^m\) to get
\[
 2s-1<\alpha\le(2^H n)^{1/K}\le2s.
\]
Enumerate the polynomially many \(H,K\) and take exact
ceiling roots. For even ceilings take the gcd of their
halves with \(n\). The least result above one equals
\(s\) under the promise, including arbitrary powers
and skipped indices. On an arbitrary composite use
any proper factor found by this pass, then use random
sign splitting if needed. Every returned factor is
verified by division. This completes the reduction
without needing to decide which promise holds.

A second option under the common-class promise is that
\(s-1\mid n-1\), since \(T_2(x)=2x^2-1\) fixes 1.
Every larger prime has strictly greater \(v_2(p-1)\).
At the level of the \(n-1\) powering ladder with
exponent valuation \(v_2(s-1)\), every unit is killed
at \(s\) and at most half are killed at a larger prime.
A random unit thus gives a split with probability at
least \(1/2\) when there are two distinct primes.

The theorem concerns recovering the **signed residue**.
It leaves open the cost of a zero-only answer, a fixed
index, a restricted progression or an algorithm that
uses the particular factored description of a block.
It gives no lower bound on factoring complexity.

## Dyadic products and the actual Lucas chain

Use \(M=2^{r+2}\), \(r\ge1\), with minimal trace
polynomial \(D_{2^r}\). For
\(v=\max(v_2(p-1),v_2(p+1))\), write \(Z_r\)
for its full product. Locally modulo \(p^e\),
\[
 Z_r(n)=
 \begin{cases}
  0&v\ge r+2,\\
  \left((-1)^{2^{r-1}}2^{1+2^{v-1}}\right)^n&v<r+2 .
 \end{cases}
\]
At \(p\) reduce the real cyclotomic norm of
\(D_p(a)-a=\zeta^{-p}(\zeta^{p-1}-1)(\zeta^{p+1}-1)\).
For \(M\nmid j\), the full norm of \(1-\zeta^j\)
is \(2^{2^{v_2(j)}}\), by evaluating the smaller
dyadic cyclotomic polynomial at 1 with multiplicity.
The real norm has square equal to the full norm.
Pairing \(a,-a\) gives a negative factor for each
pair, fixing the sign. The same lift as before applies.
For \(r\ge2\), \(Z_r(Z_{r+1}-Z_r)=0\), and
\((Z_{r+1}-Z_r)2^{-n(1+2^{r+1})}\) is precisely the
CRT indicator of \(v=r+2\).

For the [TF28 family](jacobi_order.md) write
\(N=k2^t-1\), \(t=332192807,\ k\le2^{28}\),
\(k=3,6\bmod9\). The exponent of 3 in \(N+1\)
is one. The [divisor exclusion](conic_divisor.md)
therefore applies with \(S=83065262\). At \(r=S-2\)
the norm is zero on primes and a unit on composites.

The [actual parameter](dyadic.py) is \(P=2Q-2\)
for the least odd prime \(Q\) with negative Jacobi
symbol, stopping on any factor. On a prime \(N\)
the two symbols for \(P+2=2Q\) and \(P-2=2(Q-2)\)
are respectively negative and positive by minimality
and \(N=7\bmod8\). A root \(z\) of \(z+z^{-1}=P\)
therefore has norm one in the quadratic extension.
Since \((z+1)^2/z=P+2\) and
\((z+1)^{N+1}=P+2\), we get
\(z^{(N+1)/2}=-1\). Its order has exact two-part
\(2^{t+v_2(k)}\). A zero of \(D_{2^r}(D_j(P))\)
requires and suffices that \(z^{j2^r}\) have order
four, namely
\[
 v_2(j)+r=t+v_2(k)-2,\qquad
 \operatorname{oddpart}(\operatorname{ord}z)\mid j.
\]
The prefix needs at least \(249127545\) doublings
at this level and the suffix \(83065260\). In a
formal polynomial circuit starting from \(P\) the
same bound on multiplication depth follows from
degree. This argument is specific to the composition
and the fixed starting parameter. It leaves other
witness-generation methods open.

## Measurements and price

~~~sh
/usr/bin/time -l nice -n 15 python3 -B trace_norm.py
/usr/bin/time -l nice -n 15 python3 -B trace_jet.py
/usr/bin/time -l nice -n 15 python3 -B trace_dyadic.py
/usr/bin/time -l nice -n 15 python3 -B trace_split.py
~~~

The [jet checks](trace_jet.py) matched the polynomial
lift, conjugate formulas and direct local inversion for
282 prime powers and 1,131 conjugates. They checked
248 lifted roots individually. Omitting regular terms
failed 276 times. The [product checks](trace_norm.py)
matched 1,373 inputs, 2,185 local components, 1,140
prime torus products and 3,840 unmarked mask signs.
The negative mask lost some marked prime-power content
in 88 inputs on the general grid. All 54 progression
criteria agreed, with 36 passes. Independent direct
recurrences from the two prime-researcher reviews
checked 1,458 local odd-index products including
\(q=3\), 2,024 local dyadic products and 435 local
masked products on overlapping grids.

All methods screened all 40 positions in nine reused
blocks. Verify in the common fixed order through the
first true hit per block. All retained the 11 primes,
yielding six first proofs and six independent replays.
Comparison times include candidate setup and any
required trial-prime setup. Factor labels used only
for validation are outside the timer. Each product
screen stops at the first nonunit per candidate.

| Method | Kernel calls | Composites kept | Lucas paths | Total ms |
| --- | ---: | ---: | ---: | ---: |
| Uniform order | 0 | 29 | 17 | 0.316 |
| TF97 | 0 | 2 | 7 | 0.308 |
| Full product | 1,577,686 | 9 | 11 | 755.35 |
| Reflection | 792,238 | 9 | 11 | 511.48 |
| Negative mask, binary kernel | 230,005 | 9 | 11 | 979.25 |
| Negative mask, linear kernel | 230,005 | 9 | 11 | 832.75 |
| Factor-assisted diagnostic | 0 | 9 | 11 | 0.353 |

Untruncated layers contained 2,369,880, 1,184,920 and
399,130 evaluations respectively. The masks still
inspected 792,284 positions with early stopping.
The complete census yield enrichment versus uniform
was \(40/20=2\) for the product and \(40/13=3.077\)
for TF97. These are arithmetic controls on reused
data. No new ranking, extrapolated enrichment or
sampling confidence interval follows.

The [dyadic checks](trace_dyadic.py) matched 4,088
products, 7,136 prime-power components including 800
repeats and 3,066 differences with 77 nontrivial
idempotents. The eight TF64 controls included six
primes. All 62 composition splits and 4,140 order
checks matched, including 202 zeros.

The [factoring controls](trace_split.py) covered 802
composites with 121 repeated cases. Of 993 distinct
factor pairs across inputs, three shared a square
class. Each of the other 990 had opposite nonzero signs
at some prime \(q\le41\) coprime to the input. All
67 small literal splits succeeded. Through 257, the
smallest exact masses including immediate trial factors
were \(23/1856\) and \(23/3264\) for the two samplers.
All 25 common-class inputs and 12 extra chain cases
passed, the largest prime being 708158977. Small first
indices here give no uniform constant cutoff.

Apple M4, Python 3.14.6, NumPy, one low-priority core.
The four runs used 4.03, 1.35, 1.72 and 0.45 seconds
wall and 3.90, 0.93, 0.60 and 0.33 seconds CPU.
Including the initial narrower split run gives 8.33
wall and 6.25 CPU seconds, peak RSS below 37 MiB,
plus development and independent checks. Timings
are single observations sensitive to scheduling.

The 521-bit TF25 construction still has more than
\(2^{170868545}\) disjoint blocks, contamination below
\(1.126\cdot10^{-141}\), and conditional 98.8846%
through capacity 20. The 32-bit version retains more
than \(2^{170868555}\) blocks with contamination bounded
by 0.339918 and conditional 55.46%. Both require all
selection and recovery in 203.32 days after the prior
reserves, generation allowance, proof and independent
replay. Even a half scan of one prime position exceeds
\(10^{99999998}\) inputs. A full-block scan is larger.
The estimates assume the [previous prime-count
model](torsion_image.md) and an affordable evaluator.

At 6.6899224 ms per large product the TF28 composition
floor is 25.721575 days versus 25.721589 days per
budgeted path. This caps the gain from omitting the
short overhead at \(1.000000536\times\) on that chain.
After 4,447 proved exclusions, 5,174,685 positions
remain unresolved. Preserving the modeled prime count
gives 4,613,208 tests and one replay, or **324,870.82
T4-years for 50%**. At unchanged survivor density
it is 325,150.04. These are conditional calculations
using short historical timings. A doubled product
cost doubles the projection. The [density scenarios
and proof budget](jacobi_order.md) still apply.
