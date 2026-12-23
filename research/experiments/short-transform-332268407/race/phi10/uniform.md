# An order criterion for the fifth and tenth cyclotomic polynomials

Let \(M=2^{20}\), \(2\le B<2^{84}\), \(2\mid B\)
and \(X=B^M\). A second range permits \(M=16\) when
\(16\mid B,\ 16\le B<2^{34}\). For either sign put
\[
 N=X^4+\sigma X^3+X^2+\sigma X+1 .
\]
**If even one prime divisor of \(N\) is \(1\bmod X\), then \(N\)
is prime.** Indeed a proper such divisor would have a complement
also congruent to 1 and start the descent below. The converse
follows from \(X\mid N-1\). For discovery
use \(\sigma=-1\), giving \(\Phi_{10}(X)\). With the plus sign
\(\Phi_5(B)\) already divides \(\Phi_5(B^M)\), since raising a
primitive fifth root to \(M\) preserves its order.

Each of the 8,214,570 archived bases is a product of four distinct
even [axis values](paired/summary.json) coprime to 3, and the largest
product has 83 bits. The theorem covers all **4,574,488 survivors**
of the 44-bit screen. The [previous size criterion](criteria.json)
covered 1,725,473. The other 2,849,015 can now use the same test
without a per-base recurrence sieve. Previous individual checks
already handled some of these cases.

## Certificate

Let \(R=\operatorname{rad}(B)\). From any supplied residue \(w\)
compute \(H=w^{X/R}\bmod N\). Require
\[
 H^{R/2}\equiv-1\bmod N,\qquad
 \gcd\left(N,\prod_{\substack{p\mid R\\p\ {\rm odd\ prime}}}
                  (H^{R/(2p)}+1)\right)=1.
\]
At each prime \(q\mid N\) the first check forces the order of \(w\)
to divide \(X\) with full 2-part. For each odd \(p\mid R\), if
\(w^{X/p}=1\bmod q\) then \(H^{R/(2p)}\) is 1 or −1, and its
\(p\)-th power is −1. This forces −1, contrary to the gcd. Thus
the order is exactly \(X\), forcing \(X\mid q-1\). Conversely a
prime \(N\) has a cyclic group of order divisible by \(X\), so
a witness exists. A failed witness is inconclusive. The first
check uses the entire modulus, including any repeated factors.
For example, 2 has order 4 modulo 5 but its square differs from
\(-1\) modulo 25.

For these two ranges only, the gcd above can be replaced by requiring
the product to be **nonzero modulo N**. If it is nonzero, some prime
power \(q^e\parallel N\) fails to divide it. At this prime power
all odd-component terms are nonzero. The sign implies that
\(H^{R/(2p)}\) has p-th power −1. If it were −1 modulo q, it
would also be −1 modulo \(q^e\) because the derivative at −1
is p, a unit since \(p\mid B\) and \(N\equiv1\bmod B\).
Thus the order at q is X, which suffices by the stronger implication.
The product must be reduced modulo the entire N. A failed product
can still require another witness at a prime.

The function **verify_tenth** in the [reference verifier](uniform.py)
uses this comparison and checks the base and its factorization first.
The general **full_order** function retains the gcd for other moduli.
The input restrictions matter. For example, 32 has order 4 at both
prime factors of 205.

At the smallest base \(B=713374297265545983033344\), \(N\) has
100,048,065 digits. Generating \(w=a^{(N-1)/X}\bmod N\) takes
**249,264,358 squarings** by ordinary binary powering. Verifying a
supplied \(w\) needs **83,088,092 squarings** before the short radical
checks. These counts are exponent lengths minus one, excluding extra
multiplications. Together they equal the 332,352,450 squarings in
the [existing direct schedule](criteria.json). Finding a witness
cheaply remains open.

## Necessary recurrence

Suppose \(N=(Xu+1)(Xv+1)\), \(1\le u\le v\). The [original
descent](PROOF.md) gives \(u+v=kX+\sigma\) and
\(uv=X^2+\sigma X+1-k\), with \(k\ge3\) and \(X>u\).
Indeed \(k=1\) gives an impossible product, \(k=2\) has discriminant
5, and the product bounds \(u\le X\). The pair solves
\[
 X^2+u^2-kXu+\sigma(X-u)+1-k=0 .
\]
The diagonal value is strictly negative. Replacing the larger
coordinate by its other integral root puts it below the smaller
one. A negative new coordinate would make the old one at least
\(k\) and their product at most \(-k\), whereas the product is
\(w^2\pm w+1-k>-k\) for retained positive coordinate \(w\).
Hence descent ends on an axis.

Reversing the swaps, interchanging the coordinates for the other
sign, and using the symmetry \((x,y)\mapsto(-y,-x)\) as in the
original proof, the necessary condition for either sign is
\[
 |W_j(t)|=X,\qquad j\ge2,\quad t\ge1\ \text{or}\ t\le-2,\qquad
 k=t^2+t+1,
\]
\[
 W_0=0,\quad W_1=-t,\quad W_{i+1}=1-kW_i-W_{i-1}.
\]
Write \(U_i=(-1)^iW_i\). Starting with
\(|W_2|=|kt+1|\ge(k-1)|t|\), induction gives
\[
 |t|(k-1)^{j-1}\le X<2^{84M},\qquad j\le84M<2^{27}.
 \tag{1}
\]
We first use \(M=2^{20}\). The smaller exponent is treated below.
Let the matrix advancing
\((W_i,W_{i+1},1)^T\) be
\[
 A=\begin{pmatrix}0&1&0\\-1&-k&1\\0&0&1\end{pmatrix}.
\]

## Indices divisible by four

Take \(j=4r\). At \(k=0\) the update has fourth power the identity.
Hence \(A^4=I+kD\) with integral \(D\), so \(k\mid W_{4r}\).
Each prime \(p\mid k\) divides \(B\). For \(p\ne3\), the value \(t\)
has order 3 modulo \(p\), so \(p\equiv1\bmod3\) and \(p\ge7\).
The first coordinate of \(D(0,-t,1)^T\) equals
\(W_4/k=k^2t+k-2t-1\), a unit modulo \(p\) by
\((2t+1)^2=4k-3\).

In \((I+kD)^r\) the linear term in that coordinate has valuation
\(v_p(k)+v_p(r)\). Every term of index \(i\ge2\) exceeds it by at
least \(i-1-v_p(i)>0\), using \(i\binom ri=r\binom{r-1}{i-1}\).
Thus for \(p\ne3\), putting \(g=\gcd(3,k)\) and using
\(v_3(k)=1\) when \(3\mid k\) by \(t=1+3b\), we have
\[
 v_p(X)=v_p(k)+v_p(r),\qquad (k/g)e=a^M,\quad
 e=\prod_{p\mid k/g}p^{v_p(r)},\quad a=\prod_{p\mid k/g}p^{v_p(B)} .
\]
When \(k>3\), \(a\ge7\). Using \(7^5>2^{14}\) and (1) gives
\(k-1\ge7^M/(2r)>2^{11M/4}\). For \(r\ge8\) the lower bound in
(1) exceeds \(2^{84M}\). Since \(e\mid r\) has only primes at least
seven, \(e=1\) or \(r=e=7\). For \(k=3\) we have \(e=1\) for any r.

If \(e=1\), then \(g=3\) since k lies strictly between consecutive
squares. Thus \(k\equiv3\bmod8\), giving \(t\equiv1,6\bmod8\).
For these two t the sequence modulo eight repeats from the start
after six steps, and \(W_4,W_8\) equal 3 and 4 in some order.
This excludes \(3\nmid j\). Multiples of three are excluded in
the next section independently of this case.

If \(e=7\), then \(k\equiv g/7\bmod32\). For \(g=1\) the two
roots modulo eight are \(t=2,5\), and \(W_{28}=4,7\bmod8\).
For \(g=3\) the two roots modulo 32 are \(t=11,20\), and
\(W_{28}=5,16\bmod32\). Each contradicts \(32\mid X\).

## Indices divisible by three

For \(j=3h\), \(W_j(0)=W_j(-1)=0\), with derivative \(-h\)
at both points. Indeed at either specialization \(k=1,\ A^3=I\).
Differentiate \((A^3)^h\) there. The derivative of the starting
vector contributes zero to coordinate one and \(W'_3=-1\) at
both points.

For each \(z\in\{|t|,|t+1|\}\), factor the corresponding linear
term from \(W_j\). The quotient at the root is \(-h\). At any
prime \(p\mid z\) with \(v_p(z)>v_p(h)\), the quotient therefore
has valuation exactly \(v_p(h)\), giving
\(v_p(z)=M v_p(B)-v_p(h)\). For the other primes use
\(v_p(z)\le v_p(h)\). Combining these gives
\[
 z=a^M u/v,\qquad u,v>0,\qquad uv\mid h,\qquad a\mid B .
\]
Each prime of \(a\) divides \(z\). At \(j=3\) these consecutive
positive integers would be exact \(M\)-th powers, an impossibility.
For \(j\ge6\), (1) bounds the smaller integer to the power \(2j-1\)
by \(X\), and the larger is at most twice the smaller. Thus for
both values \(a^M\le2h\,2^{84M/11}<256^M\). Distinct bases
would have ratio of \(M\)-th powers at least
\((1+1/256)^M\ge2^{4096}>2h^2\). Yet the two \(z\)'s allow a
ratio at most \(2h^2\) including the corrections.

Consequently both bases are 1 by coprimality, so \(|t|,|t+1|\le h\).
This gives \(k\le h^2+1\) and \(v_2(W_j)<140\) by the formulas
below, contradicting \(2^M\mid X\).
\[
 v_2(W_j)=
 \begin{cases}
 v_2(k-1)& j=3r,\ r\ {\rm odd},\\
 v_2(k^2-1)+v_2(r)&j=6r .
 \end{cases}
\]
Put \(L_0=0,L_1=1,L_{n+1}=kL_n-L_{n-1}\) and
\(D_{2n+1}=L_{n+1}-L_n\). The [recurrence factorizations](PROOF.md)
give \(U_{2n}=L_n(U_{n+1}-U_{n-1})\) and
\(U_{2n+1}=D_{2n+1}(U_{n+1}+U_n)\). For \(3\mid j\) the
parenthesized terms are odd by the parity pattern \(0,t,t+1\).
With \(T=k^3-3k\equiv2\bmod4\), \(L_{3r}(k)=(k^2-1)L_r(T)\)
and \(D_{3r}(k)=(k-1)D_r(T)\) for odd \(r\) in the second identity.
Here \(D_r(T)\) is odd and \(v_2(L_r(T))=v_2(r)\) by repeated
doubling, since every trace at \(T\) is 2 modulo 4.

## All remaining indices

Write \(j=3h+\delta\), \(\delta=\pm1\), and set
\(z=t+(1-\delta)/2\). Then \(W_j=zP(z)\) with integral
\(P\) and \(c=P(0)=h-\delta\). At \(t=0\) the sequence is
\(0,0,1\) periodically. Differentiating the update gives
\(W'_{3h+1}(0)=h-1\), since \(W'_1(0)=-1\) and the same
three-step matrix derivative adds 1 per block. This holds also
for negative \(h\) by invertibility. The case \(\delta=-1\)
follows from \(W_{-i}(t)=W_i(-1-t)\) by reversing the recurrence.

Reduction modulo 2 forces \(z\) even. Subtract the constant
solution \(1/(k+2)\), which has odd denominator. On consecutive
centered terms the update is
\(T=\left(\begin{smallmatrix}0&1\\-1&-k\end{smallmatrix}\right)\).
Then \(T^3-I=(k-1)((k+1)T+I)\). Squaring once gives
\(T^6\equiv I\bmod 2(k-1)\) and twice gives
\(T^{12}\equiv I\bmod 4(k-1)\) in the 2-adic integers.
For odd \(j\) use \(j\equiv\pm1\bmod6\) and
\(W_1=-t,\ W_{-1}=1+t\). For even \(j\) use
\(j\equiv\pm2\bmod12\) and
\(W_2=(t+1)(t^2+1),\ W_{-2}=-t(t^2+2t+2)\).
Since \(v_2(k-1)=v_2(z)\), we get
\[
 v_2(W_j)=v_2(z)+[j\ {\rm even}],\qquad 2^{M-1}\mid z.
\]
Now \(|t|,|t+1|\ge2^{M-2}\), so (1) forces \(j\le42\)
and \(1\le c\le15\).

The gcd of \(|z|\) and \(|P(z)|\) divides \(c\). Allocate each
prime power in \(X\) to the factor containing its larger valuation,
resolving ties arbitrarily. The smaller valuation supplies a correction.
In particular
\[
 |P(z)|=a^M u/v,\qquad u,v>0,\quad uv\mid c,\quad a\mid B,\quad
 a\ {\rm odd}.
\]
The full 2-power is allocated to \(z\). Every odd \(a\) satisfies
\(a^M\equiv1\bmod2^{22}\) by repeated squaring. Also
\(P(z)\equiv c\bmod2^{M-1}\). Thus \(u\equiv\pm cv\bmod2^{22}\).
As \(u+cv\le15+15^2\), only equality \(u=cv\) with positive
sign is possible. Hence \(P(z)=ca^M\), forcing
\(2^{M-1}\mid c(a^M-1)\).
For odd \(1<a<2^{84}\),
\(v_2(a^M-1)=v_2(a^2-1)+19<187\). This forces \(a=1\),
whereas (1) gives \(|W_j|/|z|>15\). This ends the descent.

## The reduced range

Let \(M=16,\ 16\mid B,\ 16\le B<2^{34}\). Then \(2^{64}\mid X\),
\(X<2^{544}\), \(j\le544\). Write \(z_0=\min(|t|,|t+1|)\),
\(z_1=z_0+1\). The growth bound gives \(z_0^{2j-1}\le X\).

* When \(3\mid j\), the argument for \(j=3\) still applies.
  At \(j=6\) the two consecutive values are \(a_i^{16}u_i/v_i\)
  from the derivative argument. Each correction \(u_iv_i\mid2\)
  uses only primes dividing the corresponding value. Therefore the
  product of the two corrections divides 2. We have
  \(a_i^{16}\le 2z_1<2^{544/11+2}<10^{16}\).
  Distinct bases would give a ratio of powers at least
  \((9/8)^{16}>4\), whereas the ratio of the consecutive values
  and both corrections together give at most four. Equal bases are
  1 by coprimality, so \(k=3\) and \(v_2(W_6)=3\).
  For odd \(j\ge9\) divisible by three, \(v_2(W_j)\le\log_2 z_1<34\).
  For even such \(j\ge12\), \(z_0<2^{24}\) and \(k+1<2^{49}\).
  One of \(k-1,k+1\) has valuation one. Hence the triple-index formula
  gives \(v_2(W_j)<1+49+7=57\). All contradict \(2^{64}\mid X\).
* When \(4\mid j\), \(r=j/4\le136\). If \(k>3\) then
  \(k-1\ge7^{16}/272\). Since \((7^{16}/272)^{15}>2^{544}\),
  we must have \(r\le3\). Therefore \(e=1\), also true for \(k=3\).
  The same period-six check excludes the remaining indices.
* Otherwise the linear-factor valuation gives \(2^{63}\mid z\)
  and \(z_0\ge2^{62}\). Thus \(62(2j-1)<544\), leaving only
  \(j=2\). Then \(|W_2|=|t+1|(t^2+1)\) forces t odd,
  \(v_2(t+1)\ge63\), and \(t^2+1=2a^{16}\) since the two factors
  share no odd prime. Here \(1\le a\le B\). For \(a>1\) this gives
  \(v_2(a^{16}-1)=v_2(t+1)\ge63\), yet repeated doubling gives
  \(v_2(a-1)+v_2(a+1)+3\le1+34+3=38\).
  The case \(a=1\) gives \(|t|=1\), also impossible.

## Reproduction

The [checks](check_uniform.py) compare both specializations and
derivatives at 502 positions. They verify 8,848 triple-index
valuations, 9,576 valuations at primes dividing \(k\) and 6,557
linear-factor valuations. Explicit orders at all prime factors of
small moduli agreed with 1,600 witness decisions. Independent
FLINT primality tests on 240 smaller-power analogues found 17
primes, all with valid witnesses. Five further primes with \(3\mid B\)
passed the reduced verifier, including two requiring another witness
after base 11. The reduced proof requires \(M=16,\ 16\mid B,\ B<2^{34}\).
[Counts and exponent lengths](uniform.json)

Run from this directory. The first command rechecks the earlier
counts and the second checks the new bound and the 44-bit ledger.

    rtk proxy nice -n 19 python3 -B criteria.py
    rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B check_uniform.py
