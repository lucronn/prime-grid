# The first norm layer from divisor moments and two traces

Write \(C_0,U_0\) for the raw and unitary counts in the
[first layer](proth_diffusion_fareyphase.md). Both count unordered
divisor pairs of \(n\) whose two members are three modulo four.
For \(U_0\) the two members must also be coprime.
Put \(\sigma_j(n)=\sum_{d\mid n}d^j\),
\(R_j(n)=\#\{x\bmod n:x^j=1\bmod n\}\) and
\(P=[\omega(n)=1]\), the indicator of a single distinct prime factor.

For **nonsquare \(n>1,\ n\equiv1\bmod16\)** the identities are
\[
 \boxed{\begin{aligned}
 C_0&\equiv(\sigma_2(n)-\sigma_1(n))/4&&\pmod4,\\
 U_0&\equiv\varphi(n)/4\equiv R_8(n)/4&&\pmod2,\\
 P&\equiv(R_8(n)-R_4(n))/4&&\pmod2 .
 \end{aligned}}
\]
At \(n\equiv1\bmod8\) the first identity still holds modulo two
and the others hold as written. A pair below shows that **all**
divisor moments modulo 500, the low 362 bits of \(n\) and the
listed cyclotomic substitutions together can give identical answers
for opposite first-layer bits. The trace formula that works directly
has dimension above \(2^{332\,192\,806}\) at prize size.
[Standalone replay](proth_diffusion_fareyfirst.py)

## Why the single-prime-factor indicator suffices here

For the [target pool](proth_diffusion_fareypool.md) take
\(n=1+58S^2,\ S=2^u s,\ u=166\,096\,403\),
\(s=3073+6i,\ 0\le i<2^{26}\).
Then \(n\equiv2\bmod3\) is nonsquare. If \(n=p^e\), the exponent
is odd and \((p^e-1)/(p-1)\) is odd. Thus
\(\nu_2(p-1)=2u+1\). But \(n=1+29s^2 2^{2u+1}\) with
\(29s^2<2^{63}<2^{2u+1}\), so \(p>\sqrt n\). Hence \(e=1\).
This step matters for general inputs. For example \(17^3\) gives
\(P=1\) by the root counts despite being composite.

## Proof of the identities

For a divisor pair \(d,d'=n/d\), put
\(\epsilon=(-1)^{(d-1)/2}\). Since \(4\mid d-\epsilon\),
\[
      d(d+d'-2\epsilon)=(d-\epsilon)^2+n-1\equiv0\bmod16 .
\]
The analogous square identity is
\(d^2(d^2+d'^2-2)=(d^2-1)^2+n^2-1\equiv0\bmod16\).
The contribution to \(\sigma_2-\sigma_1\) is \(2-2\epsilon\)
modulo 16. Summing proves the raw formula. For \(n\equiv1\bmod8\)
use the same calculation modulo eight.

Write \(n=\prod p_i^{e_i}\). The unitary pairs come from partitions
of the maximal prime powers. If any \(p_i^{e_i}\equiv3\bmod4\),
exactly half the subsets have negative sign. Complementation pairs
them, giving \(2^{\omega(n)-2}\) unitary pairs of negative sign.
Otherwise there are none. Thus \(U_0\) is odd exactly for two
maximal prime powers both three modulo four.

For \(a=2,3\), cyclicity of units modulo odd prime powers and CRT give
\[
 \nu_2(\varphi(n))=\sum_i\nu_2(p_i-1),\qquad
 R_{2^a}(n)=2^{\sum_i \min(a,\nu_2(p_i-1))}.
\]
With one prime factor its exponent is odd and \(p_1\equiv1\bmod8\).
With two distinct primes, either both are three modulo four or the
two valuations sum to at least three. If both are three modulo four
then both exponents are odd, since their parities agree and \(n\)
is nonsquare. Three or more prime factors contribute at least three
to every valuation sum. Consequently \(\varphi\) and \(R_8\) are
four modulo eight exactly when \(U_0\) is odd, and \(R_4\) is four
modulo eight exactly in that case or the single-prime-factor case.
This proves both remaining identities.

## A small trace that loses the answer and a large trace that keeps it

In \((\mathbb Z/n)[X]/(X^m-1)\), substitution \(X\mapsto X^n\)
has matrix \(e_j\mapsto e_{nj\bmod m}\) on the monomial basis.
The trace counts \(\gcd(n-1,m)\) fixed basis vectors. For
\(m=2^a,\ a\le2u+1\) the **entire matrix is the identity**.
The same substitution is trivial in every cyclotomic quotient
of this algebra. A prime field permits the usual point count for
\(X^m=1\) by this substitution. At a composite modulus the
required root count multiplies the local counts, while the
displayed substitution uses their common exponent \(n\).
Even the full matrix at \(m=8\) thus misses the difference between
four and sixteen roots in the example below.

There is an exact class-group trace. Let
\(\mathcal O=\mathbb Z[\sqrt{-58}]\), \(A=\mathbb Z+n\mathcal O\)
and \(K=\ker(\operatorname{Pic}(A)\to\operatorname{Pic}(\mathcal O))\),
where the map extends invertible ideal classes. Then
\[
 K\simeq(\mathcal O/n\mathcal O)^\times/(\mathbb Z/n)^\times
       \simeq(\mathbb Z/n)^\times .
\]
For the first isomorphism send a unit residue \(v\) to the preimage
\(I_v\subset\mathcal O\) of \(v(\mathbb Z/n)\).
This extends to the unit ideal in \(\mathcal O\). Products satisfy
\(I_v I_w=I_{vw}\), since they agree modulo \(n\mathcal O\) and
\(I_v I_w\supset n I_v\mathcal O=n\mathcal O\).
Conversely scale any ideal \(J\) representing a kernel class to
have \(J\mathcal O=\mathcal O\), and let \(J'\) be its inverse.
Both lie between \(n\mathcal O\) and \(\mathcal O\).
Modulo each \(p^e\parallel n\) some product of elements of \(J,J'\)
must be a scalar unit since \(JJ'=A\). Combine these choices by
CRT to get a unit \(v\) from \(J\) and a unit \(w\) from \(J'\)
modulo \(n\mathcal O\). Multiplication by \(w\) sends every element
of \(J\) into the scalars, proving \(J=I_v\).
Equivalent normalized ideals differ only by an \(\mathcal O\)-unit,
necessarily \(\pm1\). This proves the scalar quotient description.

For the second isomorphism, \((58S)^2\equiv-58\bmod n\).
Evaluation at \(\pm58S\) splits the ring into two copies of
\(\mathbb Z/n\), since the difference of these roots is a unit.
Quotienting the units by diagonal scalars amounts to taking their
ratio. On the complex vector space with basis \(e_x,\ x\in K\),
the operator \(e_x\mapsto e_{x^{j+1}}\) now has trace \(R_j(n)\).

Directly visiting that basis takes \(\varphi(n)\) steps. In order
of increasing primes \(p_i\ge i+1\), so
\(\varphi(n)/n\ge1/(\omega(n)+1)\).
At the target \(2^{2u+29}<n<2^{2u+64}\) and
\(\omega(n)+1<2^{29}\), proving the dimension bound.
An implicit evaluation of these traces remains open.
If \(U_0\) is odd, both prime powers have primes three modulo four,
so every eighth root already squares to one. Either root outside
\(\{1,-1\}\) gives a proper factor by \(\gcd(x-1,n)\).

## Opposite first layers with equal moments

Take the same exponent \(u=179\) on the following two labels.
In each case \(n=pq\) with \(q=n/p\). The replay proves primality
of both factors using FLINT and checks both are above \(2^{17}\).

| \(i\) | \(s\) | \(p\) | \(p,q\bmod8\) | \(R_4,R_8\) | \(C_0,U_0\) |
|---:|---:|---:|---:|---:|---:|
| 58,017,818 | 348,109,981 | 154,579 | 3,3 | 4,4 | 1,1 |
| 58,631,616 | 351,792,769 | 145,829 | 5,5 | 16,16 | 0,0 |

The numbers are 421 bits and their difference has valuation 362.
For both, \(p,q\equiv79,87\bmod125\) respectively.
Thus \(\sigma_j=(1+p^j)(1+q^j)\) agrees modulo 125 for all
\(j\ge0\), and both values are zero modulo four. CRT gives
agreement modulo 500 for every \(j\), including \(j=0\).
A direct check over 100 consecutive exponents covers a period
because all factors are coprime to 500 and
\(\operatorname{lcm}(\varphi(4),\varphi(125))=100\).
In particular all moments modulo five alone fail to recover the
[first count modulo five](proth_diffusion_fareydepth.md).
This comparison concerns the specified data on the variable-size
family. It gives no collision at the single prize exponent.

## Higher precision from positive divisor powers

For \(K\ge2\), the minimum degree of a rational polynomial \(P_K\)
with zero constant satisfying
\[
            P_K(d)\equiv[d\equiv3\bmod4]\pmod {2^K}
            \quad\text{for all positive odd }d
\]
is \(m=K+[K\text{ even}]\). Congruence means that the difference
has two-adic valuation at least \(K\).
This is a pointwise minimum. Complementary pairing gives the
shorter low-precision identity at the start of this note.

Put \(x=(d-1)/2\) and
\[
 W_K(d)=\sum_{j=1}^{K}(-1)^{j+1}2^{j-1}\binom{x}{j},\qquad
 P_K(d)=W_K(d)-W_K(0)\prod_{r=0}^{m-1}\left(1-\frac{d}{2r+1}\right).
\]
The binomial expansion of \((1-(-1)^x)/2\) shows that \(W_K\)
has the requested values. At \(d=0\) its term of index \(j\)
is \(-(2j-1)!!/(2\cdot j!)\), of valuation \(-1-\nu_2(j!)\).
For even \(K\) the last term
uniquely has the lowest valuation. For odd \(K\ge3\) exactly
the last two terms have that valuation and their leading bits
cancel. The product in \(P_K\) has valuation at least
\(m+\nu_2(m!)\) on odd inputs, by divisibility of a product of
\(m\) consecutive integers by \(m!\). Thus the correction vanishes
modulo \(2^K\) in either case and \(P_K(0)=0\).

For minimality, the \(K\)-th forward difference in \(x\) of
the indicator at zero is \((-1)^{K+1}2^{K-1}\), so degree at
least \(K\) is required. If a degree-\(K\) polynomial works,
its difference from \(W_K\) has coefficients divisible by \(2^K\)
in the basis \(\binom{x}j\), since these coefficients are forward
differences. At \(d=0\) this difference has valuation at least
\(-\nu_2(K!)\), since
\(\nu_2(\binom{-1/2}j)=-j-\nu_2(j!)\). For even \(K\) this
cannot cancel \(W_K(0)\).

Taking \(K=k+1,\ v=1+\nu_2(K!)\), the coefficients of \(2^vP_K\)
have odd denominators. The sum
\[
 \sum_{j=1}^m [d^j](2^vP_K(d))\ \sigma_j(n)
           \equiv 2^{v+1} C_0\pmod {2^{K+v}}
\]
therefore gives \(C_0\bmod2^k\) from powers through \(k+2\).
Efficiently evaluating the moments themselves at target size is
the outstanding cost.

## Replay

The checks covered 482 nonsquares, including 133 primes and
two proper powers. There were 160 odd raw and 136 odd unitary
first counts. The higher-precision formulas passed 2,827 pointwise
and 5,302 summed checks for \(2\le K\le12\). The split quotient
at \(n=3713\) gave traces four and four by direct multiplication.
The collision search tested the two primes' label progressions,
then paired probable-prime cofactors by congruences and bit size.
The replay verifies the chosen pair directly.

The final one-thread low-priority M4 replay used 0.2693 internal
CPU seconds, 0.34 seconds elapsed, 0.31 user seconds, 0.02 system
seconds and 32,342,016 peak resident bytes. An earlier replay
used 0.2477 internal CPU seconds, and collision searches and
diagnostics were additional. GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_fareyfirst.py
~~~
