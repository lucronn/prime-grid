# A divisor restriction, a gap in periodic points and a real ratio of two counts

For the [quadratic interval](proth_diffusion_fareyintervalproduct.md) write
\[
 M=332192807,\quad J=2^{26},\quad k_i=29(3073+6i)^2,\quad
 n_i=1+2^M k_i,\quad 0\le i<J .
\]
Every multiplier satisfies \(2^{28}<k_i<2^{63}\). Two ways to distinguish
primes arise from squaring. The first counts periodic units and gives a
gap of over 22,700 bits. The second uses just 511 squarings to evaluate
one root predicate, and needs two global counts. The cost of computing
the statistic from the original interval is unresolved in both cases.
[Replay](proth_diffusion_fareyordersplit.py)

## A size restriction using the odd part of a divisor minus one

Let \(1<d<n_i\) divide \(n_i\), with \(d=1+2^a b\) and \(b\) odd.
Then \(n_i/d\) is the inverse of \(d\) modulo \(2^M\).
If \(a\ge M\) then \(d\) and the cofactor are both at least
\(1+2^M\), contradicting \(n_i<2^{2M}\). With \(M=ta+r\),
\(0\le r<a\), reduction using \(2^a b=-1\bmod d\) gives
\[
 d\mid b^t+(-1)^t k_i2^r,\qquad
 d\mid 2^{a-r}b^{t+1}+(-1)^{t+1}k_i .
\]
The second integer is odd. The first could vanish only at \(r=0\),
\(t\) odd, \(b^t=k_i\). Then \(t\mid M\), and \(t=1\) would force
\(d=n_i\). The smallest prime divisor of \(M\) is 31, checked by
division. Since \(29\mid k_i\), the remaining case would imply
\(k_i\ge29^{31}>2^{63}\).

Put \(\beta=\log_2 b\). Suppose \(a>\max(64,t\beta+1)\). The
first divisibility implies \(2^{a-1}<k_i2^r\), hence \(a-r<64\).
The second gives \(b2^{a-1}<2^{a-r}b^{t+1}\), so
\(a<t\beta+65\). The same final inequality holds for the omitted
range of \(a\). Thus \(a-65<M\beta/a\) and
\[
                     a\le65+\sqrt{M\log_2 b}.
\]
In particular \(b\le2^{63}\) implies \(a\le144730\), including
every \(d\) with \(d-1\mid n_i-1\). At \(b\le2^{640}\) the bound
is \(a\le461154\). The [suffix bound](suffix.md) covers arbitrary
proper divisors.

## Periodic units under squaring

For \(f(x)=x^2\bmod n\), a unit is periodic exactly when it has
odd order. Indeed \(f^j(x)=x\) is equivalent to its order dividing
\(2^j-1\) for some positive \(j\). On each odd prime power the unit
group is cyclic. The number of periodic units therefore equals
\[
 Y(n)=\operatorname{oddpart}(\varphi(n))
     =\prod_{p^e\parallel n}p^{e-1}b_p,\qquad
     p=1+2^{a_p}b_p,\quad b_p\text{ odd}.
\]
For prime \(n_i\) this is \(k_i<2^{63}\). For a composite \(n_i\)
it exceeds \(2^{22800}\).

To prove the latter claim, suppose \(Y(n_i)\le2^{22800}\). All
prime divisors are proper. For \(b_p=1\), primality forces \(a_p\)
to be a power of two, and the bound above gives \(a_p\le65\).
There are at most seven such primes. Every other \(b_p\) is at
least three, and \(3^{14386}>2^{22800}\). Thus the number
\(\omega\) of distinct prime divisors is at most 14,392.
Ordering them increasingly gives \(n_i/\varphi(n_i)\le\omega+1\).
Cauchy–Schwarz and \(\sum_p\log_2 b_p\le22800\) give
\[
\log_2 n_i
 \le 22800+\log_2(\omega+1)+65\omega+\sqrt{M\omega\cdot22800}
 <331117272<M .
\]
This contradicts the size of \(n_i\). In particular rounding
\(\sum_i k_i t_i/Y(n_i)\) for integer tags \(|t_i|\le2^{200}\)
would give the exact prime-tag sum. Every composite contributes
less than \(2^{-22537}\) in absolute value. Enumerating the image
of the squaring map until it stabilizes requires enormous state.

## Short finite depth with a real normalization

Here only the size of the cofactor is needed. Write \(A=\prod_{i\in I}n_i\)
for any subset of the labels. Set \(s=512,\ K=2^{s-1},\ B=2^{66}\)
and \(D=M-66\). Consider
\[
 R=\prod_{\substack{p^e\parallel A\\2^s\mid p-1}}
                 \left(1+\frac{Kp^e}{1+K2^D}\right).                  \tag{1}
\]
Such a prime \(p\) exceeds every nonzero multiplier difference and
therefore occurs in exactly one label \(n_i\). A label cannot be
a proper prime power. It is 2 modulo 3, which excludes even powers,
and an odd power of \(p\) would have \(v_2(p-1)=M\), making its
cube too large. Thus for a composite label \(p^e\) is a proper
divisor. Both it and its cofactor are 1 modulo \(2^s\). This gives
\(p^e<2^{M+63-s}\) and its relative increment in (1) is less than
\(2^{66+63-s}\).

Every prime label contributes, and its factor equals
\[
 1+Bk_i+\frac{1-Bk_i/K}{2^D+1/K}.
\]
The last term lies between zero and \(2^{-D}\). There are fewer
than \(2^{55}\) distinct primes in \(A\), since \(\log_2 A<J(M+63)\).
For \(Z_0=\prod_{i\in I,\ n_i\ {\rm prime}}(1+Bk_i)\), this yields
\[
 0\le\log(R/Z_0)<2^{55+66+63-512}+2^{26-D}<2^{-327},
\]
where the logarithm is natural. With at most two hits,
\(Z_0<2^{258}\) and \(R-Z_0<2^{-68}\). An approximation to \(R\)
with absolute error at most \(1/4\) therefore rounds to \(Z_0\).
At three or more hits \(R\ge Z_0>2^{282}\), so a saturated readout
at \(2^{258}\) suffices to flag those intervals.

With zero hits \(Z_0=1\). Otherwise \((Z_0-1)/B\) has low
base-\(B\) digit equal to the sum of the multipliers. The quotient
is their product in the two-hit case and zero for one hit.
Solving the quadratic and taking integer square roots of each
\(k_i/29\) recovers the labels. These immediately give the
[117-bit prime product](proth_diffusion_fareyintervalproduct.md)
by modular multiplication.

## Two counts on the original ring

The earlier [root lift](proth_divisor_lift.md) uses an unnormalized
count. To obtain (1) at a short depth with a deterministic error
bound, take all solutions \(x(x^K+1)=0\) in \(\mathbb Z/A\).
Each \(u=-x^K\) is idempotent, since at a prime power either \(x=0\)
or \(x^K=-1\). For an idempotent \(z\), define
\[
 h(z)=\#\{w:w=w^2=wz\}^{D},\qquad g(z)=\#\{y:y=zy\}.
\]
Thus \(h(z)\) counts \(D\) independently chosen supported idempotents.
The two counts are
\[
 C=\sum_x\sum_{e=e^2=eu} g(e)h(u-e),\qquad C_0=\sum_x h(u).
\]
At \(p^e\parallel A\) the zero root contributes one choice to both
counts. There are exactly \(K\) nonzero roots when \(2^s\mid p-1\),
and zero otherwise, by cyclicity. At each nonzero root the first
count has \(2^D+p^e\) choices, the second \(2^D\). CRT gives
\(R=C/C_0\) exactly, including repeated prime factors.

This description still uses global counts. Even on a single prime
label the probability that a uniformly drawn residue satisfies the
root equation is \((1+K)/n_i<2^{-M+484}\). Dense storage of the
full modulus alone takes at least 2,786,635,238,342,656 bytes.
Neither uniform sampling nor enumerating idempotents supplies an
affordable evaluator. The depth of the predicate measures work
at a single residue. A speedup for selecting a prime would require
computing the ratio on the compressed interval.

## Checks

The replay verifies both divisor congruences and 80 low bits of
the complementary inverse for 51 actual small divisors of the first
64 labels at the target exponent. It enumerates the stable unit
image for 82 small moduli and both integer counts directly for 492
modulus-depth pairs, 153 of which have active components. All match
the independent factorizations.

For \(M=127,311\) the first 256 multipliers lie below \(2^{30}\).
The replay uses \(B=2^{32}\), \(D=M-32\), and depths 96 and 188
respectively. These depths rule out all proper components by size.
For the two mixed subsets \(\{8,9,11\}\) and \(\{206,207,217\}\)
the replay factors the inputs completely. It recovers \(\{8,11\}\)
and \(\{206,217\}\), agreeing with the direct Proth test.

On the larger controls FLINT primality decisions supply the local
profile since the size bound removes every composite component.
Comparing with the original gcd on 32 length-16 intervals gives
18 empty, nine one-hit, four two-hit and one three-hit result.
The decoder recovers all 31 small sets and flags the larger one.
For the two previously aliased inputs on \([0,12)\) the outputs are

| Exponent | Rounded ratio | Prime indices | Prime product modulo the 117-bit modulus |
|---:|---:|---|---:|
| 127 | 1488969792289494312492760694389735425 | 8, 11 | 77618728660053543874929287040576169 |
| 311 | 1 | none | 1 |

The prize-size check uses 4,096 planted sets with two perturbations
each to test rounding, classification and decoding. The true
prize-size ratio remains unknown. The final one-thread M4 replay
used 0.9335 internal CPU seconds, 1.30 elapsed seconds and 58,474,496
peak resident bytes. Development and small exploratory calculations
were extra. GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint --with numpy --python 3.12 python -B proth_diffusion_fareyordersplit.py
~~~
