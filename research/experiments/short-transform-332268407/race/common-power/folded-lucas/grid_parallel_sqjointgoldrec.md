# A shorter order certificate on the sparse grid prefix

I checked the [progression](grid_parallel_sqjointgoldhold.md) at all
4,194,304 positions by computing two blocks of ternary digits at index zero and
bounding the variation of the low block. The result permits a supplied
witness to be verified with **63,511,445 cubings** and a terminal quadratic
test. The previous ternary ladder had 105,852,409 cubings. Finding the
witness by ordinary powering still requires the long chain.

A joint search using this result recovered all 14 primes among 432 small
labels with base two. Separate powers were about 10.8 times faster on those
inputs. The target calculation covered the order exclusion, small factors
and size bounds only. The primality of all 511,751 surviving labels remains
unresolved by this experiment. [Replay](grid_parallel_sqjointgoldrec.py)

## Excluding proper divisors

Write
\[
 E=335544195,\quad h=105852409,\quad b=167772092,\quad P=3^h,\quad
 W=2^{22},\qquad 0\le i<W.
\]
The larger labels are \(m_i=1+Pz_i\) for
\(z_i=4u_i,\ u_i=3\cdot 2^b+1+2i\). The interval checks in the replay give
\(2^{E-1}<m_i<3\cdot 2^{E-2}<P^2\) and \(0<z_i<P/8\).
Define
\[
 k=\lfloor 2h/5\rfloor=42340963,\quad r=h-k=63511446,\quad
 c=3^k,\quad L=3^{h-2k},\quad A=c/L,\quad D=3^r=cL .
\]
Here \(P=c^2L\) and \(A^2=c/27\). Divide \(z_i=LZ+t_i\) with
\(0\le t_i<L\). Exact division gives
\[
 0.3681\le t_0/L<0.3682,\qquad
 0.3095\le (Z\bmod c)/c<0.3096,\qquad t_0+8(W-1)<L .
\]
Thus Z is common, \(t_i>L/3\), and Z has distance greater than \(c/16\)
from each multiple of c.

Suppose a proper divisor greater than one is 1 modulo D. Its complementary
divisor also has that residue. Write \(m_i=(1+Da)(1+Dd)\) for \(1\le a\le d\).
Expanding gives \(a+d+Dad=cz_i\), hence
\[
 a+d=ct,\qquad ad=(z_i-t)/L<c^2/8,\qquad t=t_i+Lq .
\]
Here \(q\ge0\), and \(ct=a+d\le ad+1<c^2\) gives \(q<A\).
Also
\[
 a\le\frac{2ad}{a+d}<\frac{c}{4t_i}<A .
\]
But \(Z-q=ad=a(ct-a)\) forces \(a^2-q\equiv -Z\bmod c\). Its magnitude
is less than \(A^2=c/27\), a contradiction.

For a supplied y compute \(x=y^{3^{r-1}}\bmod m_i\) and require
\(x^2+x+1=0\bmod m_i\). At each prime divisor the order of x is three,
since \(3\nmid m_i\). The order of y is therefore \(3^r\), so the
divisor must equal the label. At a prime such a y exists by cyclicity.
This proves only the shortened verification step.

Two perfect-power checks also apply to every position. Squares are
impossible for \(m_i\equiv5\bmod8\). If \(m_i=d^\ell\) for an odd prime
\(\ell\), then \(d\equiv1\bmod3\). Lifting the exponent gives
\(3^{h-1}\mid d-1\), forcing \(d^\ell>P^2\). For \(m_i-1\) the two-adic
valuation is two, so the only possible perfect power is a square. Since
h is odd this requires \(u_i=3d^2\). Each \(u_i\) is strictly between
\(3(2^{b/2})^2\) and \(3(2^{b/2}+1)^2\). Neither check eliminates any label.

## Joint test using a geometric progression

Fix any nonempty subset S of the prefix and \(Q=\operatorname{lcm}_{j\in S}m_j\).
For an integer \(B>1\) sweep **all** positions of the prefix with
\[
 X_i=B^{4\cdot3^{r-1}u_i},\qquad
 Y_i=X_i^{3^{k+1}}=B^{m_i-1}.
\]
The [gcd cancellation](grid_parallel_sqjoint.md) extends to products
\[
 R=\frac{\gcd(Q,\prod_i(Y_i-1))}{\gcd(Q,\prod_i(X_i-1))}.
\]
Every prime factor of R equals a prime label in S. Indeed if \(p\mid Q\)
and \(p\mid X_i-1\), the geometric quotient
\((Y_i-1)/(X_i-1)\equiv3^{k+1}\bmod p\) is a unit. Therefore \(p\mid R\)
requires some i with \(p\mid Y_i-1,\ p\nmid X_i-1\), even when several
composite labels share p. This forces \(3^r\mid\operatorname{ord}_p B\).
The exclusion then forces each label containing p to equal p. In
particular p occurs just once in Q.

For a prime \(p=m_j\) with \(j\in S,\ p\nmid B\), Fermat gives
\(Y_j=1\bmod p\). The only loss occurs when \(X_i=1\bmod p\) at
some position, possibly different from j. A failed test leaves the
candidate unresolved.

In the replay all powers are reduced modulo Q. Start with
\(T=B^{4\cdot3^{r-1}}\), compute \(X_0=T^{3\cdot 2^b+1}\) and
\(Y_0=X_0^{3^{k+1}}\), then advance X by multiplication by \(T^2\)
and Y by multiplication by \((T^2)^{3^{k+1}}\). The initial binary
exponent has three set bits. No target Q was formed.

## A bound for a single random base

Suppose B is uniform among primes in \([2^{1023},2^{1024})\). This
calculation uses the specified distribution analytically. For
\(s_j=v_3(u_j)\), let \(V=\max_i s_i=14\). The first nonnegative solutions
to \(u_i=0\bmod3^v\) are 487,141 at \(v=14\) and 10,053,079 at \(v=15\).
If the prime label \(p=m_j\) is lost, B lies in the subgroup of
\(\mathbf F_p^\times\) with order dividing
\[
 4(u_j/3^{s_j})3^{r-1+V}.
\]
Indeed the order divides \(p-1\) and one of the X exponents. This subgroup
has size less than \(H=2^E/3^{k+1-V}\).

Let C count the lost bases for this p and
\(d=\lfloor(E-1)/1024\rfloor=327679\). Every product of d such bases
with repetition lies in the subgroup and is smaller than p. Unique
factorization gives \(\binom{C+d-1}{d}\ge (C/d)^d\) distinct values.
Hence \(C\le dH^{1/d}\). The prime count in this interval exceeds
\(2^{1022}/1024\) by the bounds \(x/\log x<\pi(x)<1.25506x/\log x\)
at the two endpoints. [Rosser and Schoenfeld](https://doi.org/10.1215/ijm/1255631807)

The binary logarithm of the resulting miss bound is below \(-174.4758\)
per prime. A union bound over the entire prefix gives a probability
below \(2^{-152}\) of losing any prime present. This is conditional on
the base distribution and supplies no probability that a prime exists.

## Controls and dense storage

At \(h=34,39,44,54,59,69,79,84,94\) set
\(b=\operatorname{bitlength}(3^h)-8\) and \(W=48\).
The replay checked the digit inequalities anew. At each h the even and
odd positions formed separate groups, each sweeping all 48 positions.
All 18 groups had common factors between labels. At base two all results
agreed with FLINT primality, independent scalar cross terms and the
shortened witness tests. Summing per-group median CPU times over three
runs gave 26.041 ms for the recurrence and 2.403 ms for separate powers.

For a deliberate failure at \(h=34,\ p=m_{17}\), choose
\(B=2^{(p-1)/3^r}\bmod p\). This has order \(3^r\). The single-label
test succeeds, but \(3\mid u_1\) forces \(X_1=1\bmod p\), and the
batch with \(S=\{17\}\) returns one. The replay checked this case too.

For the actual 511,751 survivors, a prime power \(q^\nu\) dividing a
label can recur only at intervals of \(q^\nu\) indices since the step is
\(8P\) and coprime to every label. Thus
\((\prod_{j\in S}m_j)/Q\) divides \((W-1)!\) by counting occurrences
after the first at each power. Even with this compression
\[
 \log_2 Q>511751(E-1)-22(W-1)=171714984549028 .
\]
One dense residue needs over **21.464 decimal TB**. The explicit chain
to \(Y_0\) needs at least \(E-2\) multiplications by the doubling bound
on its exponent starting from B. At one full-width write per operation
and 320 GB/s this alone exceeds **713 device-years**. This estimate
applies to the specified chain and memory model.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_sqjointgoldrec.py
~~~
