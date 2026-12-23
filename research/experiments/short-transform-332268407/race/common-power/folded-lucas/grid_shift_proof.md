# Primality proofs on shifted traces

The [1,024 shift guarantees](grid_order_orbit.md) concern unequal
parities on two classes of labels. Each guarantee specifies ten
bits of the shift and leaves the others free. For **1,023** of
the assignments the power of two used in the [Lucas proof](grid_sphere_lucas.md)
is too large to arise from a small extension field. There is a
construction using powers of three that supplies certifiable candidates
for every assignment. Its modular powering cost is comparable to
the original check, and an unequal parity at a constructed shift
remains unproved. [Replay](grid_shift_proof.py)

## The power of two

Write \(E=332192841,\ R=166096393,\ D=E-2\) and
\[
       z=1+8192s+2^R j,\qquad N=2^E-z^2,\qquad j\ \text{odd},
       \quad 3\nmid z.
\]
An assignment specifies \(s\mathbin{\&}81101\). For a nonzero
assignment \(v_2(s)\le16\), so \(v_2(z-1)=13+v_2(s)\) and
\(v=v_2(N+1)=14+v_2(s)\le30\). For 512 assignments \(v=14\).

Suppose \(N\) is prime. For an odd extension degree \(h\) the
valuation \(v_2(N^h-1)=1\). For even \(h\), lifting the exponent gives
\(v_2(N^h-1)=v+v_2(h)\). An element of order divisible by \(2^{R+1}\)
therefore requires extension degree at least
\[
                 2^{R+1-v}\ \ge\ 2^{166096364}.
\]
Equality in the first bound is attainable by cyclicity. An invertible
matrix over the prime field with the same order condition needs at
least that dimension. Its unipotent part has odd order, so some
eigenvalue must carry the full power of two. This bound applies to
transplanting this specific order witness.

A different order is available in the quadratic order of discriminant
\(-N\). The prime above two has class order exactly \(D\) for
**every** such \(N>2^{D/11+2}\), including composites. Indeed the
discriminant is 1 modulo 8, so two splits and the two prime ideals
are invertible. The element \((z+\sqrt{-N})/2\) is primitive at two
and has norm \(2^D\), so the class order divides \(D\). A proper
divisor \(d\) of \(D=11\cdot2389\cdot12641\) is at most \(D/11\).
A generator of a single prime ideal to that power would give
\(x^2+Ny^2=2^{d+2}\) with \(y\ne0\), impossible by size.

## Designed shifts with a proof

Let \(F=3^\alpha\), \(\alpha>0\), and suppose the odd candidate
\(P\) satisfies \(F\mid P-1\) and \(F^2<P<F^3\). Write
\((P-1)/F=FQ+S,\ 0\le S<F\). Two conditions suffice for primality.

* \(S^2-4Q\) is outside the set of nonnegative integer squares.
* For some base \(a\), \(t=a^{(P-1)/3}\bmod P\) satisfies
  \(t^2+t+1=0\bmod P\).

For every prime divisor \(q\) of \(P\), \(q\ne3\), and \(t\) has
order three modulo \(q\). Thus \(v_3(\operatorname{ord}_q a)=v_3(P-1)\)
and \(q=1\bmod F\). A composite would be \((1+Fx)(1+Fy)\) with
positive even \(x,y\). Then \(x+y\le xy<F\), so \(Q=xy\) and
\(S=x+y\), contradicting the first check. Conversely, for prime
\(P\) a square discriminant would give that same factorization
since \(Q>0\). Exactly two thirds of unit bases satisfy the second
check. Failure at a particular base is inconclusive.

At full scale take \(\alpha=69863450\). To construct \(P=2^E-z^2\),
lift a root of \(u^2=2^E-1\bmod F\) starting at 1 modulo 3.
Choose a submask \(\sigma\) of 81101 and impose
\[
 z=u\bmod F,\qquad z=1+8192\sigma\bmod2^{30},\qquad
                       2^R\le z<2^{R+1}.
\]
Then \(j=1\) and \(s=(z-2^R-1)/8192\) has the desired assignment.
Here \(\log_2 F=110730948.421007\ldots\) and \(F^2<2^{E-1}<P<2^E<F^3\).
There are at least \(2^{55365414}\) choices per assignment using
only this one root, by interval length divided by \(2^{30}F\).
These extra congruences are a design choice. The guaranteed shifts
could all lie elsewhere.

For a control take \(E=393,R=188,F=3^{83}\) and the smallest eligible
\(z\) for each assignment. Of 1,024 candidates FLINT proved 11 prime.
Base 3 certified eight and base 2 certified the other three.
Each modular power still takes roughly \(E\) squares plus mixed
products in ordinary binary powering.

## A 100,000,010-digit composite with odd raw parity

Let \(d=2389,\ k=D/d=139051,\ F=3^{504}\). Take the least nonnegative
root \(u\) of \(2^{2391}-1\bmod F\) congruent to 1 modulo 3.
Let \(x_0\) be the least simultaneous solution
\[
     x_0=u\bmod F,\qquad x_0=117235713\bmod 2^{30}.
\]
For \(x=x_0+315\cdot2^{30}F\), the preceding test with base 3 proves
\(p=2^{2391}-x^2\) is a 2,391-bit prime. Put
\[
        \beta=(x+\sqrt{-p})/2,\qquad 2\beta^k=z+y\sqrt{-p}.
\]
Taking norms gives \(N=2^E-z^2=p y^2\). The trace recurrence yields
\(z=x^k=1+8192\cdot81101\bmod2^{30}\). The binomial theorem gives
\(2^{k-1}y=kx^{k-1}\bmod p\), so \(p\nmid y\).

Set \(\delta=\arcsin(x/2^{2391/2})\). Interval arithmetic gives
\(0<\delta<2^{-356}\). Since \(k=3\bmod4\),
\(z=-2^{E/2}\sin(k\delta)\) lies strictly between \(-2^R\) and zero.
Thus \(N>2^{E-1}\), \(|y|>1\), and the whole interval from
\(2^{E-1}\) to \(2^E\) has 100,000,010 decimal digits.
The label is \(j=-1\) with \(s=(z+2^R-1)/8192\). Every required bit
is one. This is an individual raw hit \(b(N)=\tau(N)/2\bmod2=1\).
The aggregate parities for that shift are unknown.

## A prime and a composite in one shift and label class

A smaller collision survives the maximal-order restriction as well.
Take \(E=159,R=56,\ s=4637644504269\), which again has all ten bits
set. For \(j=697,1149\) respectively the candidates are
\[
\begin{aligned}
 &65537^2\cdot170135990694272567361788130142767202303,\\
 &730750811804283547093260963344890231940119838719.
\end{aligned}
\]
FLINT proves each displayed base prime. Both labels are 1 modulo 4,
both candidates pass trial division through 65,535 and both have
raw parity one. The two underlying odd-exponent primes give ideal
class orders dividing 157 in their maximal orders by the norm
equation. They exceed eight, so the orders are 157. Both have one
[tree leaf](grid_sphere_tree.md) because 65,537 is inert modulo the
form \(X^2+3Y^2\) and each large prime splits. Cornacchia's algorithm
recovers coordinate gcds 65,537 and 1, separating the cases.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --no-project --offline --python 3.12 --with python-flint==0.9.0 --with numpy==2.5.5 python -B -u grid_shift_proof.py
~~~
