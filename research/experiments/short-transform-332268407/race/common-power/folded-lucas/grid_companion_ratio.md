# A restriction on false positives from the shared grid residues

Suppose \(n=Y/A+u\) is any of the **276,824,064**
[center and neighboring positions](grid_companion_projection.md).
Under GRH for the quadratic fields specified below, any decomposition
\(n=P Q,\ P,Q>1\) satisfies
\[
 \boxed{\quad xy>2^{640},\qquad
 g=\gcd(P-1,Q-1),\quad x=(P-1)/g,\quad y=(Q-1)/g.\quad}
\]
This excludes close rational relations between \(P-1\) and \(Q-1\).
The result uses the fixed inputs and no model of their prime density.
[Arithmetic checks](grid_companion_ratio.py)

For a product of two primes, a uniformly random unit passes the
[weighted Euler test](grid_companion_euler.md) with probability
**below \(2^{-615}\)**. With a short common prime as the base, the
bounds below also require GRH for the corresponding Dirichlet characters.
They leave room for composites with three or more distinct prime factors.
The [single-coefficient screen](grid_companion_digit.md) encodes these
tests, but the cost of extracting its distant digits remains open.

## Two independent obstructions to a small ratio

Let \(N=50331647\), \(A=6j+5\), \(m=186964201\) and \(Y=2^m L^2\).
Assume \(xy\le2^{640}\). Put
\[
 T=2gxy+x+y,\qquad D=(x-y)^2+4uxy .
\]
Expanding \(n=(gx+1)(gy+1)\) gives
\[
 T^2-D=4xyY/A,\qquad T^2=(x-y)^2+4xyn.
\]
Here \(|D|<2^{1281}\). It cannot be zero. For \(u>0\) it is positive.
For \(u<0\) the quadratic in \(x/y\) would require \(u(u-1)\)
to be a square, impossible for two consecutive positive integers
\(-u\) and \(1-u\).

**Nonsquare case.** Suppose \(D\) is not a square. For every prime
\(5\le p\le N\), \(p\mid Y/A\), so \(D=T^2\bmod p\).
All these primes except possibly the divisors of \(D\) split in
\(F=\mathbb Q(\sqrt D)\). This discards every prime dividing \(D\),
including those occurring only in its square part. There are
3,019,813 primes from 5 through \(N\) and at most 1,281 discarded.
Thus \(F\) has at least **6,037,064** prime ideals of norm in \((3,N]\).

Assume GRH for the Dedekind zeta functions of quadratic fields with
absolute discriminant less than \(2^{1283}\), enough since
\(|\Delta_F|\le4|D|\). Write \(l=\log N\). The explicit prime ideal
theorem bounds the count above by
\[
 \int_3^N\frac{dt}{\log t}
 +\sqrt N\left[
 \left(\frac{1}{2\pi}-\frac{\log l}{\pi l}+\frac{5.8}{l}\right)
 1283\log 2
 +2l\left(\frac{1}{8\pi}-\frac{\log l}{2\pi l}+\frac3l\right)
 +0.3+\frac{13.3}l\right].
\]
Upper bounding the integral on each dyadic interval starting at 2
by its length divided by the log of its left endpoint gives
3,082,344.35 as an upper bound. Arb arithmetic puts the full expression
below **5,877,819**, contradicting the required count.
[Grenié and Molteni, Corollary 1.4, page 3](https://arxiv.org/pdf/1312.4463#page=3)

**Square case.** Write \(D=z^2,\ 0<z<2^{641}\). Since \(T>z\),
the product \((T-z)(T+z)\) is positive and divisible by \(2^{m+2}\).
The smaller of the two valuations is at most \(v_2(2z)\le641\).
One factor must therefore be divisible by \(2^{186963562}\).
But \(n<2^{332192842}\) gives \(T+z<2^{166096744}\), impossible.
This part is unconditional. The same bound on \(n\) follows from
\(Y<2^{332192842},\ A\ge5,\ |u|<2^{26}\).

## A semiprime's exact fraction of Euler passes

Take \(P,Q\) prime. Equality of the two primes is excluded by the
ratio bound. For a unit \(b\) test
\[
 b^{A(n-1)/2}=(b/n)\pmod n ,
\]
using the Jacobi symbol. Squaring forces \(b^{A(n-1)}=1\).
The two local Fermat subgroups have orders \(g d_x,g d_y\), with
\(d_x=\gcd(A,x), d_y=\gcd(A,y)\), since \((n-1)/g=gxy+x+y\)
is coprime to \(xy\). Thus the fraction passing the squared test is
\(d_xd_y/(xy)=\gcd(A,xy)/(xy)\).

Write a local Fermat element as the \(k_x x/d_x\)-th power of a
primitive root modulo \(P\), likewise for \(Q\). Both subgroup orders
are even, so the parities of \(k_x,k_y\) are independently balanced.
The Jacobi sign is \((-1)^{xk_x+yk_y}\) because \(A\) is odd.
The two half-power signs are \((-1)^{(x+y)k_x}\) and
\((-1)^{(x+y)k_y}\). They both equal the Jacobi sign precisely when
the parities agree, using coprimality of \(x,y\). The required fraction is
\[
 \frac{\gcd(A,xy)}{2xy}<2^{-615}
\]
since \(A<2^{26}\).

## Repeated primes and the strong test

In fact all composites with **at most two distinct prime factors**
pass the squared test on fewer than \(2^{-614}\) of units.
For repeated factors let \(R=n/\operatorname{rad}(n)\).
Since \(\gcd(A,n)=1\), the exponent \(A(n-1)\) is prime to \(n\).
The cyclic unit groups of the odd prime powers give a fraction at most
\(1/R\). If \(R\le2^{614}\), a repeated prime \(p\) is at most \(R\).
With at most two distinct primes there must be another prime
\(q=n/(Rp)\) since \(n>2^{332192815}\). Then \(h=n/q\le2^{1228}\).
Modulo \(q\) alone the passing fraction is at most
\(A(h-1)/(q-1)<2^{-614}\). This also covers the weighted Euler
condition for repeated factors. The sharper \(2^{-615}\) fraction
above is used only for ordinary semiprimes.

For a neighbor take \(s=v_2(n-1)\le6,\ w=A(n-1)/2^s\) odd.
Accept a unit if \(b^w=1\) or \(b^{2^i w}=-1\bmod n\)
for one \(0\le i<s\). Passing implies the squared test. At a prime
this is the usual chain of squares with an additional odd multiplier.
For \(k\) distinct prime divisors \(p_j\), put
\(v_j=v_2(p_j-1)\) and \(t=\min(s,v_1,\ldots,v_k)\).
The two-parts of the local orders must agree. In each local cyclic
two-group precisely one element has order one and \(2^i\) have order
\(2^{i+1}\) for \(i<v_j\). Ignoring odd-part restrictions gives
\[
 \Pr(\mathrm{pass})\le
 \frac{1+\sum_{i=0}^{t-1}2^{ik}}{2^{\sum_j v_j}}
 \le 2^{1-k}.
\]
The last bound follows by induction on \(t\) with denominator at least
\(2^{kt}\). Thus \(k\ge3\) gives at most \(1/4\). Tests at \(k\le2\)
use the much stronger ratio bound above.

## One shared short base

Use the [integer-weight prime draw](twist_all.md#integer-sampling)
at \(X=2^{256}\), retaining only \(b\ge2^{208}\). Draw once for the
whole grid. A prime dividing a label excludes it immediately. For each
fixed label the remaining law conditioned on a unit is exactly the
one used in the character bound with this extra truncation.
The calculation assumes GRH for the inducing primitive Dirichlet
characters of nontrivial unit characters at these labels.

The original normalized mass is at least \(X/45\). At \(b<2^{208}\)
its weight divided by \(X\) is at most
\(180(b/X)^{3/2}\). Truncation discards a fraction at most
\(\epsilon=45\cdot180\cdot2^{-120}\).
Updating the modulus width to 332,192,842 bits and replacing the
previous bias bound \(B\) by \((B+\epsilon)/(1-\epsilon)\) gives
\(\eta<1.026\cdot10^{-29}\).
The weighted Euler acceptance set is a subgroup of the units.
Each single strong condition is a coset of a subgroup or empty.
By averaging its annihilator characters, the probability of each
subgroup coset differs from its uniform mass by at most \(\eta\).

* Among all 276,824,064 positions the probability that any semiprime
  passes one weighted Euler round is below \(2.84\cdot10^{-21}\).
* Among all 268,435,456 neighbors the chance that any composite with
  at most two distinct prime factors passes the strong round is below
  \(2\cdot10^{-20}\), using at most seven cosets per label.
* For **all** composites among the neighbors, 50 independent strong
  rounds give an upper bound of \(2^{28}(1/4+7\eta)^{50}<
  2.12\cdot10^{-22}\) on any false pass. Each round can share its base
  across labels. The bound requires intersecting the individual passing
  sets. A list of 50 aggregate counts would be insufficient.

These are conditional error estimates for screening. Every positive
result requires a separate primality proof. No independence between
labels or model for prime frequency enters the union bounds.

## Checks

The replay verified the Euler fraction on 685,680 unit cases over 680
semiprime and exponent combinations, the strong count on 154,264 unit
cases over 575 composite and multiplier combinations, and the discriminant
identity on 317 scaled divisor pairs. It evaluated both incompatible
prime-ideal bounds at the actual cutoff. The GRH premise is an assumption.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_companion_ratio.py
~~~
