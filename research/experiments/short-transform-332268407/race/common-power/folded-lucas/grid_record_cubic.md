# The cubic relation and the minimum depth of a trace check

The [shifted grid](grid_record_neighbor.md) has
\[
 p=110564921,\quad s=111062969,\quad D=2^p,\quad P=D-1,\quad
 N=2^s a^2P^2-1
\]
for odd \(1\le a<2^{29}\).
A universal polynomial check on the trace after startup needs at
least **332,192,809 layers of binary multiplications**. The current
three-trace check uses 332,192,811 including its final products.
Substitution in the cubic satisfied by \(D\) does not permit a
jump. The bound concerns one formal trace input and fixed scalar
coefficients over a prime field. It allows arbitrary parallelism.
[Replay](grid_record_cubic.py)

## Where the cubic fails

Let \(C=2^{s-p}a^2\), \(F(X)=CX(X-1)^2-1\). We have \(F(D)=N\).
To square the variable repeatedly by composition in the quotient
by \(F\) modulo \(N\), the map \(X\mapsto X^2\) would have to send
the defining relation to zero. But evaluating at \(D\) gives
\[
             F(D^2)=D(D+1)^2-1\bmod N .
\]
This is strictly between zero and \(N\), since \(C\ge4\) and
\(D\ge8\). Computing a power in the quotient and substituting
it for the variable are different operations.

## Counting the required zeros

Suppose \(N\) prime. Write \(V_j(z+z^{-1})=z^j+z^{-j}\), so
\(V_2(X)=X^2-2\). Use the norm-one group \(G\) in
\(\mathbf F_{N^2}\), cyclic of order \(2^sa^2P^2\).
A trace \(u=z+z^{-1}\) is admissible when the quadratic signs
of \(u-2,u+2\) are \(+1,-1\). These are precisely the traces of
the nonsquares in \(G\). Indeed the discriminant is nonsquare
for \(z\ne\pm1\) in \(G\), and
\[
             (u+2)^{(N-1)/2}=z^{-(N+1)/2}
\]
by \((z+1)^2=z(u+2)\) and \((z+1)^{N+1}=u+2\).
Here \(\pm1\) are squares in \(G\).

The two inputs of interest are
\[
         v=V_{a^2}(u),\qquad A=-V_{2^{s-1}}(v).
\]
As \(z\) ranges through the nonsquares, \(z^{a^2}\) covers
the odd powers of a generator of the subgroup of order \(2^sP^2\).
Thus \(v\) takes **\(2^{s-2}P^2\)** values, after identifying
inverses. Likewise \(w=-z^{a^2 2^{s-1}}\) covers all \(P^2\)-th
roots of unity equally often. Its trace \(A\) takes
**\((P^2+1)/2\)** values, including the single fixed point at two.

Any nonzero polynomial vanishing on all the required values has
degree at least their count. A circuit with one variable, field
constants, additions, subtractions and binary products has degree
at most \(2^h\) after \(h\) layers of products. Thus the necessary
depth is at least \(s+2p-2\) at \(v\) and \(2p-1\) at \(A\).
The existing check uses \(J=V_{2D}(A),\ E=V_{D^2}(A)\) and
\[
                   A^2+J^2+E^2-AJE-4 .
\]
At \(A=-2\) this gives 16, so the polynomial is nonzero.
The first \(s-1\) squarings give \(A\) from \(v\).
The next \(2p\) give \(E\), with \(J\) and \(AJ\) already available.
One more layer suffices for the displayed polynomial.

The bounds are sharp for depth alone. Polynomials with exactly the
required roots are
\[
   V_{2^{s-2}P^2}(v),\qquad
   V_h(A)-V_{h-1}(A),\qquad h=(P^2+1)/2.
\]
The first vanishes because the powered element has order four.
For the second, multiply by \(w^h\) to obtain
\((w-1)(w^{P^2}-1)\). Both are monic of the required degree.
A trace of index \(j\ge2\) is obtained from
\(V_{\lceil j/2\rceil}V_{\lfloor j/2\rfloor}\) by subtracting
two or the initial trace according to parity. Computing both
children in parallel gives depth \(\lceil\log_2 j\rceil\).
This can cost more total products than the squaring chain.

The lower bound requires acceptance of all admissible seeds and
a nonzero formal polynomial. It leaves open a specialized fixed
seed, other operations such as residue symbols or branching, and
methods reducing the time of each multiplication.

## Invariant trace quotients

One might instead use a polynomial through just the selected
checkpoint \(A\), preserving its roots under the block substitution
\(V_{2^b}\). Such a polynomial must contain the entire forward
orbit. At a prime input this can require very high degree even for
a single trace.

The exponent \(p\) is prime, verified in the replay. Set
\(m=\operatorname{ord}(w)\mid P^2\). If \(m>1\), every prime
\(q\mid m\) has \(\operatorname{ord}_q(2)=p\). In particular
\(q\ge2p+1\), and no power of two is minus one modulo \(q\).
Consequently the doubling period of the trace equals the order
of two modulo \(m\). It is a multiple of \(p\), and
\(2^{pj}=(1+P)^j=1+jP\bmod P^2\). The exact period is therefore
\[
             L=p\frac{m}{\gcd(m,P)}.
\]
The block orbit has \(L/\gcd(L,b)\) distinct elements. For
\(1\le b<p\) this requires degree at least \(p\). For \(b=p\)
the degree is at least \(2p+1\) unless \(m\mid P\).
Outside that exceptional subgroup the one-step period is at least
**24,449,203,622,037,403**. The exceptional subgroup has probability
\(1/P\) under a uniform admissible seed. This distribution does
not assign a probability to a particular small seed chosen by the
viewer.

## Checks

At prime inputs \(1567,39199,123007\) the replay enumerated
392, 9,800 and 30,752 admissible traces. The checkpoint sets had
25, 25 and 481 elements as predicted. It evaluated both minimum-degree
polynomials at every residue, checked the three-trace test on every
checkpoint, and verified the exceptional-seed counts. These small
examples check the prime-side identities only.

For \(p=11,\ s=21,\ a=1\), the prime input \(8787505184767\)
uses composite \(P=2047=23\cdot89\). All eight nontrivial orders
dividing \(P^2\) gave the predicted periods, ranging from 11 to
22,517.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_record_cubic.py
~~~
