# Selecting rare sphere-tree endpoints by a product of two odd keys

Split a sign word into thirds. Holding the middle third fixed makes
the final coordinate, modulo a power of two, the product of one key
from each outer third times a fixed unit. Matching inverse keys gives
an exact way to skip most of the [sphere tree](grid_sphere_tree.md)
when the required coordinate is \(1\bmod 2^r\).

At depth 20 the join checked 16,229 pairs among 1,048,576 possible
leaves. It took 4.985 ms versus 200.403 ms for a full traversal
with the same Python arithmetic. At depth 27, 261,374 pairs
sufficed for the exact counts, parities and prime decisions from
134,217,728 leaves.

For \(r=m-O(1)\) the work is at most
\(2^{2m/3}\operatorname{poly}(m)\) and the space is
\(2^{m/3}\operatorname{poly}(m)\). At the [prize depth](grid_translate_family.md)
the outer tables would each have \(2^{55365474}\) entries. This
improves on exhaustive tree traversal while still leaving the
prize-scale parity queries out of reach. [Implementation and checks](grid_sphere_rare.py)

## Pulling back the last coordinate

Use \(P=(2u,y,z)^t\), \(D=\operatorname{diag}(1,3,1)\) and
\(\langle x,y\rangle=x^t D y\). One tree step and its metric
adjoint are
\[
 T_s=\begin{pmatrix}0&0&2\\s&-1&0\\s&3&0\end{pmatrix},
 \qquad T_s^*=D^{-1}T_s^tD=
 \begin{pmatrix}0&3s&s\\0&-1&1\\2&0&0\end{pmatrix}.
\]
In particular \(T_s^*T_s=4I\), \(\det T_s=8s\).

Take a prefix of length \(a\) from \((2,1,1)^t\) to \(P\),
a middle product \(M\) of length \(k\), and a suffix product \(S\)
of length \(b\). All lengths are positive and \(a+k+b=m\).
Generate the suffix normals \(w=S^*e_3\) by taking both adjoint
branches in reverse order. Put \(L=Dw\). Then the endpoint is
\[
                  Z=\langle w,MP\rangle=L^t M P .
\]
All prefixes have \(u,y,z=1\bmod4\), and at positive depth
\(z=5y\bmod8\). Indeed \(4u^2+3y^2+z^2=0\bmod16\) forces
\(y,z\) to differ modulo eight. Thus
\[
 P=yP_0\bmod8,\quad P_0=(2,1,5)^t,\qquad
 L=L_0\bmod2,\quad L_0=(1,3,0)^t.
\]
The latter follows from the displayed adjoint, whose reduction
modulo two is idempotent.

## The exact product modulo \(2^{k+4}\)

Since \(M^*M=4^kI\), its classical adjugate is
\(\operatorname{adj}(M)=\pm2^k M^*\). In particular every
two-by-two minor is divisible by \(2^k\). Define the odd numbers
\[
 c=L_0^t M P_0,\qquad F(P)=L_0^t M P,\qquad G(L)=L^t M P_0 .
\]
The determinant identity
\[
 cZ-F(P)G(L)=(P_0\times P)^t\operatorname{adj}(M)(L_0\times L)
\]
contains an additional factor eight on the left vector and two on
the right vector. Consequently, for \(h=k+4\le r\),
\[
       Z=1\bmod 2^h
       \quad\Longleftrightarrow\quad
       F(P)=c\,G(L)^{-1}\bmod 2^h .
\]
For each middle word store \(MP\) under the left key and look up each
right key. Keep every match, including duplicate keys. Test its exact
integer \(Z\) against the requested \(1\bmod2^r\). A sorted join
gives deterministic complexity bounds. The replay uses a dictionary.

**The precision is sharp for one product on the two whole outer
tables.** Choose two prefixes by changing their last sign, and two
suffix normals by changing their last adjoint sign. Writing \(P_\pm\)
and \(L_\pm\) for those choices gives
\[
 (P_-\times P_+)/8=(0,1,1)^t\bmod2,\qquad
 (L_-\times L_+)/2=(0,0,1)^t\bmod2.
\]
For the first, the cross product from the common parent
\((2u,y,z)\) is \((-16uy,-8uz,8uz)\). For the second,
the normals from a parent \((x,y,z)\) are
\((\pm(3y+z),z-y,2x)\), with \(3y+z\) and \(z-y\) odd.
The common reduction of \(M^*\) modulo two sends
\((0,0,1)^t\) to \((1,1,0)^t\). The determinant of these four
endpoints therefore has valuation exactly \(k+4\). A rank-one
factorization one bit further would force a zero determinant
modulo \(2^{k+5}\). This restriction concerns all endpoints in
one middle block, allowing a different algorithm for a single bit.

## Exact primality and parity

For a surviving pair, the gcd of the three components of
\[
                   4^b MP-Zw=S^*(SMP-Ze_3)
\]
is precisely \(\gcd(u_f,y_f)\) at the final point
\((2u_f,y_f,Z)\). The vector on the right inside the parentheses
has that gcd because \(y_f\) is odd. Applying \(S^*\) preserves
the odd part since its determinant is a power of two up to sign.
The resulting first coordinate is odd because \(w_1\) and \(Z\)
are odd. Thus the full suffix matrix is unnecessary.

For each \(Z\), keep the count and the sum of these gcds. The
[representation criterion](grid_sphere_tree.md) gives a prime
precisely at \((1,1)\). The parity of the count is the raw bit.
The two first probes use its XOR separately over
\(j=(Z-1)/2^r=1,3\bmod4\).

## Bounding the number of matching pairs

Take \(k=\lfloor m/3\rfloor-2\), split the remaining signs equally
up to one, and suppose \(m\ge9,\ k+4\le r\le m\).
The total key visits are \(2^k(2^a+2^b)\). It remains to bound
all collisions **before** the finer endpoint test.

Put \(e=2m+3,\ H=2^{m-k-1}\). For \(Z=1+2^{k+4}t\) in the sphere,
the possible integers \(t\) occupy an interval with at most \(H\)
entries, and \(0<n=2^e-Z^2<H^3\) since \(e\le3(m-k-1)\).
The number of leaves at \(Z\) is at most \(\tau(n)\) by the
Eisenstein representation count. The following bound holds for every
such \(n\).
\[
                \tau(n)\le 4\sum_{d\mid n,\ d\le H}\tau(d)^5 .
\]
Remove prime factors above \(H\), at most two with multiplicity.
They cost at most a factor four. Greedily group the remaining
prime factors into chunks of product at most \(H\). Adjacent
chunks have product greater than \(H\). Six chunks would thus
give three disjoint pairs with product greater than \(H^3\).
By submultiplicativity the remaining divisor count is at most
the fifth power of the largest chunk divisor count. Use \(d=1\)
if there are no chunks.

All divisors are odd, and the congruence
\((1+2^{k+4}t)^2=2^e\bmod d\) has at most \(2^{\omega(d)}\)
solutions per period, by simple lifting at each prime. Thus
the total number of matches is at most
\[
 8H\sum_{d\le H}\frac{\tau(d)^6}{d}
 \ \le\ 8H(1+\log H)^{64}.
\]
For the second inequality, \(\tau(d)^6\le\tau_{64}(d)\) where
\(\tau_{64}\) counts ordered factorizations into 64 positive integers.
Given six divisors of \(d\), assign each successive copy of a prime
in \(d\) to the subset of divisors containing at least that many
copies. The 64 resulting factors recover all six divisors. Summing
their reciprocal products gives at most the 64th power of a harmonic sum.
This bound requires no actual factorization or distribution assumption.

At \(m=166096419,\ r=166096393\), take
\(a=b=55365474,\ k=55365471\). The total is \(2^{110730946}\)
key visits and fewer than \(2^{110732678}\) matching pairs since
\(H=2^{110730947}\) and \(1+\log H<2^{27}\).

## Reduced runs

The replay checked 10,760 endpoint products, 114 sharp minors and 35
joins against full trees, including the exact counts of intermediate
matches. Independent factorization and FLINT primality checks covered
270 eligible signed centers over depths 8 through 16. The timed cases
use \(r=m-3\), including both even and odd \(j\), with all 30 eligible
centers per depth checked independently. Time excludes the independent
checks. The two largest full traversals were skipped.

| Depth | Leaves | Key visits | Matched pairs | Leaves at target | Primes | Join ms | Full ms |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 12 | 4,096 | 256 | 267 | 36 | 4 | 0.309 | 0.964 |
| 15 | 32,768 | 1,024 | 980 | 31 | 3 | 0.598 | 7.052 |
| 18 | 262,144 | 4,096 | 4,189 | 47 | 3 | 2.265 | 50.844 |
| 20 | 1,048,576 | 8,192 | 16,229 | 21 | 5 | 4.985 | 200.403 |
| 24 | 16,777,216 | 65,536 | 66,031 | 43 | 3 | 38.695 | |
| 27 | 134,217,728 | 262,144 | 261,374 | 39 | 1 | 139.230 | |

### Comparison with the prime search

The traversal timings compare two ways to enumerate representations.
For prime decisions the relevant alternative is to run the
[Lucas certificate](grid_sphere_lucas.md) on each requested label.
The following medians of five single-threaded Python trials use
identical lists of odd \(j\) with \(3\nmid 1+2^rj\) and
\(r=m-b+1\). Here \(b\) denotes the family width, independently
of the suffix length in the derivation. The join includes its final
lookup on these labels. FLINT independently confirmed every prime
decision. Label generation and independent verification are excluded.

| Depth | Family width | Eligible labels | Primes | Join ms | Lucas ms |
|---:|---:|---:|---:|---:|---:|
| 20 | 4 | 15 | 3 | 5.002 | 0.098 |
| 20 | 6 | 60 | 8 | 4.972 | 0.345 |
| 27 | 4 | 15 | 0 | 145.015 | 0.097 |
| 27 | 8 | 241 | 24 | 153.875 | 1.738 |

The Lucas checks won all four comparisons. The join is useful for
checking the exact group parities and multiplicities on reduced
cases. Its key count grows exponentially even at fixed family width.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_sphere_rare.py
~~~
