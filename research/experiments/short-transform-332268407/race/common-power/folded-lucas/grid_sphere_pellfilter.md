# Prime-count parity from the horizontal coordinates of Pell orbits

The first two prime-count parities on the [signed strip](grid_translate_family.md)
can be read from four counts of horizontal coordinates. Each count needs
83,048,198 bits of precision. The obstacle is generating the counts.
Even after compressing a whole orbit into one calculation, a pass over
the whole sphere visits more than \(2^{166096418}\) labels.

The [binary filter](grid_sphere_pellbinary.md) combines parity
answers from selected shifts. Its universal form still requires
exponentially many shifts. The [band transfer](grid_sphere_bandtransfer.md)
reuses the trial screen and preserves a deterministic Lucas proof.
Other checks cover the [horizontal scan](grid_sphere_pellswap.md),
[short real intervals](grid_sphere_pellnarrow.md) and a
[sparse decoder using 46 tables](grid_sphere_pellcrt.md).

## Check against Prime Grid

At \(r=10,b=4\) there are 15 candidates. The two initial groups,
\(j=1,3\bmod4\), contain four and two primes. Both parities are zero.
Using the eight odd classes modulo 16 gives counts
\(2,1,1,0,0,1,1,0\). The second group leads to \(j=19\) and
**158,296,063** at upper pixel **(17698, 11552)**. Its reflected
pixel shows the same prime. The lookup uses the viewer's own coordinate
mapping and small-factor test. [Prime Grid](<../../../../../../Explore Prime Grid.html>)

The [replay](grid_sphere_pellfilter.py) enumerated primitive points
directly in the reduced wedge on ten spheres \(K=2^5,\ldots,2^{14}\).
It found 43,437 points for 15,432 distinct sphere labels. Independent
factor counts agreed in every case. Explicit unit steps on the first
seven spheres checked 8,072 signed differences. Across 22 strips,
all 340 parity queries agreed with the prime counts, including empty
cells. All 85 individual labels agreed with the viewer, FLINT and the
[Lucas certificate](grid_sphere_lucas.md). There were 22 primes.
The coarse search found a prime in 11 of 12 strips containing primes.
The finer search reached all 12.

On the largest example the direct construction visited 7,723 labels
and produced 22,979 points in 3.52 CPU seconds. Four compressed
counts took 16 ms to return both zero bits. The finer search needed
ten more counts and 43 ms. Testing all 15 candidates directly took
a median of 36 microseconds by Lucas and 2 microseconds by FLINT
over 101 runs. These are small-input CPU measurements.

## How often can parities cancel?

A separate check supplied exact prime-count parities using FLINT on
60,864 distinct labels above the viewer, with \(4\le b\le9\) and
\(2b+4\le r\le2b+67\). Of 384 strips, 347 contained at least one
prime, with 2,997 primes in total. Every selected label passed the
independent Lucas certificate.

| Starting groups | Strips with a prime found | Missed nonempty strips | Parity queries |
|---|---:|---:|---:|
| Odd classes modulo 4 | 267 | 80 | 2,379 |
| Odd classes modulo 16 | 340 | 7 | 2,917 |

For example, the only prime offsets at \(r=51,b=5\) are \(-43,21\).
Both equal 5 modulo 16, so even the finer search misses them.
Each odd count guarantees a prime somewhere in its class. An even count
can be positive. These measurements test how the decoder uses supplied
answers. They give no speed estimate for producing those answers at
prize size. [Decoder](grid_translate_family.py)

## Counting a whole orbit with one square test

Write \(K=2^{r+b}\) and use all \(z=1\bmod4\) with \(3\nmid z\) and
\(n_z=2K^2-z^2>0\). Count one point for each
\[
      0<x<y,\qquad (x,y)=1,\qquad 2y^2-x^2=n_z .
\]
Every prime divisor of \(n_z\) splits in \(\mathbb Z[\sqrt2]\), since
it is odd and \(2=(z/K)^2\) modulo the prime. The
[primitive wedge count](grid_record_normrank.md) is
\(2^{\omega(n_z)-1}\). Its parity detects prime powers.
On the strip \(z=1+2^r j\) with \(j\) odd and \(r\ge2b+2\),
\(n_z=-1\bmod 2^{r+1}\). An even power is impossible modulo eight.
For an odd power \(u^a\), the quotient \((u^a+1)/(u+1)\) is odd,
so \(u\ge2^{r+1}-1\). Its cube already exceeds \(2K^2\).
Thus the strip parity detects primes exactly. Outside the strip
\(K=16,z=13\) gives \(343=7^3\), for instance.

Let \(H=2^h,\ 6\le h\le2(r+b),\ P=H/8\). Let \(F_h(c)\)
count points with \(z=c\bmod H\). Starting each point at any phase,
apply \(3+2\sqrt2\) successively to \(x+y\sqrt2\) for P positions,
including the initial one. Sign the horizontal coordinate at each
position to get \(X_i=\pm x_i=1\bmod4\). Let \(C_h(w)\) be the
number of occurrences of \(X_i=w\bmod H\) across **all** points.

The contribution of one point to \(C_h(w)\) is
\[
 \frac12\#\left\{u\bmod 2^{h-2}:
              u^2=(w^2+n_z)/8\bmod 2^{h-2}\right\}.
\]
Indeed x is odd and y even. Write \(A_q+B_q\sqrt2=(3+2\sqrt2)^q\).
The identities \(B_{2q}=2A_qB_q\) and \(A_{2q}=1+4B_q^2\),
with \(B_q=2\bmod4\) for odd q, give
\(v_2(B_q)=1+v_2(q)\) and \(v_2(A_q-1)>v_2(q)\).
Consequently \(v_2((y_{i+q}-y_i)/2)=v_2(q)\). The values \(y_i/2\)
cover every residue modulo P once. Each has two lifts modulo \(2P\)
with identical squares there. Two odd integers agree up to sign modulo
H precisely when their squares agree modulo \(2H\). Substituting
\(x_i^2=8(y_i/2)^2-n_z\) gives the count.

Put \(L=h-2\) and \(V=(w^2+n_z)/8\bmod 2^L\). For \(V=0\)
the contribution is \(2^{\lfloor L/2\rfloor-1}\). For odd valuation
it is zero. For valuation \(2a<L\) put \(m=\min(3,L-2a)\).
The contribution is \(2^{a+m-2}\) if the odd part is 1 modulo
\(2^m\), and zero otherwise. This uses the one, two or four roots
of a solvable odd square congruence at precisions one, two or higher.

## Cancellation of other columns

Set \(D(w)=C_h(w)-C_h(w+H/2)\). The second argument toggles the
top bit of V. Terms with valuation below \(L-3\) cancel. Since
\(2H\mid2K^2\), one may use \(V=(w^2-z^2)/8\bmod 2^L\).

For odd \(h=2d+1\), the only surviving case is valuation \(L-3\).
The odd part of V is 1 or 5 modulo eight, with sign plus or minus.
Writing \(z=w+sH/8\) gives this part as \(-ws\bmod8\), for odd s.
Taking \(w=c(1+H/8)\) therefore gives
\[
 D(w)=2^{d-1}\big(F_h(c)-F_h(c+H/2)\big).
\]

For even \(h=2d\), the surviving inputs have \(2^{L-2}\mid V\).
For \(z=c+sH/4\) and \(w=c\), the quotient is \(-s\bmod4\).
The four contributions at \(s=0,1,2,3\) have signs \(+,-,-,+\)
and magnitude \(2^{d-2}\). Hence
\[
 \begin{aligned}
 D(c)&=2^{d-2}\left(F_h(c)+F_h(c-H/4)-F_h(c+H/2)-F_h(c+H/4)\right),\\
 D(c)+D(c+H/4)&=2^{d-1}\left(F_h(c)-F_h(c+H/2)\right).
 \end{aligned}
\]
Subtracting \(D(c)\) from \(D(c+H/4)\) yields the corresponding
difference for \(c+H/4\). In both cases, after dividing by
\(2^{d-1}\), reducing modulo two yields \(F_{h-1}(c)\bmod2\).
Only the counts modulo \(2^d\) are needed for this parity.

The first two questions have \(h=r+3=166096396\),
\(c=1+2^r\) and \(c+H/4=1+3\cdot2^r\). The same four counts
supply both bits. At the final level \(H=8K\) the support
\(|z|<\sqrt2K\) is narrower than \(H/2\), isolating one label.
There are \(\sqrt2K/3+O(1)\) eligible z on the complete sphere.
Every one contributes at least one primitive point. Restricting the
sum directly to the target strip avoids that enumeration at the cost
of needing its unknown primitive counts.

## A limit on exact linear combinations of shifts

This bound concerns exact functions for arbitrary input phase and
every \(z\in G=(1+4\mathbb Z)\bmod H\). It allows an arbitrary
weight function of the horizontal residue at each shift. It leaves
open nonlinear calculations and specialized modular methods.

Put \(s_i=(-1)^i A_i\bmod H\). The phase model has
\(X_i=z s_{i+t}\bmod H\) for a shift t. Choose the overall sign
of the starting point so that \(x-y=1\bmod4\). The valuation
formula for differences of ordinates applied to the unit powers
shows that \(B_t\) covers all even residues modulo H over \(H/2\)
successive steps. Match \(zB_t=y\bmod H\). The norm fixes x up
to sign modulo H, and \(A_t-B_t=1\bmod4\) fixes that sign. The
normalized horizontal sequence has period P by the valuations of
\(B_P\) and \(A_P-1\) and the evenness of every \(B_i\).

For any faithful complex character \(\chi\) of G the length-P
sequence \(a_i=\chi(s_i)\) has zero cyclic autocorrelation at every
nonzero shift q. Indeed
\[
       s_{i+q}/s_i=(-1)^q(A_q+2B_q B_i/A_i)\pmod H .
\]
The fractions \(B_i/A_i\) cover all even residues modulo \(2P\),
since the numerator of the difference for i and j is \(B_{i-j}\).
The ratio covers a coset of the subgroup congruent to 1 modulo
\(2^{3+v_2(q)}\) uniformly. This subgroup is nontrivial for
\(0<q<P\), so the character sum vanishes. The replay checked
2,032 entire ratio histograms for \(6\le h\le13\).

Now suppose \(\sum_i f_i(zs_{t+i})=g(z)\) for every z and t.
Taking the character coefficient in z gives a linear system with
matrix \((a_{t+i})_{t,i}\) and constant right hand side. Its rows
are orthogonal and its row sum is nonzero. If g has a nonzero
faithful coefficient, all P corresponding coefficients of the
\(f_i\) must be equal and nonzero. A signed difference of opposite
classes has this property. Hence any such exact linear formula needs
every shift. The square-count formula above evaluates the contribution
of those shifts implicitly.

## Replay

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_sphere_pellfilter.py
~~~
