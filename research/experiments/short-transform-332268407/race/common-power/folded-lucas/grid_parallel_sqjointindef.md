# Pairing the square shifts on a ruled hyperboloid

An exact shared parity calculation works by grouping straight lines on
\(x^2+y^2-t^2=1\). In a small subset of 42 labels it paired 40 of the
83 nontrivial terms. I also constructed an integral linear isometry
realizing each pairing.

For a fresh draw on the [700,755,298-position grid](grid_parallel_sqjointtwelve.md)
and an independent fair subset, with probability above **99.2%** at
least **35 trillion nontrivial terms** have no partner along either of
their straight lines. The same terms cannot be paired directly with
any other grid term by integral linear isometries whose last row
\((u,v,w)\) has \(\sqrt{u^2+v^2}<2^{124953659}\).
The probability bound also holds for any fixed subset of at least
350 million positions chosen before drawing the shared scale.

Unrestricted integral isometries connect every pair of terms.
Constructing the transformation below requires both endpoints.
The lower bound concerns direct cancellation using lines or bounded
maps. It does not apply to other aggregate formulas, paths outside
the grid with large total actions, or maps with unrestricted entries.
The argument uses the square coefficient in the current problem and
differs from the [nonsquare-grid isometry bound](grid_parallel_sqproject.md).

[Single-thread replay](grid_parallel_sqjointindef.py)

## Two lines through each term

Use \(t=Kj>0,\ n=1+t^2,\ x,y>0,\ x\) odd, and let \(z=x+iy\).
The target parity is the number of terms on the chosen circles modulo
two. We may choose spatial signs and the sign of t in a pairing.

A line in the hyperboloid must have varying t, since a fixed circle
has no straight line. Its spatial part is \(z=\alpha+\beta t\);
comparing coefficients gives \(|\alpha|=|\beta|=1\) with the two
directions perpendicular. Thus the two rulings are
\[
                z=\frac{A+iB}{d}(1\pm it),
       \qquad A^2+B^2=d^2,\quad \gcd(A,B,d)=1.
\]
The denominators through a point are
\[
        d_\pm=\frac n{\gcd(n,x\pm ty,y\mp tx)} .
\]
Their product is n. Indeed \(1+it\) and \(1-it\) are coprime over
the Gaussian integers, since their common factors divide two while
their norms are odd. At \(q^e\parallel n\), choose \(\pi\) above q
dividing \(1+it\). If z uses a copies of \(\pi\) and \(e-a\)
of its conjugate, its ratios to \(1\pm it\) have reduced rational
denominators \(q^{e-a}\) and \(q^a\) at q.

Consequently each unordered divisor pair of n gives exactly one
term. The two allocations differing by full conjugation give the
same positive odd-first point, and n is strictly between squares.
Select the smaller denominator \(d\le t\). The case \(d=1\) is
the known point \((1,t)\). Every nontrivial term also gives a proper
divisor.

## Reading a subset by lines

For integer j and even scale K, enumerate \(a,b>0\), a odd, b even,
\(\gcd(a,b)=1,\ d=a^2+b^2\le\max Kj,\ \gcd(d,K)=1\). Write
\(A=a^2-b^2,\ B=2ab\). The familiar parametrization of primitive
Pythagorean triples gives both signs of every relevant line up to
the spatial sign choices. A term occurs exactly on one of
\[
               j=\pm A(BK)^{-1}\bmod d,\qquad j\ge\lceil d/K\rceil.
\]
The residue makes both spatial coordinates integral. The lower bound
selects the smaller denominator. Thus each nontrivial term occurs once.
Count the selected j in these progressions modulo two and add the
cardinality of the subset modulo two. For rational multipliers one
can move a common denominator into the scale first.

Two terms can be paired along a common line with denominator d
after choosing signs precisely when their signed levels are congruent
modulo d and the corresponding directions agree. The root \(t\bmod d\)
fixes the direction: it specifies which Gaussian conjugate occurs at
each prime power of d. Choose the sign of A positive. For a common
line rotate it onto \(x=1,\ y=t\), use an integer shear with
\(k=t-t'\), and rotate back. The shear is
\[
       x'=x+k(y-t),\quad y'-t'=y-t,\quad
       y'+t'=y+t-2kx-k^2(y-t).
\]
It preserves \(x^2+(y-t)(y+t)\). Both levels are even and d odd,
so \(2d\mid k\). Conjugation by the rational spatial rotation is
integral: the terms linear in k have at most one denominator d and
the quadratic terms have at most two. The replay checks each matrix
and its effect on the source point.

| K | Selected | All terms | Nontrivial paired | Nontrivial left | Directions | Progression visits |
|---:|---:|---:|---:|---:|---:|---:|
| 8 | 42 | 125 | 40 | 43 | 651 | 1,037 |
| 40 | 45 | 125 | 28 | 52 | 2,170 | 780 |
| 520 | 40 | 111 | 18 | 53 | 17,927 | 611 |
| 8 | 27 | 93 | 28 | 38 | 322 | 472 |

The samples use a seeded fair mask among odd multipliers coprime to
three in upper half intervals. Each larger denominator exceeds twice
the largest multiplier, so it cannot give additional pairings here.
All four parities were one. Among all 15 nonempty subsets of
\(\{1,5,7,11\}\) at scale eight, seven parities were zero and eight
were one. Direct circle enumeration and divisor counts agreed.
The largest displayed sweep took about 12 ms. For a full-scale input
the explicit loop already encounters at least \(2^{166096406}\)
pairs before gcd filters: take odd a and even b through \(2^{83048204}\).
The bound \(d\le2^{166096409}\) then holds even at the smallest level.

## Why many terms have no partner

Use the grid's scale
\[
 K=2^{63000000}L_0 P_+(6z+1),\qquad
 Z=2^{83484745},\qquad Z\le z<2Z ,
\]
where \(P_+\) is the product of split primes through 27 million and
\(L_0 j\) is integral. Write \(j=a/b\) with
\(a<2^{60},\ b<2^{27}\) by the [multiplier bounds](grid_parallel_sqtheta.md).
All primes of \(L_0P_+\) are small. At a prime \(q>2^{88}\)
dividing \(1+(Kj)^2\), K and b are invertible. If q also divided a
different label, it would divide \(ab'\pm a'b\), impossible since
both nonzero integers have absolute value less than \(2^{88}\).

Set \(H=2^{41000000}\). Count the terms with smaller denominator
\(1<d\le H\) a squarefree product of split primes above \(2^{88}\).
Their smaller lines are private to the label since every prime of
d is private. Their larger denominators exceed \(2^{166096409}\).
If any denominator f were shared along a line between two labels,
then \(f\mid t\pm t'\) and f is coprime to K. For this last assertion,
each prime of K that could be cancelled by a denominator b is below
65,536, already excluded by the wheel. Thus f divides \(ab'\pm a'b\),
excluding the larger denominator too. A line has just one point at
a given signed level, and opposite signs could give another term on
the same label only if \(f\mid 2t\), impossible for \(f>1\).

For a more general rational isometry, let the last row be
\((u,v,w)/h\) with integer entries and \(h>0\). All levels are
multiples of \(G=2^{63000000}P_+(6z+1)>2^{165953659}\).
Choose signs so the term is on \(d z_{\rm spatial}=(A+iB)(1+it)\).
If the image is on the grid,
\[
        hd t'=(wd-uB+vA)t+uA+vB .
\]
When \(d\sqrt{u^2+v^2}<G\), the last sum is a multiple of G of
magnitude below G, so vanishes. Then \((u,v)=l(-B,A)\) for integer
l, and the isometry condition gives \(w^2-l^2d^2=h^2\).
Consequently
\[
             \frac{2ld}{h}=\frac{t'}{t}-\frac{t}{t'} .
\]
For distinct labels the reduced numerator on the right is coprime
to d by the same small numerator argument. This forces \(d\mid h\).
In particular an integral isometry cannot do it. At \(t'=\pm t\)
we get \(u=v=0\); an integral spatial block then gives only signed
permutations, identified by the counting convention.

### Control without the size restriction

Choose the sign of x to give \(x=1\bmod4\). The matrix
\[
 B=\begin{pmatrix}x&y+t\\y-t&-x\end{pmatrix}
\]
satisfies \(B^2=I\). The projector \((I+B)/2\) is integral and
equals \(\operatorname{diag}(1,0)\bmod2\), since \(4\mid y,t\).
The image and kernel form a unimodular integral basis, selectable
with matrix \(g=I\bmod2\). Conjugation by g sends the base matrix
\(\operatorname{diag}(1,-1)\) to B and preserves the negative
determinant. Its action on \((x,y,t)\) is integral because the
off-diagonal entries keep equal parity. Composing two such maps
connects any two signed terms. The replay verifies this construction
at every point in the four displayed subsets.

## How many private terms occur on a fresh draw?

Use \(A=2^{88},\ U=2^{14000000}\), and only primes
\(A<q\le U,\ q=1\bmod4\). For each selected j let \(X_j\) count
nonempty squarefree products of these primes at most H dividing
\(1+(Kj)^2\). Each gives a different term of the type proved private.
Write m for the number of selected positions.

First use an auxiliary model in which z is independent and uniform
modulo each different prime. A fixed j hits exactly two classes at q.
Different labels hit disjoint classes there. Thus the mean per label is
\(\sum_{1<d\le H}2^{\omega(d)}/d\) over these products.
For different labels the covariance is nonpositive: intersecting
prime sets cannot occur, while disjoint sets are independent.
For one label, expanding \(X_j^2\) and dropping the size constraints
gives the upper bound \(\prod_q(1+6/q)\), since a used prime can
appear on the left, on the right or on both sides.

Here are explicit estimates. Put
\[
     S_i=\sum_q\frac{2}{q}\left(\frac{\log q}{\log U}\right)^i .
\]
The [explicit progression estimate](https://arxiv.org/pdf/1802.00085#page=5)
of Bennett, Martin, O'Bryant and Rechnitzer, Theorem 1.2 and
(1.10)–(1.11), gives
\(|2\theta(x;4,1)-x|\le\epsilon x\) for \(x\ge A\), with
\(\epsilon=1/(420\log A)\).
Partial summation with the decreasing weight
\((\log x/\log U)^i/(x\log x)\) for \(0\le i\le3\) gives
\[
 |S_i-I_i|\le\epsilon\left(I_i+\frac{2(\log A/\log U)^i}{\log A}\right),
 \qquad I_0=\log\frac{\log U}{\log A},\quad
 I_i=\frac{1-(\log A/\log U)^i}{i}\quad (i>0).
\]
The unrestricted product \(P=\prod(1+2/q)\) satisfies
\(\log P\ge S_0(1-1/A)\). The fraction of this weighted sum lying
above H is at most
\[
 \exp\left(2S_1+2S_2+(e^2-5)S_3-\frac{2\log H}{\log U}\right).
\]
Indeed multiply each term by \((d/H)^{2/\log U}\) to majorize
the tail and divide by P. Use \(\log(1+x)\le x\) on the local ratios
and \(e^{2v}-1\le2v+2v^2+(e^2-5)v^3\) for \(0\le v\le1\).
Interval arithmetic gives \(11.97676<S_0<11.97771\), a tail fraction
below 0.12738, mean above 138,761 per label after subtracting the
empty product, and second moment below \(4.033\cdot10^{15}\).

For the actual uniform interval of Z integers, the CRT gives a
probability error of at most the number of root classes divided by Z.
For each d the class count is at most \(H^{1/88}\). Even summing
over every pair of labels and products, the absolute error in the
second raw moment of \(\sum_j X_j\) is at most
\[
              m^2 H^{2+2/88}/Z < 2^{-552000}.
\]
The mean error is at most \(m H^{1+1/88}/Z\), which also makes
the change in the square of the mean negligible, using the upper
bound \(m H^{1+1/88}\) on the sum.

For \(m\ge350000000\), Chebyshev's inequality using the unrounded
bounds gives probability below **0.007669** that
\(\sum_j X_j<100000m\). For a fair mask, Hoeffding's inequality
bounds the chance of a smaller m by \(10^{-100}\). This proves
the opening statement for one mask independent of the draw.
A mask selected after inspecting the labels would need its own
analysis.

Writing just the larger spatial coordinate of each of 35 trillion
terms in full would require over **726 decimal exabytes**, around
72 years at 320 GB/s. The sparse line sieve can count a progression
without writing these coordinates. Its direct direction loop is
still exponential in the target bit length.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B -u grid_parallel_sqjointindef.py
~~~
