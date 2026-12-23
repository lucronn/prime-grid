# Removing both Mersenne factors from early trace collisions

For all **312,990** [matched midpoints](grid_record_midpoints.md)
remaining after the viewer screen, one grouped check evaluated an
early necessary condition at trace index \(512P^2\). It used 19 shared
integers of **1,766 to 5,558 bits** and removed **zero** labels.
The two factors of \(P\) can be omitted exactly for these early
collisions. At the final prime test the same removal changes the result.

[Replay](grid_record_trace_short.py) ·
[Proper-divisor exclusion and a certificate](grid_record_minus.md)

## Trace and seed

Take \(P=2^{136279841}-1,\ s=59633129,\ k=(s-1)/2\) and
\[
 Y=2^kaP,\quad N=2Y^2-1=BP^2-1,\quad B=2^s a^2,
 \qquad 1\le a<2^{29}\text{ odd}.
\]
In particular \(2Y\) is a square root of two modulo \(N\).
Write \(V_0=2,\ V_1(X)=X,\ V_{r+1}=XV_r-V_{r-1}\), so
\(V_r(z+z^{-1})=z^r+z^{-r}\) and \(V_{rs}=V_r\circ V_s\).

Choose a starting trace \(t\) with Jacobi signs
\[
                  (t-2\mid N)=1,\qquad (t+2\mid N)=-1 .
\]
If \(N\) is prime, \(X^2-tX+1\) has a root \(z\) in the norm-one
group over \(\mathbf F_N\) of order \(N+1\). Its discriminant is a
nonsquare. In this group \(z\) is a nonsquare, since \(z=w^2\)
would give \(t+2=(w+w^{-1})^2\) in \(\mathbf F_N\).
The order of \(z\) therefore has two-part exactly \(2^s\).
For \(v_2(r)<s-3\),
\[
               V_r(t)\notin\{2,-2,0,2Y,-2Y\}\pmod N .        \tag{1}
\]
Indeed these are the traces of elements of orders \(1,2,4,8\).
At \(r=2^{s-3}a^2P^2\), the order of \(z^r\) is exactly eight,
so a prime must now give \(V_r(t)^2=2\bmod N\).

Taking the Jacobi signs of \(2\pm2Y\) alone is automatic for \(s\ge4\).
For any prime \(q\mid N\), we have \(q=\pm1\bmod8\). Both square
roots of two are traces of primitive eighth roots. Adding two to
either trace gives a square precisely when a primitive sixteenth
root has its trace in \(\mathbf F_q\), i.e. \(q=\pm1\bmod16\).
This sign is a character on the four classes \(1,7,9,15\bmod16\).
Its product with multiplicities is one since \(N=-1\bmod16\).

## Why the early gcd is small

Suppose \(N\) is composite. No prime \(q\mid N\) is \(0,1,-1\bmod P\).
For the two unit classes use the
[divisor exclusion](grid_record_minus.md#single-location), which
requires only that \(B\) be an even nonsquare below \(P-1\).

It follows that \(V_P\) permutes \(\mathbf F_q\).
In fact every trace is \(z+z^{-1}\) over \(\mathbf F_{q^2}\), and
\(P\) is invertible modulo \(q^2-1\). Raising to that inverse power
gives the inverse trace map. Its derivative condition also holds.
For \(z\ne\pm1\),
\[
         V'_P(z+z^{-1})=P\frac{z^P-z^{-P}}{z-z^{-1}}\ne0.
\]
At either endpoint the derivative is \(P^2\). Thus when two inputs
agree modulo \(q\), the divided difference is a unit modulo \(q\).
When they differ modulo \(q\), so do their images. For all \(x,y\)
this proves the exact identity, including repeated factors,
\[
       \gcd(V_P(x)-V_P(y),N)=\gcd(x-y,N).                       \tag{2}
\]

Every target \(c\) in (1) is fixed by \(V_P\bmod N\), since
\(P=-1\bmod8\). Direct substitution gives \(V_7(c)=c,\ V_8(c)=2\),
using \(c^2=2\) at the order-eight targets. The trace recurrence
then repeats with period dividing eight.
For \(v_2(r)<s-3\), (1) at primes and (2) at composites give
\[
 \boxed{\displaystyle
 \gcd(V_{rP^2}(t)-c,N)=\gcd(V_r(t)-c,N).}                       \tag{3}
\]
For \(c=2\) alone the same applies for \(v_2(r)<s\).

In particular (3) makes the gcd with \(V_{512P^2}(t)-2\)
available from nine scalar doublings \(x\mapsto x^2-2\).
This gcd also catches all hits to any of the five targets at
\(V_{2^jP^2}(t)\) for \(0\le j\le6\), since three more doublings
send every target to two. The large index has over 272 million
bits. The reduction changes the **collision test** only. It does
not recover the large-index trace.

## Sharing the computation

Use \(t=d^2+2\), trying odd \(d=3,5,\ldots,43\) until the signs
hold. The first sign follows from coprimality. The second is
\((N\mid d^2+4)\) by reciprocity, so a table of the midpoint
residues modulo \(d^2+4\) determines the group. The first three
choices covered 170,754, 73,994 and 32,428 labels, respectively.
Nineteen choices covered the whole file.

For each group compute \(W=V_{512}(t)-2\) exactly once and reduce
\(C=2^s P^2\bmod W\) by small modular powers. The replay multiplies
one reduced term at a time and checks
\[
                \gcd\left(W,\ \prod_{a\ {\rm in\ group}}
                        (Ca^2-1)\bmod W\right)=1 .
\]
All 19 checks passed. The total bit length of the 19 moduli
was 82,778. The replay verifies the original label digest.

The cost grows quickly with extra doubling depth. For \(t>2\),
\(V_{2^j}(t)-1\ge(t-1)^{2^j}\) by the doubling recurrence.
At the smallest seed \(t=11\), already \(j=27\) gives a shared
integer wider than any candidate. At the terminal index
\(2^{s-3}a^2P^2\), (2) still holds at composites, but (1) has
expired. Prime inputs must hit the order-eight targets at this
index. Replacing the terminal test by its version with \(P^2\)
removed would lose this distinction.

## A limit on universal early character filters

Assume \(N\) prime and let \(F\in\mathbf F_N[X]\) have degree
\(d>0\) and a root of odd multiplicity outside \(\{2,-2\}\)
over the algebraic closure. For a positive integer \(r\) with
\(rd\le\sqrt N/8\), **both signs** of
\[
                         (F(V_r(t))\mid N)
\]
occur among the starting traces with the two specified signs.

Indeed the indicator for these starts is
\((1+\chi(t-2))(1-\chi(t+2))/4\), with \(\chi\) the quadratic
character. It also works at \(t=\pm2\) since \(N=3\bmod4\).
There are \((N+1)/4\) such starts, by the standard quadratic sum
\(\sum_t\chi(t^2-4)=-1\).
The chosen root has simple preimages under \(V_r\), none at
\(\pm2\), by the same derivative formula and \(r<N\).
Thus each of
\[
          F(V_r(t))(t-2)^i(t+2)^j,\qquad 0\le i,j\le1
\]
is nonsquare even over the algebraic closure.
Applying the Weil bound to the four character sums gives an
absolute bound \(rd\sqrt N\) for the sum over admissible starts.
At most \(rd\) starts give zero. Each sign occurs at least
\[
       \tfrac12\big((N+1)/4-rd-rd\sqrt N\big)>0
\]
times. If the only odd-multiplicity roots are at the endpoints,
the nonzero signs already follow from the initial characters.
For odd \(r\), \(V_r(X)\mp2\) is \(X\mp2\) times a square.
For even \(r\), \(V_r(X)+2\) is a square and \(V_r(X)-2\) is
\(X^2-4\) times a square, by the trace formula.

The bound includes \(r=2^sa^2,\ d<2^{106463243}\) and
\(r=a^2P,\ d<2^{29816532}\), using \(\sqrt N>Y\).
It rules out requiring one such sign for every admissible start.
A condition using extra structure of a particular seed would
need a separate argument.

## Checks

The scaled sweep used 12 prime and 150 composite labels, nine with
repeated factors. All 20,870 early gcd comparisons agreed, including
1,162 nonunit gcds. Removing \(P^2\) at the terminal check changed
103 prime seed cases. A separate full enumeration at \(N=25087\)
verified 25 of the sign bounds with 6,272 admissible starts each.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_record_trace_short.py
~~~
