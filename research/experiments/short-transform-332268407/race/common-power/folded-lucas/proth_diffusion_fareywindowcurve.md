# Which shared quadratic windows can contain large factors?

One reduced-exponent center admits a certificate excluding **all
67,108,864 labels at once**. The certificate uses the gcd of
two univariate resultants. A separate check using only the first row
excludes every label by small-prime congruences on its discriminant.

There is also a structural limit. With degree at most \(D\) in the
label parameter, three independent rows over \(\mathbb Q(s)\) allow
at most \(3D-2\) distinct labels with large endpoints. With two,
every proper hit outside at most \(2D\) exceptional labels gives
a factor through a single coefficient gcd. A split quadratic has
a similar restriction even on its own. A single irreducible
quadratic leaves a question about integer square values.
[Replay](proth_diffusion_fareywindowcurve.py)

## Setup and the exact exclusion test

Write \(F=1+A s^2\) for a fixed positive integer \(A\),
\(C=C(s)\in\mathbb Z[s]\) and \(X\ge1\).
A large endpoint at \(s\) is an integer \(|e|\le X\) with
\(g=\gcd(F(s),C(s)+e)\ge\sqrt{F(s)}\).
It gives a proper factor when \(g<F(s)\).
These include at least one endpoint of every
[mixed pair](proth_diffusion_fareyjump.md).

Use the rows of the [shared lattice](proth_diffusion_fareywindow.py).
A row \(h=(h_0,h_1,h_2)\) gives \(H(s,e)=h_0+h_1e+h_2e^2\)
with coefficients of degree at most \(D\) in \(s\). Require
\[
  F\mid H(s,-C(s)),\qquad
  N_h(s)=|h_0(s)|+X|h_1(s)|+X^2|h_2(s)|<\sqrt{F(s)}
\]
throughout the range of interest. The first condition is polynomial
divisibility over the integers. The second follows, for example,
by summing absolute scaled coefficients at a uniform bound on
\(|s|\) and comparing with the smallest \(\sqrt F\) in the range.
Every large endpoint has \(H(s,e)=0\) exactly since \(g\) divides
this value.

Stack the short rows into a matrix with three columns. For any
three rows its determinant \(T(s)\) vanishes at each large
endpoint because the matrix kills \((1,e,e^2)^t\).
Also \(F\mid T\), since modulo \(F\) the first column equals
\(C\) times the second minus \(C^2\) times the third. If any
minor is nonzero, \(T/F\) has degree at most \(3D-2\), bounding
the number of distinct labels. A gcd over several minors can
remove all remaining possibilities.

Independence over rational numbers gives another bound. If \(r\)
short rows are independent as coefficient vectors, and \(t\)
distinct labels have hits, then
\[
             \min(t,D+1)\le 3(D+1)-r .
\]
Take one evaluation vector per hit, with entries \(s^i e^j\).
Its \(j=0\) block is a Vandermonde matrix of rank
\(\min(t,D+1)\), and all \(r\) rows annihilate the evaluations.
In particular more than \(D+1\) independent short rows cannot
all be multiples over \(\mathbb Q(s)\) of a single row. The
multipliers of a primitive polynomial row would be polynomials
of degree at most \(D\).

## Two rows give a coefficient sieve

Suppose \(v=h\times k\) is nonzero as a polynomial vector. At
any large endpoint
\[
             v_1=e v_0,\qquad v_2=e^2 v_0 .
\]
Indeed the first column is then a linear combination of the
others with coefficients \(-e,-e^2\). Applying the same argument
modulo \(F\) yields \(F\mid v_1+C v_0\) and \(F\mid v_2-C^2 v_0\).
Thus \(P=v_1^2-v_0v_2\) vanishes at every large endpoint and is
divisible by \(F\). If nonzero, \(P/F\) gives at most \(4D-2\)
labels. Up to sign \(P\) is the quadratic resultant in \(e\).

The following test also works when \(P\) vanishes identically.
Set \(q=F(s)/g\). Since \(F(s)\mid v_0(s)(C(s)+e)\),
\[
              q\mid v_0(s),\qquad
 |v_0(s)|\le N_h(s)N_k(s)/X^3<F(s)/X^3.
\]
For \(q>1\) and \(v_0(s)\ne0\),
\(\gcd(F(s),v_0(s))\) is a proper nontrivial factor.
At a hit with \(v_0(s)=0\) all three components vanish.
There are at most \(2D\) such \(s\) by any nonzero component.
If \(v_0\) is nonzero and the range has more than \(2D\)
labels, then \(F\nmid v_0\), by the strict size bound. Hence
all these nonexceptional cofactors \(q\) divide one fixed
nonzero integer \(\operatorname{Res}_s(F,v_0)\), by the integer
Bézout identity for the resultant. A direct gcd avoids having
to factor that integer.

## A single split row

A linear row \(c+a e\) gives \(q\mid a(s)\) by the same
argument. Now suppose that a quadratic row splits over
\(\mathbb Q(s)\). Gauss's lemma gives
\[
 H=u(s)(a(s)e+b(s))(d(s)e+f(s))
\]
with integer polynomials. The irreducible \(F\) divides at least
one of \(u,b-aC,f-dC\). If \(F\mid u\), the norm bound forces
all coefficients to vanish at all labels. This is impossible
for a nonzero row on more than \(D\) labels. Interchange factors
as needed to get \(F\mid b-aC\).

Away from the at most \(D\) zeros of \(h_2=uad\), every hit
satisfies \(ae+b=0\). To see this, \(g\mid ae+b\) by the
congruence. If the other factor vanishes, then
\(g\mid \partial_eH=ud(ae+b)\). At any root
\[
 |\partial_e H|=\sqrt{h_1^2-4h_0h_2}
 \le |h_1|+2\sqrt{|h_0h_2|}\le N_h(s)/X<g.
\]
So the derivative vanishes and \(ae+b=0\) follows since \(ud\ne0\).
Consequently \(q\mid a(s)\) and \(0<|a(s)|\le|h_2(s)|<\sqrt{F(s)}\).
All proper hits here give a nontrivial gcd with \(a(s)\).

An irreducible quadratic still requires the discriminant to be a
square. For each small prime \(p\), keep every class of \(i\bmod p\)
where \(h_1^2-4h_0h_2\) at \(s=3073+6i\) is a square, including
zero. This condition is necessary even when the degree drops after
specialization. The screen is valid for every quadratic row.
Its strength depends on the coefficients. For instance a polynomial
congruent to one modulo every chosen prime passes all the tests.

## Replays

Use \(A=29\cdot 2^M\), \(X=256\), and an affine \(C\) with two
successive draws from \([0,A)\) using Python Random seed 120521
reset for each exponent. The replay verifies polynomial divisibility
and the exact norm inequality for every selected row after LLL.

| \(M\) | Range | \(D\) | Short rows | Nonzero minors with rows 1 and 2 | Degree of first minor |
|---:|---|---:|---:|---:|---:|
| 511 | \(1\le s\le32\) | 12 | 28 | 26 | 33 |
| 2431 | \(3073\le s\le 2^{29}\) | 8 | 16 | 14 | 21 |

Both primitive gcds of minors equal \(s^6F\). Taking the two
resultants of row 1 with rows 2 and 3 instead gives primitive
gcd \(s^8F\). Neither gcd has a positive real root. The second
range contains all \(2^{26}\) progression labels, covering
34,426,847,232 offsets with one certificate.

For \(M=2431\) the first discriminant has degree 14. The primes
5 through 19 leave 1,882,978 possible indices. Including masks
through 251 leaves zero. A positive control on 4,096 indices
retained all five planted square values and agreed with direct
integer testing.

A second positive control uses \(A=29\cdot 2^{59}\),
\(C=(A+1)s^2/31\), \(L=31e+s^2-1\). The three rows
\(L,eL,(e-1)L\) satisfy the conditions on \(1\le s\le160\)
with \(X=1024\). All 11 large proper hits among 327,840 offsets
obeyed \(L=0\) and \(q=31\). The cross product gave \(v_0=31^2\).
This example illustrates how a branch can find many factors
already encoded in its leading coefficient.

The final low-priority single-thread M4 replay took 0.3148 CPU
seconds for controls and the first certificate, 2.0595 for the
whole progression certificate, and 0.2268 for the discriminant
screen. Elapsed time was 2.96 seconds and peak resident memory
was 37,240,832 bytes. Development runs were additional. GPU and
Colab use was zero. The full progression result uses a reduced
exponent and a fixed radius. Prize-size lattice construction and
a center yielding many new factors remain open.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_fareywindowcurve.py
~~~
