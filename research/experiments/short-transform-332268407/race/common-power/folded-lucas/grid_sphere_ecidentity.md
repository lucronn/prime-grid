# An exponent pattern that removes whole CM grid progressions

On the [two-exponent grid](grid_sphere_autoec.md) at
\(L'=332192903\), the trial screen through 401 leaves 37,869,097
positions. An exact norm identity eliminates **2,487,106 more**.
For example, at \(b=604\) the replay constructed a **2,199,954-bit
proper divisor** and independently checked the original candidate
modulo that divisor. This grid has 100,000,029 decimal digits per
candidate. [Executable checks](grid_sphere_ecidentity.py)

The production level \(L=332192831\) is prime, so this rule adds
zero exclusions there. A further test of sparse polynomial
factorizations explains why the same construction resists several
changes of coordinates. For all its labels the families of lines
below yield just one irreducible polynomial after removing factors
that evaluate to one.

## Which exponents to skip

Let \(w=\sqrt{-7},\ \lambda=(1+w)/2,\ a=L-b\). Write
\[
 N_{L,b}=|1+\lambda^a\bar\lambda^b|^2
        =1+2^L+2^b S_{L-2b},\qquad S_j=\lambda^j+\bar\lambda^j.
\]
If \(d>1\) divides both L and b, it is odd for these levels. With
\(z=\lambda^{a/d}\bar\lambda^{b/d}\) take norms in
\[
             1+z^d=(1+z)(1-z+z^2-\cdots+z^{d-1}).
\]
Consequently \(N_{L/d,b/d}\mid N_{L,b}\). Here \(L/d\) is odd and
at least three since \(0<b<L/2\). The smaller norm lies between
\((2^{L/(2d)}-1)^2\) and \((2^{L/(2d)}+1)^2\), strictly between
one and the original norm. The smaller exponents need no elliptic
test. Skip every label with **\(\gcd(L,b)>1\)** before testing.

At \(L'=L+72=7^2\cdot17\cdot19\cdot139\cdot151\) keep the same
classes \(3\le b<L'/2,\ b=0,3\bmod4\). The bounds
\((15/16)2^{L'}<N<2^{L'+1}\) give the digit count.
A composite level changes the treatment of nonsplit primes.
Any inert odd p dividing a norm would force \(2^{L'}=1\bmod p\)
since both coordinates of \(1+z^d\) would vanish. The replay
checks that this fails at every inert prime through 401. The
ramified prime seven gives \(N=2\bmod7\). For each split prime
the two orientations of \(\lambda\) and the trace recurrence
agree on every class modulo \(p-1\).

| Stage | Additional exclusions | Remaining |
|---|---:|---:|
| Trial primes through 401 | | 37,869,097 |
| \(7\mid b\) | 0 | 37,869,097 |
| \(17\mid b\) | 0 | 37,869,097 |
| \(19\mid b\) | 1,993,117 | 35,875,980 |
| \(139\mid b\) | 258,092 | 35,617,888 |
| \(151\mid b\) | 235,897 | 35,381,991 |

The first two rows overlap the original sieve entirely. Prime 29
strikes 0 and 7 modulo 28. Prime 137 strikes 0, 51, 68 and 119
modulo 136. The labels 19, 139 and 604 all pass the trial screen.
For \(b=604\) the smaller norm is
\[
              1+2^{2199953}+16 S_{2199945}.
\]
Its low 64 bits are \(\mathtt{62e88b191d3c7fb1}\).
Direct binary powering of the original trace modulo it gave
remainder zero.

## What can factor at the production level?

Take a primitive integral direction \(D=r+s\lambda\) with
\(\gcd(r,s)=1\). Reverse the parameter if necessary to make
\(r>0\), or \(r=0,s=1\). Consider the integer polynomial
\[
 \begin{split}
 \alpha&=\lambda+DX,\qquad \beta=\bar\lambda+\bar D X,\\
 G_D(X)&=1+\alpha^a\beta^b,\qquad
 F_D(X)=G_D(X)\overline{G_D(X)} .
 \end{split}
\]
The actual label is \(F_D(0)\). Allow **any** s when \(0\le r\le2\),
and allow \(r\le5\) when \(r+4s=0\bmod7\). This includes fixed
trace, fixed difference, uniform scaling and infinitely many
oblique lines.

For every production b, \(F_D/E_D^2\) is primitive and irreducible
over the rationals, with
\[
 E_D(X)=
 \begin{cases}
 1+X & (r,s)=(1,1),\\
 1-7X+7X^2 &(r,s)=(1,-2),\quad 3\mid L-2b,\\
 1 &\text{otherwise}.
 \end{cases}
\]
In particular \(E_D(0)=1\). This concerns formal identities.
The residual integer can still be composite.

### Conversion to one sparse polynomial

Use \(K=\mathbb Q(w)\). For \(r=0\) we have
\(G_D=1+\lambda^a\bar\lambda^b(1+X)^L\). At the prime \(\lambda\)
the valuation of \(1+X\) at any root must be \(-a/L\) in lowest
terms. This forces extension degree at least L and proves
irreducibility over K.

For \(r>0\) put \(u=-\alpha,\ v=-\beta\). At a root,
\(u^a v^b=1\) since L is odd. As \(\gcd(a,b)=1\), take
\(bi-aj=1\). Then \(t=u^i v^j\) has
\(u=t^b,\ v=t^{-a}\). The equation
\(\bar D\alpha-D\beta=rw\) gives
\[
                   f(t)=\bar D t^L+rw\,t^a-D=0 .
\]
Conversely \(X=(-t^b-\lambda)/D\) recovers the root. These maps
preserve fields of definition. When \(r+4s=0\bmod7\), divide
f by w throughout, since \(D=0\bmod w\). The squared absolute
value J of the middle coefficient is then \(r^2\), and in all
other cases \(J=7r^2\). In the range stated, \(J\le28\).

### Why a factor must equal its conjugate reciprocal up to scale

For a polynomial h write
\(h^\#(T)=T^{\deg h}\bar h(1/T)\), with coefficient conjugation.
In any factorization \(f=gh\) over K take integral factors.
The ring \(\mathbb Z[\lambda]\) is norm Euclidean, since rounding
the imaginary and then real coordinate gives squared error at
most \(7/16+1/4<1\).

Put \(k=gh^\#\). The autocorrelation identity
\(kk^\#=ff^\#\) fixes both the total squared coefficient norm
and the product of the endpoint magnitudes. The two endpoint
magnitudes in f are equal, so their sum of squares already
minimizes that sum among the possible endpoints of k.
Every nonzero integral coefficient contributes at least one.
Thus k has \(n\le J+2\le30\) occupied positions.

The next step permits treating a and \(b=L-a\) as independent
formal exponents while preserving this whole autocorrelation.
Write the positions as \(0=x_1<\cdots<x_n=L\). Mark every
positive gap equal to a or \(L-a\) by the corresponding equation.
Equate pairs of equal gaps. Substitute the two known endpoints.
These are homogeneous linear equations in the interior positions
and the two parameters a,L.

If these equations forced a relation on a,L, choose a basis of
h interior columns and add the a column to increase rank by one.
This is possible because the actual solution has \(L\ne0\).
A nonzero square minor C of order \(h+1\) gives
\(Ca=cL\) with c integral, by substitution of the actual solution.
Hence \(|C|\ge L\). But if the minor has j marked rows, expand
in the a column. Each of the j remaining determinants in this
expansion has \(h+1-j\) unmarked rows, each a sum of two directed
incidence rows. All other rows are single incidence rows, with
columns possibly deleted. Every square incidence minor has
absolute value at most one, by expanding in a row with at most
one entry or using the zero row sums. Consequently
\[
             |C|\le j\,2^{h+1-j}\le2^h\le2^{28}<L .
\]
This contradiction proves that the positions can be lifted to
rational linear forms in a,b. Choose free coordinates to recover
the original positions on specialization. No additional equalities
can appear in the lifted gap pattern, since they would specialize
to equalities of the original gaps.

Clear a common denominator e. Replace the powers at a and b by
\(U^e,V^e\). The lifted autocorrelation holds as a Laurent
polynomial identity, taking conjugates and inverting both
variables. The lift of f has shape
\[
                A U^e V^e+B U^e+C,\qquad ABC\ne0 .
\]
It is irreducible over the complex numbers by Eisenstein in V
at a simple root of \(B U^e+C\). Its conjugate reciprocal is a
different irreducible up to Laurent units, since the three
exponents form a triangle without central symmetry. Unique
factorization forces the lift of k to equal one of these two
up to a scalar and monomial. On specializing back, the endpoints
are 0 and L. Thus \(k\) is a scalar multiple of f or \(f^\#\).
Cancelling the common factor proves \(h\sim h^\#\) or
\(g\sim g^\#\).

### The possible common roots

The unscaled f and its conjugate reciprocal have common roots only
when \(t^a=t^b=y\). Put \(m=a-b\). Then \(t^m=1\) and
\[
                   \bar D y^2+rw\,y-D=0 .
\]
The order of y is odd and its degree over the rationals is at
most four. Order five is excluded since the unique quadratic
subfield of \(\mathbb Q(\zeta_5)\) is real. Thus \(y=1\) or y is
a primitive cube root. As \(\gcd(a,m)=1\), y determines t.

For \(y=1\) this requires \(s=r=1\). The root is simple by the
derivative at one and gives \(X=-1\). For a primitive cube root
the equation must be proportional to \(y^2+y+1\), forcing
\(r=1,s=-2\) and \(3\mid m\). The two roots are simple since
the two derivative terms have different magnitudes. Here
\(\alpha^2-\alpha+1=0\) gives the quadratic in the statement.
These exceptional factors are themselves conjugate reciprocal in
the t coordinate, up to scale.

After their removal there is precisely one irreducible factor
over K. Otherwise splitting off one remaining factor contradicts
the reciprocal conclusion, because all common roots of f and
\(f^\#\) were just removed. The root correspondence therefore
gives one irreducible factor of \(G_D/E_D\) over K, with full
remaining degree.

The two conjugates of this factor are distinct. For \(r>0\)
the ratio of the second leading coefficient to the first in
\(G_D\) is \(a\lambda/D+b\bar\lambda/\bar D\), with nonzero
imaginary part. Removing \(E_D\) changes it by a real number.
For \(r=0\) both conjugates equal one at \(X=-1\) but have
different leading coefficients. Their product is irreducible
over the rationals.

Finally, a prime dividing every coefficient of \(F_D\) would
make one of the two polynomial factors vanish identically over
the algebraic closure of its residue field. That requires both
linear terms \(\alpha,\beta\) to be nonzero constants, so both
D and \(\bar D\) vanish. Primitivity of \((r,s)\) leaves only
the repeated-root prime seven, excluded by \(F_D(0)=2\bmod7\).
The polynomial therefore has content one.

## Lifting the norm variable alone

In the fixed-trace case \(D=1-2\lambda\), write
\(T=\alpha\beta=2-7X+7X^2\), and set
\[
 H(T)=1+T^b S_{a-b}(T)+T^L,\qquad
 S_0=2,\quad S_1=1,\quad S_j=S_{j-1}-T S_{j-2}.
\]
Then \(H(T)/(T-1)^{2[3\mid a-b]}\) is irreducible, by the preceding
result after substitution. It stays irreducible on replacing
\(T\) by \(2Z^k\) for any positive k.

Indeed a root \(T_0\) of the residual polynomial is a unit and
has the form \(x(1-x)\), where
\(1+x^a(1-x)^b=0\). That last polynomial is squarefree modulo
two. Its derivative there has no roots other than zero or one,
since a,b have opposite parity, and neither is a root of the
polynomial. Hence two is unramified in \(\mathbb Q(x)\) and
in \(\mathbb Q(T_0)\). At a prime over two,
\(Z^k-2/T_0\) is Eisenstein. Taking reciprocals supplies the
required degree k over \(\mathbb Q(T_0)\). The removed factors
still evaluate to one at \(Z=1\).

## Replay

Direct polynomial factorization over the rationals confirmed
the residual prediction on 160 smaller lines at levels 23 and 47,
including 22 with exceptional factors. Those examples test the
formula below the uniform production size bound. In 54 additional
controls with noncoprime exponents, the smaller norm divided both
the polynomial and the integer value. The screen, expanded divisor
and reduced checks took 4.066 CPU seconds on one low-priority
thread.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_sphere_ecidentity.py
~~~
