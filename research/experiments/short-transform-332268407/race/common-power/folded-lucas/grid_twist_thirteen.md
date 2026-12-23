# Seven matches in a strip of Prime Grid

At \(e=27\) the number \(2^{27}-13x^2\) occurs in the highlighted
strip when \(x=|29+162j|\) and \(-20\le j\le19\). Every value in
the strip leaves remainder one on division by 81. Seven of its 40
values have an odd number of positive representations as \(y^2+2z^2\).
Six are prime. The seventh shows exactly how a composite can match.

[Full-resolution plot](<../../../../../figures/Six primes in one strip.png>) ·
[Prime Grid](<../../../../../../Explore Prime Grid.html>) ·
[Replay](grid_twist_thirteen.py) · [Plot source](grid_thirteen_picture.py) ·
[Jump to the prize exponent](grid_thirteen_bands.md) · [Primality certificate](grid_thirteen_certificate.md)

Search the original grid for **133743475**. Its upper pixel is at
(27803, 12301) counting from zero. At \(x=191\),
\[
 2^{27}-13\cdot191^2=10495^2+2\cdot3435^2=25\cdot5349739 .
\]
The representation is unique, but the two coordinates have a common
factor of five. For comparison, the next match down the highlighted
strip has \(x=353\) and gives the prime **132597811** at (26622, 12336).
The plot groups the original numbers by \(x\) after choosing its sign
to have odd remainder from 1 through 81 modulo 162. At remainder 81
use the positive sign. Each label occurs once.

## Which pixels are prime?

Take \(e\ge4\), positive odd \(x\), and \(n=2^e-13x^2>0\). Write \(c(x)\)
for the number of positive integer pairs with \(y^2+2z^2=n\). Since
\(n=3\bmod8\), both coordinates are odd and nonzero. For these inputs
\[
 \begin{aligned}
 c(x)&\equiv \tau(n)/2\pmod2,\\
 n\text{ prime}&\ \Longleftrightarrow\
           c(x)=1\ \text{and the unique pair has }\gcd(y,z)=1 .
 \end{aligned}
\]
Here \(\tau\) counts positive divisors. The ring \(\mathbf Z[\sqrt{-2}]\)
is norm Euclidean by rounding the two coordinates. Primes \(1,3\bmod8\)
split, and primes \(5,7\bmod8\) are inert. An odd valuation at any
inert prime gives zero representations. In that case there are at least
two odd inert valuations since \((-2/n)=1\), so \(\tau(n)/2\) is even.
Otherwise, distributing each split factor between the two conjugates
and allowing for signs gives
\[
 c(x)=\frac12\prod_{p\equiv1,3\bmod8}(1+v_p(n)).
\]
The omitted inert factors contribute odd multipliers to the divisor
count. A count of one forces a single split prime to exponent one.
Any extra inert factor then divides both coordinates. This proves both
tests. An odd count alone is equivalent to \(n=p s^2\) with \(p\)
prime and \(v_p(s)\) even.

The replay runs the HTML's own numberAt on the two mirrored copies
and smallFactor once per visible number. The factorization and
primality routines in FLINT provide independent checks. Counts for
a label use all representations before any clipping to visible pixels.

| \(e\) | Visible labels | Odd count | Exactly one | One and coprime | Viewer primes |
|---:|---:|---:|---:|---:|---:|
| 19 | 100 | 31 | 27 | 25 | 25 |
| 21 | 201 | 41 | 38 | 33 | 33 |
| 23 | 402 | 71 | 66 | 55 | 55 |
| 25 | 803 | 145 | 137 | 121 | 121 |
| 27 | 1,607 | 273 | 262 | 227 | 227 |
| 29 | 3,188 | 485 | 464 | 405 | 405 |
| Total | 6,301 | 1,046 | 994 | 866 | 866 |

At 29 the viewer clips 25 labels, of which two were odd and one was
prime. The following total always counts the full curve.

## An exact count without visiting the pixels

For \(m\ge2\) let \(P(e)=\sum_x c(x)\). Then
\[
 \boxed{P(2m)=2^{m-2},\qquad
        P(2m+1)=(2^{m-1}+(-1)^m)/3 .}
\]
In particular **every odd exponent from five onward has an odd
number of matching labels**. There can be many more than one match.
This total gives no individual \(x\).

Consider \(13x^2+y^2+2z^2=2^e\) with all three coordinates odd.
Choose \(x>0\), then give \(y\) the unique sign making \(y=x\bmod4\)
and give \(z\) the unique sign making \(z=x\bmod4\). Set
\(v=(a,b,c)=(x,(z-x)/2,(y-x)/4)\). The norm is
\[
 v^t G v=2^{e-2},\qquad
 G=\begin{pmatrix}4&1&1\\1&2&0\\1&0&4\end{pmatrix}.
\]
Modulo 16 the original equation forces \(y^2=x^2\bmod16\), so \(c\)
is even. The selected vectors have direction \(100\) modulo two.
Conversely every vector in that direction with \(a>0\) gives a
positive solution after taking absolute values.

Call a vector primitive here if it is nonzero modulo two. When its
norm is divisible by four, reducing the norm divided by two modulo
two gives \(ab+ac+b=0\). Its possible directions are
\(001,100,110\), called \(A,B,C\), respectively. Use the matrices
\[
 A=\begin{pmatrix}-2&0&0\\0&-2&0\\1&0&2\end{pmatrix},
 \qquad B=\begin{pmatrix}-2&-1&-1\\0&2&0\\0&0&2\end{pmatrix},
 \qquad S=\begin{pmatrix}1&0&0\\-1&-1&0\\0&0&1\end{pmatrix},
 \qquad C=SBS .
\]
The symmetry \(S\) changes the sign of \(z\) and exchanges directions
\(B,C\). Each \(T\) in \(A,B,C\) has \(T^2=4I,\ T^tGT=4G\).
It sends either other direction into its own and sends its own to
zero modulo two.

For a primitive vector \(w\) of norm divisible by 16, its direction
\(T\) specifies a unique parent \(Tw/4\). In direction \(A\) the norm
condition gives \(a=2\bmod4\). In direction \(B\) it gives
\(b+c=2\bmod4\). These congruences make the respective parent
integral, and conjugation by \(S\) covers \(C\). The parent must be
primitive because applying \(T\) to it recovers \(w\). Its norm is
divisible by four, so the parent lies in one of the other two
directions. Thus each vector above the seeds occurs exactly once.

Let \(a_e,b_e,b_e\) count the three directions up to overall sign.
The last two counts coincide by \(S\), and \(b_e=P(e)\). At norm four
the representatives are \((0,0,1),(1,0,0),(1,-1,0)\). At norm eight
they are \((1,-2,0)\) and its image under \(S\). These short lists
also follow directly from \(13a^2+(a+4c)^2+2(a+2b)^2\). Hence
\[
 (a_4,b_4)=(1,1),\quad (a_5,b_5)=(0,1),\qquad
 (a_{e+2},b_{e+2})=(2b_e,a_e+b_e).
\]
The two eigenvalues \(2,-1\) give the displayed totals. The replay
checks the individual triples by literal enumeration through \(e=15\)
and the counts, divisor parities and prime flags through \(e=31\).

## An independent field calculation

The [binary field division argument](grid_twist_division.md) first
suggested the multiplier 13. The integer proof above stands on its own.
Here is a separate check using the classical genus-zero parametrization
of \(X_0(13)\). In characteristic two its reciprocal \(j\)-invariant is
\[
 f(u)=\frac{u}{(u^2+u+1)^4(u+1)^6}.
\]
This follows by reducing
\(j=(u^2+5u+13)(u^4+7u^3+20u^2+19u+1)^3/u\).
For an ordinary parameter \(a=1/j\ne0\) the preimages count stable
cyclic subgroups of order 13. The two quadratic twists have the same
action on lines. The possible counts are 0, 1, 2 and 14. A single
line means a repeated nonscalar Frobenius eigenvalue modulo 13.

At degree \(2d\) and trace \(Z\), set \(h=2^{d+1}, L=h-Z, R=h+Z\).
As in the [scalar action argument](grid_cube_trace.md), a repeated
root requires \(13\mid LR\), and scalar action requires the index of
the Frobenius order in the endomorphism ring to be a multiple of 13.
Thus the number with one preimage is
\[
 [13\mid LR]\big(H(LR)-[169\mid LR]H(LR/169)\big).
\]
On \(L=3,R=5\bmod8\) divide this count by the two-part of \(2d\)
and take parity. In the local conductor product at 13 only the top
term survives. It is odd exactly when 13 divides the squarefree
part. The two-prime condition in the division argument forces
\(R=13x^2\), since 13 is 5 modulo 8. The other factor must have odd
divisor-pair count. The resulting bit is \([R=13x^2]\,(\tau(L)/2\bmod2)\),
including \(13\mid x\).

Writing \(D_n=\sum_{u\in\mathbf F_{2^n}} f(u)\) with poles omitted, the
sum on the selected traces is \(D_{2d}+D_d^2\). Indeed the orbits
outside the half-degree subfield with absolute trace zero sum to zero.
On the subfield the preimages gained in the quadratic extension occur
in pairs. Frobenius permutation gives \(D_d=D_d^2\).

One can compute \(D_n\) directly. In \(v=u+1\) the principal part at
zero is \(v^{-6}+v^{-5}+v^{-2}+v^{-1}\) with finite part zero.
At either root \(\xi\) of \(v^2+v+1\), writing \(w=v+\xi\), it is
\[
 \xi^2 w^{-4}+w^{-3}+w^{-2}+\xi w^{-1}
\]
with finite part \(\xi^2\). For even \(n\ge4\) all poles are rational,
each principal part sums to zero off its own pole, and deleting the
other poles leaves the sum of the finite parts, one. For odd \(n\ge3\),
expanding \(\sum_v(v+X)^{-1}=1/(X^{2^n}+X)\) at \(X=\xi\) gives one
for the sums of inverse powers 1 through 4. The two nonrational
principal parts give equal contributions and each vanishes at zero.
The first two fields give zero directly. Thus \(D_n=1\) precisely at
even \(n\ge4\). For \(d\ge2\) the corrected sum \(D_{2d}+D_d^2\)
agrees with \(P(d+2)\bmod2\).

The replay tested the rational sum through degree 18. On the even
degrees it checked 349,515 nonzero parameters, 1,022 integer trace
counts against reduced quadratic forms, and 511 selected traces
against divisor counts. Eleven of those traces had a positive bit.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_twist_thirteen.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --with matplotlib==3.11.2 --python 3.12 python -B -u grid_thirteen_picture.py
~~~
