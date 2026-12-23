# Early elliptic rejections and a quarter-length certificate

Prime **8,353** excludes **290,341** positions that survived the
[fixed-point grid's screen through 401](grid_sphere_autoec.md).
They lie in two bands, \(b=415,432\bmod464\). We found this period
by looking for small primes at which the fixed point reaches infinity
early. Using all 24 selected primes removed **1,310,421** positions.

A separate argument cuts the length of a supplied elliptic certificate
to **83,048,228** degree-two steps before the final constant savings.
Generating that certificate from the fixed point still uses the
remaining three quarters of the original path. [Executable replay](grid_sphere_ecendpoint.py)

## The grid

Use \(\lambda=(1+\sqrt{-7})/2,\ \lambda\bar\lambda=2\),
\(\mathcal O=\mathbf Z[\lambda]\), and
\[
 L=332192831,\quad 3\le b<L/2,\quad b=0,3\bmod4,\quad a=L-b,
 \qquad Z=\lambda^a\bar\lambda^b,\qquad
 \pi=1+Z=X+Y\sqrt{-7},\quad N=\operatorname{Norm}\pi.
\]
The 83,048,207 labels are distinct and have 100,000,007 digits.
At a prime label the [fixed point](grid_sphere_autoec.md#the-point-and-the-endomorphism)
on the curve below satisfies \([Z/2]P=T\). The chosen orientation
for all tests is \(\sqrt{-7}=-X/Y\bmod N\), with an initial check
that Y is invertible. Write
\[
 E:\ -3y^2=(x-7)(x-R)(x-\bar R),\qquad
 R=\lambda-4,\quad P=(-5,4),\quad T=(7,0).
\]
At a prime the order of P is \(2^a\), directly from the endpoints
of the two projections in the fixed-point proof. Indeed \(2^a\)
annihilates P and \([\bar\lambda]^b P\) has order \(2^a\).

## What early characters can see

At every prime divisor p of an input passing the initial unit check,
the curve has rational two-torsion. Use the three square classes
\[
 \Delta(A)=\big(-3(x_A-7),-3(x_A-R),-3(x_A-\bar R)\big).
\]
This is the two-descent homomorphism in the coordinates
\((x',y')=(-3x,9y)\). For each root e of the monic cubic in these
coordinates, the product of the three abscissa differences from e
along a line is a square, by evaluating the line-intersection cubic
at e. At the root itself use the derivative of the cubic, obtained
by cancelling the vanishing factor. At infinity use one. This gives
the stated homomorphism including the tangent and vertical cases.

Put \(d=[-3]\) in the square class group. For P the differences
before multiplying by \(-3\) are \(-12,\bar\lambda^2,\lambda^2\).
For \([\lambda]P\) its abscissa is \((2+7\lambda)/\lambda^2\)
and the differences are
\(16/\lambda^2,\ 4\bar\lambda^4/\lambda^2,\ -3\lambda^2\).
It follows that for *every* CM multiple,
\[
             \Delta([c+f\lambda]P)=(d^f,d^{c+f},d^c).
\]
Hence whenever the three ordinary Jacobi symbols are nonzero, they
are exactly \(((-1)^f,(-1)^{c+f},(-1)^c)\), since
\((-3/N)=-1\). This holds on composite inputs too. Taking products
of these signs or testing them earlier on the path gives no
additional information.

A zero symbol or nonunit projective denominator is useful. If it
occurs at one of the first 12 applications of \(\lambda\),
\(\bar\lambda\) or doubling, a prime divisor p of N has
\([2^{13}]P=O\bmod p\). Indeed the point at that step is infinity
or has order two, and the conjugate map completes each split step
to a doubling. The converse holds for the twelfth rational doubling.
Thus one fixed rational denominator captures all these exceptions.

## Applying the denominator to a band

For each split [viewer prime](<../../../../../../Explore Prime Grid.html>)
in \((401,65536]\), check the denominator after 13 doublings of P.
The 24 primes that give zero are

~~~text
487 653 977 1061 1087 1439 1723 1997 2039 2081 2129 2909
3613 8017 8059 8353 8369 9209 14533 16193 16529 33037 36913 62297
~~~

For 8,353 the denominator first vanishes at doubling seven.
The trace recurrence for \(N_b\) gives exactly 36 zeros in the
period of 8,352. They are \(415+464j\) and \(432+464j\) for
\(0\le j<18\). The following counts use the same initial screen
through 401 and the same set of b values. The comparison group
contains the first 24 split primes after 401, ending at 701.

| Extra primes | Surviving positions | Further exclusions |
|---|---:|---:|
| None | 33,677,010 | 0 |
| 8,353 | 33,386,669 | 290,341 |
| Next 24 split primes | 32,386,248 | 1,290,762 |
| Early denominator primes | 32,366,589 | 1,310,421 |
| Union | 31,318,552 | 2,358,458 |

The counts compare equal numbers of primes in the two groups of 24.
Selecting the denominator primes and filling their longer periods
takes extra work. The hits are ordinary prime divisibility and can
overlap other screens.

## The shorter endpoint

Use \(k=(L+81)/4=83048228,\ v=\lceil b/4\rceil,\ u=k-v\), and set
\[
 \Gamma=\lambda^u\bar\lambda^v,\quad H=Z/\Gamma^3,\quad
 D=\Gamma^4/Z,\quad \Gamma=DH,\quad Z=D^3H^4.
\]
Here \(3u\le a\le4u,\ 3v\le b\le4v,\ u>v\ge1\), so H and D are
algebraic integers and \(|D|=2^{81/2}>64L\).
The proof works whenever L is prime, \(L=23\bmod24\), and these
inequalities hold. The smaller controls use \(k=(L+33)/4\).

Given the abscissa of a point Q, require
\[
                         [\Gamma/2]Q=T.                          \tag{1}
\]
It suffices to test that the abscissa at \([\Gamma/(2\lambda)]Q\)
is \(4\lambda-9\), with a unit projective denominator, by
[the last-step formula](grid_sphere_autoec.md#arithmetic-and-the-last-step).
This takes \(5(v-1)+1+3(u-v-1)=3k-v-7\) modular products after
setup, ranging from **207,620,573 to 249,144,676**.
The replay uses the original abscissa coordinate to check the same
point by the separate degree-two maps.

At a prime input \(Q=[Z/\Gamma]P\) works. Conversely, fix any prime
\(p\mid N\) and reduce the supplied abscissa there. It lifts to
a point over \(\mathbf F_{p^2}\) with Frobenius acting by a sign.
The annihilator of Q as an \(\mathcal O\)-module is exactly
\((\Gamma)\). In fact \(\Gamma\) kills Q, but neither
\(\Gamma/\lambda\) nor \(\Gamma/\bar\lambda\) kills it by (1),
since each of the two conjugate maps sends T to a nonzero point
of order two. The ring is Euclidean for the norm, by rounding the
imaginary coordinate first and then the real coordinate with squared
error at most \(7/16+1/4<1\). So a larger annihilator ideal
would have a generator dividing at least one of the two excluded
scalars.

The evaluation \(\mathcal O\to\mathbf F_p\) on the selected
orientation is the action on differentials. Its kernel has a generator
of norm p dividing \(\pi\). The corresponding endomorphism has degree
p and zero differential, so is Frobenius up to a sign. Indeed every
p here exceeds seven, since \(N\) avoids 2, 3 and 7 and \(-7\)
is a nonsquare at 5. Both short Weierstrass coefficients are
nonzero, leaving just the two signs. Choose the sign of the
generator \(\rho\) so that \([\rho]Q=Q\). Thus \(\rho=1\bmod\Gamma\).
As \(\pi=1\bmod\Gamma\), the cofactor has the same congruence.
If N were composite we would have
\[
             1+Z=(1+\Gamma x)(1+\Gamma y),\qquad
                   x,y\in\mathcal O,\quad 0<|x|\le|y|.           \tag{2}
\]

## Excluding (2) by a decreasing recurrence

Write \(M=|H|,\ G=|\Gamma|=|D|M\). Expanding (2) gives
\[
         x+y=\Gamma t,\qquad (1+\Gamma x)t=x^2+\Gamma H
\]
with \(t\in\mathcal O\). If \(t=0\) then \(Z=-\Gamma^2x^2\),
whose norm is a square, impossible. Since \(M\ge1,\ G>64L\),
\[
 |xy|\le(G^3M+1)/(G-1)^2<2GM,\qquad
 |y|\ge G|t|/2,\qquad |xt|<4M .
\]
Now put
\[
 U_0=H,\qquad U_1=xt-H=(x^2-t)/\Gamma,\qquad
 K=Dt^2-2,\qquad U_{i+1}=K U_i-U_{i-1}.
\]
The initial estimate gives \(|U_1|\le20M/|D|<|U_0|\).
From \(x^2=t+\Gamma U_1\) the first pair satisfies
\((U_0+U_1)^2=t^2(t+D U_0 U_1)\).
The recurrence preserves this quadratic identity. Thus
\[
 U_i^2-U_{i-1}U_{i+1}=t^3,\qquad
             (U_i+U_{i+1})^2=t^2(t+D U_iU_{i+1}).                \tag{3}
\]

Let \(j\ge1\) be the first index with
\(|U_{j+1}|\ge|U_j|\). It exists since the norms are nonnegative
integers. For \(1\le i<j\), \(|U_{i-1}|>(|K|-1)|U_i|>2|U_i|\).
Consequently \(j\le1+\log_2 M\le1+L/8\), using
\(|U_{j-1}|\ge1\).

If \(U_j\ne0\), let \(A_0=|U_j|\), and B and C the smaller and
larger magnitudes of its two neighbors. Then \(B\ge A_0\ge1\),
\(C\ge |K|A_0/2>|D||t|^2 A_0/3\). From (3),
\[
 2A_0^2<BC\le A_0^2+|t|^3,\qquad B<6|t|/(|D|A_0).
\]
For the closer neighbor V this gives \(|U_j+V|\le2B<|t|\).
By the square identity in (3), \(U_j+V=0\), since every nonzero
algebraic integer in this ring has magnitude at least one.
Strict decrease on the left means \(V=U_{j+1}\). Thus the only
two possibilities are \(U_j=0\) and \(U_{j+1}=-U_j\).

### Returning to the initial value

Use \(F_{-1}=0,\ F_0=1,\ F_{i+1}(s)=sF_i(s)-F_{i-1}(s)\).

* If \(U_j=0\), then \(U_{j-1}^2=t^3\). Write
  \(w=U_{j-1}/t\), an algebraic integer since \(w^2=t\).
  Then \(U_{j-1}=w^3\). With \(A=Dt^2=Dw^4\), recursing
  backwards gives \(H=w^3 F_{j-1}(A-2)\), and
  \(Z=A^3 F_{j-1}(A-2)^4\).
* Otherwise put \(w=U_j=-U_{j+1}\). Equation (3) gives
  \(t=Dw^2\). Now \(A=Dt^2=D^3w^4\), and recursing backwards
  gives \(H=w(F_j+F_{j-1})(A-2)\), hence
  \(Z=A((F_j+F_{j-1})(A-2))^4\).

The displayed polynomial factor in A is monic of degree d equal
to \(j-1\) or j. All its roots are between zero and four. Indeed
\(F_i(2\cos\theta)=\sin((i+1)\theta)/\sin\theta\), and
\(F_j+F_{j-1}\) vanishes at \(2\cos(2h\pi/(2j+1))\),
\(1\le h\le j\), before the shift. Denote the shifted factor by J.
Since \(|A|\ge|D|>64L\) and \(d<L\),
\[
  \tfrac12<(1-4/|A|)^{2d}
    \le\operatorname{Norm}J(A)/\operatorname{Norm}(A)^d
    \le(1+4/|A|)^{2d}<2 .
\]
Both norms are powers of two because they divide \(2^L\).
Thus the ratio is exactly one. We get
\(\operatorname{Norm}Z=\operatorname{Norm}(A)^{4j-1}\)
or \(\operatorname{Norm}(A)^{4j+1}\). Both exponents lie strictly
between 1 and L. This contradicts primality of L and proves the test.

## Production cost and controls

For any CM multiple \(Q=[\alpha]P\) passing (1) at a prime,
\(\Gamma\alpha\) kills P, whose annihilator is \((Z)\) by
the same two-projection argument. Therefore \(Z/\Gamma\mid\alpha\)
and \(\operatorname{Norm}\alpha\ge2^{249144603}\), attained by
the direct prefix. Implementing this as a full projective abscissa
map on arbitrary inputs needs at least 498,289,206 products by
the [projective degree bound](grid_octic_producer.md#arithmetic-lower-bound-for-the-projective-map).
The norm constraint applies to this specific P. The operation bound
requires implementation of the full formal map. A way of producing
the witness cheaply by other means remains open.

The scaled replay used 736 labels at prime \(L=23\bmod24\)
between 239 and 503, with \(k=(L+33)/4\). The producer and test
agreed with FLINT on all labels, including 11 primes. Using P directly
at the shorter endpoint gave zero passes. The first successful
parameters were \(L=239,\ b=4,\ u=67,\ v=1\).
The 19,778 nonzero character triples all gave the predicted signs.
The other 6,718 triples had a zero entry, affecting 359 labels,
including six of 301 survivors through 401. Separate exact integer
examples exercised the two terminal cases for every \(1\le j\le16\)
and eight choices of w, relaxing the prime-power norm condition.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_sphere_ecendpoint.py
~~~
