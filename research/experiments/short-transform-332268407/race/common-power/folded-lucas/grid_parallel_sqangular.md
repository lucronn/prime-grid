# Primitive parity on the prime-address rows

For each [address row](grid_parallel_sqaddress.md), put \(B=76000000,\ X=uY-2,\ z=Yv\), and \(N_v=(X^2+3z^2)/4\). The parity of the number of primes among any chosen addresses equals the parity of the number of terms
\[
  x^2+3y^2-3z^2=X^2,\qquad z=Yv,\qquad
  x,y>0,\quad \gcd(x,y)=2.
\]
This even-coordinate convention selects one Eisenstein representative per pair of conjugate ideals. It works across the whole interval \(v=1\bmod6,\ \sqrt B<v\le B\), even before removing composite addresses.

Each selected prime address has one **known term** from \((X,Yv)\) by a unit rotation and sign choices. On the full row of 2,224,012 prime addresses those terms cancel in pairs modulo two. Every other term is called free below. Each free term carries a proper divisor \(d\) of its label, the smaller of two coprime complementary divisors.

**Restriction on pairing free terms.** Take any rational linear isometry of this ternary form, with common denominator
\[
 H\le B^3=438976000000000000000000.
\]
Its entries may be arbitrarily large. To carry a free term at one prime address to a free term at a different prime address in the same row, their attached divisors must **both exceed \(2^{55339550}\)**, with **at least one exceeding \(2^{83035248}\)**. The isometry can be chosen separately for each pair. For a known term to map to a free term under the same bound, H must be divisible by the product of the two addresses and an actual factor of the free term's label.

This rules out a class of geometric cancellations with small denominators. It leaves pairings involving large divisors, nonlinear cancellations and direct coefficient calculations open. The prime count at prize size remains unknown. [Single-threaded replay](grid_parallel_sqangular.py)

## Why the coefficient is exact

Any prime dividing a label is odd and distinct from three. If it is inert in the Eisenstein ring, it divides both coordinates in every norm representation, preventing a primitive term. Otherwise each prime power can independently be placed on either one of the two conjugate primes above it. Primitivity requires all copies to be placed together. A norm element can be rotated by a unit to equal 1 modulo two, uniquely up to sign, since the three unit classes reduce to \(\mathbb F_4^\times\). It then has the form \(a+b\sqrt{-3}\), with \(a,b\) integers of opposite parity. Put \(x=2|a|,\ y=2|b|\).

If all factors split, no label is a proper power. Indeed if \(N_v=b^\ell\) with \(\ell\) prime then \(b=1\bmod3\). For \(\ell\ne3\), \(D=3^{70207768}\) divides \(b-1\), contradicting the [proper-divisor exclusion](grid_parallel_sqaddress.md). For \(\ell=3\), \(b^2+b+1=3\bmod9\) gives \(D/3\mid b-1\), impossible since \((D/3)^3>N_v\). Here \(D>2^{111276678}\) and \(N_v<2^{332192830}\). Thus neither coordinate vanishes and conjugation acts freely on ideal choices. Positivity gives exactly \(2^{\omega(N_v)-1}\) terms, odd precisely for a prime.

At a prime address the given representation \((X,Yv)\) is primitive because \(v\mid Y,\ X=uY-2\), and Y is odd. Thus all factors split. At a composite address a small prime divides both X and v, giving a composite label and an even number of terms.

## The two primitive null normals

For a term \(P=(x,y,z)\) at a prime address write \(N=N_v\). The orthogonal plane for the metric \(\operatorname{diag}(1,3,-3)\) has exactly two isotropic lines. Start with
\[
 L_\pm=\left(3(zx\pm Xy),\ 3zy\mp Xx,\ 4N\right).
\]
Write \(g_\pm\) for the gcd of each triple, \(\ell_\pm=L_\pm/g_\pm\), and \(2d_\pm\) for the last entries of these primitive vectors.

At two, \(g_\pm\) have valuation one since \(x/2,y/2\) have opposite parity and X,z are odd. At every \(p^e\parallel N\), \(x,y,X,z\) are units modulo p, by primitivity and \(\gcd(X,z)=1\). Exactly one of \(zx\pm Xy\) vanishes modulo \(p^e\), by
\[
 (zx+Xy)(zx-Xy)=4N(z^2-y^2).
\]
For that sign the second coordinate also vanishes by \(3z^2+X^2=4N\). Thus \(g_+g_-=4N\) and \(d_+d_-=N\), with the two d values coprime. Direct substitution gives
\[
 \langle\ell_+,\ell_-\rangle=-6X^2,\qquad
 z\ell_\pm=2d_\pm P\bmod X .
\]
For the congruence, first multiply through by \(g_\pm\), a unit modulo X. The assigned divisor is \(d=\min(d_+,d_-)\).

The pair of divisors specifies \(x/y\bmod N\) up to sign by its assignment of the two roots at each prime power. Two terms with the same assignment would give
\(N\mid (xy'\pm x'y)/4\). The absolute value here is at most \(N/\sqrt3\) by the norm bound, so the terms coincide. The number of unordered coprime factorizations also equals \(2^{\omega(N)-1}\).

For \(d=1\) a primitive normal has last entry two. Its first two entries solve \(a^2+3b^2=12\), leaving \((\pm3,\pm1)\) by primitivity. Orthogonality gives \(\pm x\pm y=2z\), which recovers the given representation up to units and conjugation. This is the known term. Every free term therefore has \(B<d<\sqrt N<X\).

## Congruences forced by an isometry

Consider terms at distinct prime addresses \(v,w\), with assigned divisors \(d,f\). Reverse the isometry if necessary to get \(d\ge f\). Its inverse has denominator dividing \(3H\) by the metric formula, so use \(J=3H\) in either direction. Choose coordinate signs so the two z values are positive. These signs preserve the unordered divisor pairs.

The isometry carries the two primitive normal rays to the two at the destination in some order. Their scaling factors are \(\lambda\) and \(1/\lambda\), since their mutual inner product is fixed. Both \(H\lambda,H/\lambda\) are integers by primitivity, even after reversing direction since the scales invert. Thus if \(\lambda=r/s\) in lowest terms, \(|rs|\mid H\). Let \(\lambda\) belong to the source ray with divisor d, and put \(A=J\lambda\), so \(|A|\le J^2\).

Apply J times the isometry to \(Yv\ell=2dP\bmod X\) and take the last coordinate. Since \(2Y\) is invertible modulo X this gives
\[
 Jwd=Avd'\bmod X,\qquad d'=f\ \text{or}\ N_w/f .
\]
The two cases give different lower bounds. We use \(X>2^{166096406}\), \(2^{12910}<u<2^{12914}\), \(B<2^{27}\), \(J<2^{81}\). For the first two bounds, Y has 166,083,498 bits and \(2M<u<12M\) with M of 12,910 bits.

### Smaller divisor maps to smaller divisor

Put \(kX=Jwd-Avf\). At \(k=0\),
\[
 \lambda=\frac{wd}{vf},\qquad vwdf\mid H .
\]
The fraction is reduced since the labels are pairwise coprime and have no factors through B. Two free terms would give \(vwdf>B^3\). This case permits a known term to pair with a free term only at a denominator containing the latter's factor.

At \(k\ne0\), \(X\le 2J^2 B d\), and \(|k|\le2J^2B\) since \(d<X\). The label identity \(u^2X^2+3v^2(X+2)^2=4u^2N_v\) multiplied by \(k^2\), with \(kX=-Avf\bmod d\), yields
\[
 d\mid A^2f^2u^2+3(2k-Avf)^2.
\]
This positive quantity is below \(2J^4 f^2u^2\). Consequently \(f^2>X/(4J^6Bu^2)\), and \(df\ge d\ge X/(2J^2 B)>X/(2Ju^2)\).

### Smaller divisor maps to larger divisor

Multiply the congruence by \(u^2f\). Since \(u^2N_w=3w^2\bmod X\) and w is a unit modulo X, we obtain
\[
 kX=Ju^2df-3Avw,\qquad 0<k\le 2Ju^2f.
\]
Here \(u^2>3JB^2\). Thus \(df>X/(2Ju^2)\). Substitution in the same label identity gives
\[
 d\mid 3A^2w^2u^2+(2k-3Avw)^2 < 26 J^2u^4 f^2 .
\]
The dividend is positive, so \(f^3>X/(52J^3u^6)\).

In the two nonzero cases, the bit bounds give \(df>2^{166070496}\) and \(f>2^{55339550}\). Since \(d\ge f\), this proves the stated restriction.

## Checks

The replay enumerated positive representations for 26 smaller labels, finding 73 primitive terms and three prime labels. It independently checked the entire set of attached divisors by factorization. The unrestricted count failed once, at \(31^2\cdot375457\). Its three positive representations include two primitive ones. The replay also constructed 530 rational isometries from the normal vectors and checked the original metric, the image, denominator divisibility and both congruences.

At \(Y=729,\ u=43,\ v=7,\ w=13\), one free pair has \(d=5431,\ f=37\). A matrix carrying it has denominator exactly \(vwdf=18286177\). The full calculation took 0.059 CPU seconds on a single low-priority thread.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_sqangular.py
~~~
