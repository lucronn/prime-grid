# One quadratic form for an exact prime grid

One sweep of \(x^2+1365y^2\) identified **99,048 primes among 500,000
labels**. Every flag agreed with FLINT in three runs. The median CPU
time was 65.003 ms for the sweep and 112.465 ms for the individual
prime tests. These measurements use a dense line of small integers.
At prize size the sweep still visits more than \(2^{166096399}\)
values of y. [Reproduction script](grid_affine_singleton.py)

## Why the test is exact

Put \(m=1365=3\cdot5\cdot7\cdot13\). Every label of the
[affine progression](grid_affine_signs.md#the-progression) satisfies
\(n=1\bmod4m\) and \(n=5\bmod8\). For these labels,

\[
 n\text{ is prime}\iff
 \text{there is exactly one positive pair }x^2+my^2=n
 \text{ and it has }\gcd(x,y)=1.
\]

First count just the coprime pairs. Each gives two distinct roots
\(r=\pm x/y\bmod n\) of \(r^2=-m\bmod n\), since y is a unit
modulo n. If two pairs share a root, n divides
\(x_1y_2\pm x_2y_1\). By Cauchy–Schwarz its absolute value is at most
\(n/\sqrt m<n\). Positivity and equal norms force identical pairs.

Conversely a root gives the primitive positive definite form
\([n,2r,(r^2+m)/n]\) of discriminant \(-5460\). Here \([a,b,c]\)
means \(aX^2+bXY+cY^2\). Reduce by an integral change of basis of
determinant one. For completeness, translating X by a multiple of Y
puts \(-a<b\le a\), and replacing \((X,Y)\) by \((-Y,X)\) when
\(c<a\) decreases the leading coefficient. At equality take \(b\ge0\).
Thus \(3a^2\le5460\). The replay enumerates all 16 primitive reduced
forms in these bounds. Only \([1,0,1365]\) represents one modulo each
of \(4,3,5,7,13\). The reduced form represents n, so this local test
applies. It also applies whenever n is a square unit at each modulus,
by scaling the representing vector.

Write the original form as
\((xX+uY)^2+m(yX+vY)^2\) with \(xv-yu=1\). Then
\(r=xu+myv\) gives \(ry=-x\bmod n\). The first column is primitive,
and both coordinates are nonzero since n is a nonsquare coprime to m.
Taking absolute values recovers a positive pair for the root.

Each prime dividing n gives either zero or two roots, each lifting
uniquely to every power since \(2r\) is a unit. Thus a nonzero
primitive count equals \(2^{\omega(n)-1}\). A prime p in this line
has roots by quadratic reciprocity, since \(p=1\bmod4m\), and all
its points are primitive. A composite with two distinct prime divisors
and a primitive point has at least two. For a power \(n=p^e\) with
\(e>1\), the exponent is odd and at least three. Given a primitive
point, reduce its root modulo \(n/p^2\). This smaller nonsquare is
still a square unit at each local modulus, so the same argument gives
a point there. Scaling by p supplies a second, imprimitive point at n.

The replay checks both reasons to reject a label. At \(1381^3\) the
pairs \((16316,1317)\) and \((5524,1381)\) have gcds 1 and 1381.
At 704341 the sole pair \((209,22)\) has gcd 11.

## A shared sweep

On a line \(n_i=n_0+iS\) with \(8m\mid S\), put
\(H=S/m,\ A=(n_0-1)/m,\ U=\max n_i\). Store positive
\(y\le\sqrt{U/m}\) in increasing order in buckets keyed by
\((A-y^2)\bmod H\). Scan positive \(x\le\sqrt U\) in the 16 classes
\(x^2=1\bmod m\). Skip \(x=2\bmod4\), impossible modulo eight.
For \(u=(x^2-1)/m\), visit bucket \(u\bmod H\). Each entry gives
the integer index
\[
                   i=(u+y^2-A)/H .
\]
Skip negative indices and stop the bucket at the upper endpoint.
The first primitive point changes an empty position to a possible
prime. An imprimitive point or any second point rejects it permanently.

The dense control uses \(W=9699690,\ n_0=1+2W,\ S=4W\), so
\(H=28424\). Each median includes constructing the output array.
The sweep includes bucket setup. All comparisons used one low-priority
thread and checked every label on every repetition.

| Labels | Primes | Sweep ms | Individual FLINT ms | FLINT / sweep |
|---:|---:|---:|---:|---:|
| 5,000 | 1,153 | 1.766 | 1.073 | 0.608 |
| 200,000 | 40,820 | 28.148 | 44.363 | 1.576 |
| 500,000 | 99,048 | 65.003 | 112.465 | 1.730 |

The largest dense label has 14 digits. The affine prize row has
\(U>2^{332192810}\), making the first loop alone prohibitive since
\(\sqrt{1365}<37\).

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_affine_singleton.py
~~~
