# Collision detection in the six-coordinate diffusion support

Convolving six signed coordinate supports gives an exact small-factor
test. A polynomial built on half of the support and evaluated on the
other half tests every difference. With the cutoff held fixed it found
32 composites on 48 screened inputs, against 26 from a blocked factorial
and 28 from the norm grid. The grid used about one quarter as much CPU
as the collision search. The box also found two factors missed by a
longer factorial testing as many integers as there were distinct absolute
differences. [Replay](proth_diffusion_fareyboxcollision.py)

## From diffusion to a factor

Take the [six-coordinate family](proth_diffusion_fareywindowbox.md)
\(n=1+928s^2Y^6\), \(s=3073+6i\). Use the sums
\[
 E=e+\sum_{j=1}^5 c_jY^j,\qquad
 0\le e\le X,\quad 0\le c_j<H.
\]
Assume \(Y>2\max(X,H-1)\), \(H\ge2,\ X\ge1\), and every sum is
strictly below \(n\). Let \(K=(X+1)H^5\). The \(K\) sums are distinct
by radix uniqueness, so every prime divisor \(p\le K-1\) forces
a collision modulo \(p\). The difference is nonzero with magnitude
below \(n\), hence has a proper gcd. Conversely any proper gcd
found this way certifies compositeness. A factor exceeding \(K-1\)
can also occur.

Consider an independent copy of the six steps and subtract its
endpoint. Each coordinate difference has triangular multiplicities.
Only its support is needed. It fills the signed interval of radius
\(X\) in the first coordinate and \(H-1\) in each other coordinate.
Every signed vector corresponds to two actual endpoints by taking
positive and negative parts. The full difference count, including
zero, is
\[
                   V=(2X+1)(2H-1)^5 .
\]
Uniqueness follows by subtracting two signed sums and reducing
successively modulo \(Y\). There are exactly \(D=(V-1)/2\) positive
absolute differences.

## Splitting the convolution and folding both signs

Write the low interval as \([-w,w]+T\). The center set \(T\)
contains zero and the two signs of
\[
       \min(j(2w+1),X-w),\qquad
       1\le j\le J=\left\lceil\frac{X-w}{2w+1}\right\rceil .
\]
The last block can overlap the preceding one to hit the exact
edge. Choose \(w=X\) or \(0\le2w<X\), so every nonzero center
has magnitude greater than \(w\). Convolve the low block with
the first \(k\) signed high coordinates and \(T\) with the rest.
Each list is symmetric. Call their strictly positive parts \(L,R\),
swapping them if desired. Their sizes before swapping are
\[
 |L|=\frac{(2w+1)(2H-1)^k-1}{2},\qquad
 |R|=\frac{(2J+1)(2H-1)^{5-k}-1}{2}.
\]
The replay tries all six splits and a few nearby integer block
sizes around equal list lengths, including both extreme allocations
of the low interval. The lists have no common positive element.
Indeed any equality would require every high digit to vanish by
radix uniqueness, and the low blocks then intersect only at zero.

Build \(Q(z)=\prod_{u\in L}(z-u^2)\bmod n\). Use the
[balanced root product](proth_shared.py) and a monic multipoint
remainder tree for
\[
                  P=Q(0)\prod_{v\in R} vQ(v^2)\pmod n .
\]
The constant term covers \(L\), the explicit factors cover \(R\),
and \(v^2-u^2\) covers both \(v+u\) and \(v-u\). This is exact
for divisibility support, allowing repeated factors. Nonunits in
the coefficient ring pose no problem.

When \(\gcd(P,n)=1\) the test has excluded every prime factor
through \(K-1\). A proper gcd supplies a divisor immediately.
If \(\gcd(P,n)=n\), inspect the individual \(u\)'s and stored
\(vQ(v^2)\)'s. A saturated evaluation at one \(v\) requires
at most one scan of the \(v\pm u\) terms and \(v\) itself.
Every such absolute value lies strictly between zero and \(n\).
Thus even the fallback needs only \(O(|L|+|R|)\) gcds.

## Screened comparison

Use \(Y=2^j\) and the first 16 labels surviving trial division
through 512 in each row. Set \(H=2\). Test the same inputs with
the [blocked factorial](proth_eta_strassen.md) through \(K-1\),
the [norm grid](proth_diffusion_fareygrid.md) through \(K-1\),
the box and a second factorial through \(D\). The longer factorial
matches the number of absolute differences. Each method used the
same per-label modulus and the same FLINT polynomial backend.
Polynomial and support construction are included.

| \(j\) | \(X\) | Raw labels | \(K-1\) | \(D\) | Roots | Positive points |
|---:|---:|---:|---:|---:|---:|---:|
| 13 | 1,023 | 32 | 32,767 | 248,710 | 341 | 364 |
| 17 | 4,095 | 33 | 131,071 | 995,206 | 697 | 715 |
| 21 | 16,383 | 31 | 524,287 | 3,981,190 | 1,405 | 1,417 |

| \(j\) | Factorial hits | Grid hits | Box hits | Longer factorial hits | Proth primes |
|---:|---:|---:|---:|---:|---:|
| 13 | 12 | 12 | 13 | 12 | 0 |
| 17 | 6 | 7 | 9 | 8 | 4 |
| 21 | 8 | 9 | 10 | 10 | 3 |
| Total | 26 | 28 | 32 | 30 | 7 |

| \(j\) | Screen ms | Factorial ms | Grid ms | Box ms | Longer factorial ms | Proth ms |
|---:|---:|---:|---:|---:|---:|---:|
| 13 | 0.048 | 17.594 | 11.277 | 47.955 | 63.699 | 0.236 |
| 17 | 0.047 | 53.193 | 33.799 | 142.512 | 238.593 | 0.568 |
| 21 | 0.059 | 208.943 | 124.174 | 533.390 | 634.068 | 0.672 |
| Total | 0.154 | 279.730 | 169.250 | 723.857 | 936.360 | 1.476 |

The base-three Proth test independently classified all labels.
There were zero incorrect composite reports, and the detector
missed nine of 41 composites. All through-cutoff hits were
included. Direct signed enumeration recovered prime witnesses
for the six additions, respectively 2,362,753 at \(j=13\),
185,651, 419,827 and 1,781,567 at \(j=17\), and
1,209,739 and 2,422,207 at \(j=21\). For example, the first
prime divides \(-894-Y+Y^2-Y^4\) at \(Y=8192\) and divides the
second screened input. Its size exceeds the full absolute support
count. The longer factorial missed that label and the one with
prime 1,781,567. These small fixed samples measure the specific
supports and give no general advantage estimate.

Five additional tiny boxes matched all 191,003 distinct positive
differences against direct enumeration. Sixteen input checks
included \(n=79\cdot83\), \(Y=5,X=2,H=2\), where the product
gcd is \(n\) and the fallback returned a proper divisor.

## What a feasible list size could reach

Let \(a=|L|\), \(b=|R|+1\), counting the evaluation at zero.
The number of possible signed pairs bounds the covered support,
so
\[
             V\le(2a+1)(2b-1)\le(a+b)^2.
\]
Near the prize aspect ratio \(X\gg(2H-1)^5\), take \(k=0\)
and \(w\) near \(\sqrt{X(2H-1)^5/2}\). Both lists are then
asymptotically about \(4\sqrt K\) for growing \(H\), with
quasilinear modular arithmetic in their lengths. For
\(X=2^{49\,365\,167},H=2^{1\,000\,000}\), we have
\(V>2^{54\,365\,172}\). Merely supplying the two explicit
lists requires more than \(2^{27\,182\,586}\) entries.

For a much smaller box, even giving away \(2^{100}\) explicit
roots and points forces \(V\le2^{200}\), hence all six digit
magnitudes below \(2^{200}\). For a nonzero difference polynomial
\(Z\), every gcd with \(1+D_sY^6,\ D_s=928s^2<2^{68}\)
divides the nonzero integer
\[
 |\operatorname{Res}(1+D_st^6,Z)|
   =D_s^{\deg Z}\prod_{\theta^6=-1/D_s}|Z(\theta)|
   <2^{340+6\cdot203}=2^{1558}.
\]
This uses the [irreducibility and resultant argument](proth_diffusion_fareywindowbox.md)
and \(|\theta|<1\). It bounds even the unexpected prime hits.
All factor-incidence and gcd observations of these boxes follow
from the full local data through \(2^{1558}\).

For comparison, grant that full local information free and use the
[conditional local model](proth_diffusion_fareybudget.md) with the
[known sieve adjustment](proth_diffusion_fareybridge.md). The finite
Euler-product bound at 1,558 bits gives gain below 201.733.
With prior cap \(2.2/13\,894\,041\) and twelve terminal attempts,
the model gives success below **0.038332%**. This conclusion
applies to using the box gcds under the stated conditional model.
A different method computing the full convolution implicitly or
extracting additional information from its residues requires
separate analysis.

The final single-thread low-priority M4 replay used 2.460746
internal CPU seconds, 3.39 elapsed, 2.67 user, 0.12 system
and 64,372,736 peak resident bytes. A four-size development
pilot used 1.930377 internal CPU seconds and a small check used
0.296318. GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_fareyboxcollision.py
~~~
