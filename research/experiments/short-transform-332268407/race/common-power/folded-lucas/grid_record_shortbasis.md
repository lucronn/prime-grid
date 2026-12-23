# Two half-width transforms for the shifted strip

Each of the [strip's Lucas trace updates](grid_record_strip.md)
can be done using two independent transforms of length \(2^{24}\)
over a 64-bit prime. The corresponding one-channel square needs
length \(2^{25}\) at the same digit width. This saves **4% of the
radix-two butterflies** and halves the length of each transform.
There are extra conversions and a two-component reduction. The
net speed change on hardware is unmeasured, and each candidate
still needs 332,192,809 dependent updates.

The initialization uses the exact relation \(444j-667p=1513\) to
replace inversion modulo a 332-million-bit integer by inversions
with at most **12,683-bit moduli**. The [replay](grid_record_shortbasis.py)
tested the corresponding small gcd on 91 screened positions sampled
at both ends and the center. All 91 passed. It also checked 6,116
transform updates against scalar traces at reduced exponents.

## A root from the short relation

Use \(a=26442399,\ p=110564921,\ s=111062969,\ t=(s-1)/2,\ j=p+t\)
and write
\[
 D=2^p,\quad M=D-1,\quad B=2^t,\quad
 z=1+vBD,\quad Y=aBM,\quad N=2Y^2-z^2.
\]
Here \(|v|\le37395199\). If \(\gcd(z,Y)>1\), its square divides
\(N\) and rejects the candidate. The part from \(a\) is small and
\(z\) is odd. For the part from \(M\), set
\[
 \rho=444t-223p=1513,\quad E=2^\rho v^{444}-1,\quad
 W=\sum_{i=0}^{443}(-v)^i 2^{it\bmod p}\bmod M.
\]
Since \(D=1\bmod M\), geometric summation gives \(zW=-E\bmod M\).
Thus with \(g=\gcd(E,M)\) one has
\(\gcd(z,M)=\gcd(z,g)\). Both gcds use short moduli by evaluating
the powers of two modulo \(|E|\) and \(g\). The bit length of
\(|E|\) is at most 12,683. For the next step \(W\) can be formed
by placing signed coefficients of at most 11,145 bits at exponents
with minimum cyclic spacing 248,267.

Assume now that \(\gcd(z,Y)=1\). Then \(g\mid W\). Solve first
modulo \(M/g\) by putting
\[
 c=(W/g)(M/g)^{-1}\bmod (|E|/g),\qquad h=(cM-W)/E.
\]
This division is exact even if \(g>1\). The identity for \(zW\)
gives \(hz=1\bmod M/g\). Add
\[
 \left(\frac{1-hz}{M/g}z^{-1}\bmod g\right)\frac M g
\]
to \(h\), which makes \(hz=1\bmod M\). A correction modulo one
means zero. Put
\[
 u=-vh\bmod M,\qquad r=(vD+uz)/M,\qquad
 b=-rz^{-1}\bmod a.
\]
Then
\[
 k=1+B(u+bM),\qquad \ell=(r+bz)/a,\qquad kz-\ell Y=1.
\]
It follows that \(H=2kY-\ell z\) satisfies \(YH=z\bmod N\)
and \(H^2=2\bmod N\). These formulas still require wide additions
and divisions. Division by \(M=2^p-1\) can use shift-and-add
folding, and a division by \(M/g\) above multiplies the numerator
by \(g\) first. This saves a wide modular inverse when constructing
the root. The scalar test can run without constructing this root.

## The quotient and the reduction

In \(\mathbf Z[\sqrt2]\) take \(\alpha=z-Y\sqrt2\). Its norm is
\(-N\), so its principal ideal has index \(N\). The homomorphism
\[
       x+y\sqrt2\longmapsto x+yH\bmod N
\]
is onto and kills \(\alpha\), proving the quotient is exactly the
scalar residue ring. Use Montgomery scale \(C=B^3\). For an element
\(X\), reduce both of its coordinates to \([0,B)\) to obtain \(b_X\).
One cancellation is
\[
 L(X)=\frac{X-b_X\alpha}{B}
 =\frac{X-b_X}{B}-b_X\{vD-a(D-1)\sqrt2\}.
\]
The terms after the coordinate shifts use small multipliers and
shifted copies. Three steps give
\(L^3(X)=(X-m\alpha)/C\) with both coordinates of \(m\) in \([0,C)\).
Encode an integer \(u\) as \(uC\bmod\alpha\), rounding the two
coordinates of \(uC/\alpha\) to their nearest integers and subtracting
that multiple of \(\alpha\). With \(c\) the encoding of two, update
\[
                       X\longmapsto L^3(X^2)-c .
\]
Negation at the first saved checkpoint and the remaining trace
ladders are the same as in the strip test. Decoding applies \(L^3\)
once and the homomorphism above.

For a size bound take the maximum of the absolute values of the
two real embeddings. This bounds each coordinate and is submultiplicative.
Put \(A=(|v|+2a+1)2^j\). Then \(\|\alpha\|<A\), \(\|m\|<3C\),
and the rounding construction has norm below \(2A\).
The inequality \(36A<C\) holds since \(3t-j=498047\). Therefore
\(\|X\|<6A\) implies
\[
 \|L^3(X^2)-c\|<36A^2/C+3A+2A<6A .
\]
Both signed coordinates stay below \(2^{166096435}\) in magnitude.

## Exact digit convolutions

Use the prime \(Q=2^{64}-2^{32}+1\), with
\(\omega=7^{(Q-1)/n}\bmod Q\) of order \(n\) for the transform
lengths here, and \(h=2^{24}+2^8-2^{40}\) satisfying \(h^2=2\bmod Q\).
Expand the coordinates in balanced base \(2^{20}\) as digit
polynomials \(X_0,X_1\). The two independent number-theoretic
transform squares use inputs \(X_0+hX_1,\ X_0-hX_1\).
After the inverse transforms the half sum gives
\(X_0^2+2X_1^2\) and the difference divided by \(2h\) gives
\(2X_0X_1\). Interpret the recovered coefficients in the centered
interval modulo \(Q\) and propagate carries.

Each input uses at most 8,304,822 digits including a final signed
carry. Thus the zero-padded length \(2^{24}\) suffices. The
largest possible absolute recovered coefficient is bounded by
\[
    3\cdot8304822\cdot2^{38}
       =6848436266707451904 < Q/2.
\]
For a full-width scalar with magnitude below \(2^{2j+53}\), the
corresponding bound is \(16609644\cdot2^{38}<Q/2\), and the
padded length is \(2^{25}\). Counting forward and inverse transforms
for a square gives the ratio
\(2\cdot2^{24}\cdot24/(2^{25}\cdot25)=24/25\).
The two channels together use the same number of transform slots
and pointwise squares as the scalar design.

## Verification

The replay ran every position for \((p,s,a)=(19,37,15)\) and
\((23,43,27)\). It verified 46 immediate gcd rejections and every
decoded update on 74 complete chains. The original strip certificate
and FLINT agreed, including seven primes. An additional case with
\(g=47\) and \(\gcd(z,M)=1\) checks the lifting correction. At the
record exponents the replay checks sizes, roots of unity and the
small gcd condition on the 34, 29 and 28 survivors in three blocks
of 512 positions. Total runtime was about 0.45 CPU seconds.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_record_shortbasis.py
~~~
