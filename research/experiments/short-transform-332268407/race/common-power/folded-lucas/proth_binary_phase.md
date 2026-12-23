# A shared 32-bit prime filter for 8,994,752 integer labels

A different family supports the [digit test](proth_floor_window.md)
in base two. Its common exponent comes from sums of two squares.
Every prime matches the predicted block. For six million labels the
expected number of composite matches is below 0.008186 under the
specified random draw. Computing the true block efficiently remains open.
No prize-size primality verdict or speedup follows from the count.

[Label counter](proth_binary_phase.cpp) · [Scaled controls and bounds](proth_binary_phase.py)

## The labels

Set
\[
 m=125000000,\quad k=41096440,\quad D=5\cdot13\cdot17\cdot29=32045,
 \qquad N=10^7.
\]
Write \(L_j=\operatorname{lcm}\{1,3,5,\ldots\le j\}\). Take the
least odd \(x\ge2^k\) such that
\[
 W=1+2^{m-2}x\equiv0\pmod{D L_N^2}.
\]
This solves one linear congruence with an invertible coefficient.
Successive odd solutions are \(2D L_N^2<2^k\) apart, so \(x<2^{k+1}\).

For the spacing bound one can use \(\operatorname{lcm}(1,\ldots,j)\le4^j\).
Indeed, to extend the lcm through \(\lceil j/2\rceil\) to \(j\),
each newly attained prime power supplies one factor of its prime.
That factor appears in \(\binom{j}{\lfloor j/2\rfloor}\) by the
factorial valuation formula. The coefficient is at most \(2^j\)
for even \(j\) and \(2^{j-1}\) for odd \(j\) by the two equal central
coefficients. Induction gives the bound.

Use positive odd coprime pairs \(u,s\) satisfying
\[
 A=u^2+4s^2,\qquad D\mid A,\qquad A\le DN=320450000000.
\]
Because \(A/D\) is odd and at most \(N\), it divides \(L_N\).
Consequently \(W/A\) is a multiple of \(L_N\). Define
\[
 h=u^2xW/A,\qquad n=1+2^m h.
\]
Every \(n\) is 1 modulo every prime through \(10^7\).
The ratio \(u^2/A=1/(1+4(s/u)^2)\) is injective in the reduced
positive slopes, so distinct pairs give distinct candidates.

The counter uses the 16 roots of \(1+4z^2=0\bmod D\).
Any admissible \(u\) is a unit modulo \(D\) by coprimality.
Thus \(s\equiv zu\bmod D\) enumerates every pair exactly once after
restricting \(s\) to positive odd values and checking the other conditions.
It counted **8,994,752** pairs. Pair 6,000,000 in the replay order was
\((313421,169049)\).

Since \(A<2^{39}\), every candidate lies above \(2^{2m+2k-2-39}\).
Also \(n\le (1+2^{m-1}x)^2<2^{2(m+k+1)}\). In full,
\[
 2^{332192839}<n<2^{332192882}.
\]
This places all decimal lengths between 100,000,009 and 100,000,022.

## A binary power that separates the two cases exactly

Put \(R=L_{\lfloor\sqrt{DN}\rfloor}\), so every \(u\) divides \(R\).
The common quantities are
\[
 H=R^2 x W,\qquad E=2^{m-2}H,\qquad F=2^E+1.
\]
Here \(H/h=A(R/u)^2\) is odd. The binary shift \(E\) is identical
across all labels. The ratio \(h/2^m\) can exceed one, so the proof
below handles the larger cofactors explicitly.

For a prime \(n\), write
\[
 a=2u^2W/A-1,\qquad b=usW/A,\qquad n=a^2+16b^2.
\]
The identity comes from \(W-1=2^{m-2}x\). Also \(b\) is odd and
\(a\equiv1\bmod8\) because \(A\equiv5\bmod8\), \(u^2\equiv1\bmod8\)
and \(W\equiv1\bmod8\). Primality forces \(\gcd(a,b)=1\).

In \(\mathbb F_n\) let \(i=a/(4b)\), so \(i^2=-1\). Since \(16\mid n-1\),
\[
 2^{(n-1)/4}=(1+i)^{(n-1)/2}
 =\left(\frac{a+4b}{n}\right)\left(\frac{4b}{n}\right).
\]
The first equality uses \((1+i)^2=2i\) and the second is Euler's
criterion. Quadratic reciprocity for Jacobi symbols gives
\((4b/n)=(n/b)=1\) from \(n\equiv a^2\bmod b\).
Likewise \(n\equiv32b^2\bmod(a+4b)\) gives
\(( (a+4b)/n )=(2/(a+4b))=-1\) since \(a+4b\equiv5\bmod8\).
Raising the resulting \(-1\) to the odd power \(H/h\) proves \(n\mid F\).

For the converse let \(B=2^{m-1}\). An odd prime \(p\mid F\)
has \(B\mid\operatorname{ord}_p(2)\) because \(2^E=-1\bmod p\)
and \(H\) is odd. If \(n\) were composite and \(p\mid n\), then
\(p=1+BU\) and \(n/p=1+BV\) with \(U,V\ge1\). Expanding gives
\[
 A(U+V)+ABUV=2u^2x+B u^2x^2.
\]
The bounds on \(u,x,A\) ensure \(2u^2x<B\) and \(u^2x^2+A<B\).
Therefore \(AUV\le u^2x^2\) by integrality, and
\(A(U+V)\le A(UV+1)<B\). Reduction modulo \(B\) would then give
\(A(U+V)=2u^2x\), impossible since \(A>1\) and \(\gcd(A,2u^2x)=1\).
The coprimality uses \(A\mid W\) and \(\gcd(u,s)=1\).
Thus \(\gcd(n,F)=1\) for every composite candidate. The same
argument with \(E=(n-1)/4\) gives an exact single-label proof
from \(2^{(n-1)/4}=-1\bmod n\).

## Block prediction and error

Choose a prime \(q\) uniformly from \([2^{63},2^{64})\), then draw
independent uniform \(U,V\) modulo \(q\), redrawing both at fixed \(q\)
until distinct. Use \(t=|U-V|\) for all labels. Reject any
\(q\mid n\) immediately. Write \([z]_q\) for the least residue,
\(c=[Fn^{-1}]_q\), and \(L=2^{32}\). Compare
\[
 X=\left\lfloor L\left\{\frac{t2^E}{qn}\right\}\right\rfloor,\qquad
 Y=\left\lfloor L[tc]_q/q\right\rfloor .
\]
The true block \(X\) consists of 32 bits of \(t/(qn)\) following
a shift by \(E\). The prediction \(Y\) needs only residues modulo \(q\).
The order argument implies \(q\nmid F\) because \(q<B\).
At a prime \(F/n\) is integral and the correction \(t/(qn)\)
is smaller than \(1/(qL)\), the minimum distance of the nonzero
fraction \([tc]_q/q\) above its preceding block boundary. Thus \(X=Y\).

For any match,
\(\|t(F/n-c)/q\|<1/L+1/n<1/(2d)\) with \(d=2^{31}-1\).
The [triangular Fourier bound](proth_floor_window.md#bounding-composite-matches)
applies since for composites \(n\nmid jF\) at each \(1\le j<d\).
For \(C=(22/7)^2/4\), \(J=\lfloor(332192882+65)/63\rfloor\),
and \(P=1.5\cdot10^{17}\), the expected number of false matches on
any six million fixed labels is at most
\[
 6000000\,C\left(\frac1d+\frac{CJ}{P}\right)
 \frac{2^{63}}{2^{63}-1}<0.008186.
\]
This bounds false matches over fresh draws even when every label
uses the same \(q,t\). The prime frequency of this family is unresolved.

## Replay

The C++17 loop counts the full set of labels with 64-bit integers.
The Python replay uses python-flint for independent primality checks.
Its first control uses \(D=5\), \(N=25\), \(m=160\), \(k=70\)
and the squared-lcm congruence, checking four composite rejections.
For a wider control it uses all 29 positive odd coprime pairs
\(u,s\le11\) with \(m=331\), and 64 odd solutions for \(x\) that
ensure \(A\mid W\) for every pair. It verifies the norm, common
exponent, gcd and blocks for each candidate. All **19 primes**
matched and **1,837 composites** were rejected. The fixed draw was
\(q=12595762810509136963\), \(t=4272285900443374790\).

Only the label enumeration and size and error bounds reached full
scale. Direct modular powering supplied the exact blocks in the
scaled controls. Efficiently reading those bits for millions of
prize-size denominators remains the computational bottleneck.
