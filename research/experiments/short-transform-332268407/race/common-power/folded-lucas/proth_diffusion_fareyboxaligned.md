# Binary shifts in shared norm probes

If the odd parts of both coefficients have at most 64 bits, **every
proper gcd is below \(2^{255\,167}\)**
for the shift range below. At one million bits per odd part every
proper gcd is below \(2^{25\,776\,117}\). A short integer relation
gives both the bound and a way to evaluate an individual gcd using
small moduli. [Replay](proth_diffusion_fareyboxaligned.py)

## Setup and exact reductions

Use the [quadratic labels](proth_diffusion_fareypool.md)
\[
 U=166\,096\,403,\quad M=2U+1,\quad s=3073+6i,\quad
 0\le i<2^{26},\qquad S=2^U s,\quad n=1+58S^2=1+29s^2 2^M.
\]
Take nonzero coprime odd integers \(v,w\) with \(w>0\), and write
\(x_+=\max(x,0)\), \(x_-=\max(-x,0)\). The primitive coefficients are
\[
 a=2^{h_+}v,\qquad b=2^{h_-}w,\qquad -U-1\le h\le U.
\]
The interval in \(h\) covers every shift between the two alignments
\(a/b=-S\) and \(a/b=1/(58S)\).

Let \(g=\gcd(n,a+bS)\). Since \(b^2n\equiv b^2+58a^2\bmod(a+bS)\)
and \(b\) is coprime to \(a+bS\), this equals the gcd with the norm
\(b^2+58a^2\) in place of \(n\). Removing powers of 2 and 29 from
the norm gives \(m\). The
[shared sign calculation](proth_diffusion_fareyboxsign.py) sets
\(c=(a+b\,2^U\cdot3073)/(6b\,2^U)\pmod m\), and \(g=\gcd(m,c+i)\).
The denominator is invertible because \(b^2+58a^2\) is prime to 3
and its common prime divisors with \(b\) can only be 2 and 29.

In particular \(g\) is prime to \(2\cdot29\cdot vws\). Modulo \(g\),
\[
                v\equiv-ws\,2^{U-h},\qquad
                -29s^2 2^M\equiv1.                                  \tag{1}
\]
Given **any** nonzero integer \(F\) divisible by \(g\), recover the
exact answer as \(\gcd(|F|, n, v+ws\,2^{U-h})\) with both latter
inputs formed modulo \(|F|\). Computing a single gcd with \(F\)
and only one input could retain extraneous factors.

## Two direct alignments

For \(h\ge0\) write \(U=(2k+1)h+r\), \(k\ge0\). The norm gives
\(2^{2h}\equiv-w^2/(58v^2)\pmod g\). In (1) this yields the multiple
\[
            F_+=v(58v^2)^k2^{r_-}+w(-w^2)^k s\,2^{r_+}.
\]
For \(h=-d<0\) write \(U=(2k-1)d+r\), \(k\ge1\). Now
\(2^{2d}\equiv-58v^2/w^2\pmod g\), giving
\[
            F_-=w^{2k-1}2^{r_-}+(-58)^k v^{2k-1}s\,2^{r_+}.
\]
These use short powers when both \(k\) and \(|r|\) are small.

If \(F_+=0\), matching 2-adic valuations forces \(r=k\).
Thus \(2k+1\mid M\). Taking odd parts and using coprimality gives
\(w^{2k+1}\mid29^k\), hence \(w=1\) and \(s=29^k|v|^{2k+1}\).
Trial division by odd integers through 29 shows the smallest prime
factor of \(M\) is 31. Therefore \(k>0\) requires \(k\ge15\), although
\(s<29^6\). The remaining possibility is \(h=U,\ v=-s,\ w=1\),
so \(a+bS=0\).

If \(F_-=0\), then \(r=-k\) and \(2k-1\mid M\).
The odd parts give \(|v|=1\), \(29\mid w\), and
\(s=29^{k-1}(w/29)^{2k-1}\). The same size argument forces \(k=1\),
so \(d=U+1,\ v=1,\ w=29s\) and \(a+bS=n\).
Both vanishing cases return the entire candidate.

## A uniform bound across shifts

Let \(|v|,w<2^C\), \(D=C+34<M/2\), and
\[
               R=\left\lfloor\sqrt{2MD}\right\rfloor.
\]
The lattice \((j,r)=(j,j(h-U)+kM)\), \(j,k\in\mathbb Z\), has
determinant \(M\). The diamond \(D|j|+|r|\le T\) has area \(2T^2/D\).
For every \(T>\sqrt{2MD}\) this exceeds \(4M\), so Minkowski's
convex body theorem gives a nonzero point. The cost is integral,
so take \(T<R+1\) to get cost at most \(R\).
As \(R<M\) such a point has \(j\ne0\). Choose the sign giving
\(j>0\), and take \(k\) nearest to \(j(U-h)/M\) to minimize
\(|r|\). Then \(0\le k\le j\). Searching \(1\le j\le R/D\)
depends only on \(h,U,C\) and can be shared across all labels.

Raise the first congruence in (1) to \(j\), multiply the left side
by the second congruence to power \(k\), and cancel common powers
of \(s\). The result is \(g\mid F\), with
\[
 F=(-29)^k v^j s^{(2k-j)_+}2^{r_+}
      -(-w)^j s^{(j-2k)_+}2^{r_-}.
\]
Here \(s<2^{29}\) and \(29<2^5\). Each term has absolute value
below \(2^{Dj+|r|}\), giving \(|F|<2^{R+1}\).

For \(F=0\) the odd parts force \(r=0\) and
\(j(2h+1)=(j-2k)M\). Put \(e=v_{29}(s)\le5\).
Matching 29-adic valuations gives
\[
 j\big(1+2v_{29}(v)-2v_{29}(w)\big)=(j-2k)(1+2e).
\]
Consequently \(M\mid(2h+1)(1+2e)\), and \(\gcd(M,1+2e)=1\).
The shift range forces \(2h+1=\pm M\). At the upper endpoint
\(k=0\), the odd parts give \(|v|=s,w=1\). At the lower endpoint
\(k=j\), they give \(|v|=1,w=29s\). In each case the sign either
gives the entire candidate as above, or the opposite orientation
gives gcd one. This proves the strict bound for every proper gcd.

| Maximum odd-part bits \(C\) | \(R+1\), with \(g<2^{R+1}\) for proper gcds |
|---:|---:|
| 64 | 255,167 |
| 93 | 290,478 |
| 54,157 | 6,000,311 |
| 54,158 | 6,000,366 |
| 1,000,000 | 25,776,117 |

Thus the zero positions and proper gcds through \(C=54\,157\)
are determined by the residues of \(2^U\) modulo all odd prime
powers through \(2^{6\,000\,356}\) with the whole-label cases evaluated
explicitly. This statement concerns factor detection. The Jacobi
signs at nonzero positions can use other information. The residual
depends on \(s\), so applying the recovery formula per label still
requires handling individual candidates.

## Checks and cost

At reduced exponents \(u=131,509\), all 6,420 tests across the
shift range agreed on the direct gcd, the shifted gcd modulo the
stripped norm and divisibility of both residuals. There were 64
proper hits. Twelve additional whole-label exceptions were checked
with both orientations of the sign.

At the prize exponent, use shifts \(165\,930,-165\,931\) and \(w=1\).
Choose the odd representative \(v\equiv-s2^{U-h}\pmod p\)
between \(-p\) and \(p\) for four previously known hits.
The exact gcd was \(p\) for all eight choices.

| Index | Supplied prime |
|---:|---:|
| 5,332 | 16,964,989 |
| 25,829,808 | 26,132,819 |
| 31,699,139 | 36,899,897 |
| 6,681,758 | 4,656,834,139 |

| Calculation | Largest modulus bits | CPU seconds for eight |
|---|---:|---:|
| Full norm | 331,926 | 0.085189 |
| Direct alignment | 33,237 | 0.012080 |
| Lattice residual | 32,736 | 0.017063 |

Both shorter calculations include constructing the residual and
reducing both inputs. The lattice calculation includes relation
selection for each case. These timings measure aligned individual
hits chosen in advance. They give no estimate of new factors found
per probe. The single-thread nice-19 M4 replay used 0.176891
internal CPU seconds, 0.36 elapsed seconds and 44,138,496 peak
resident bytes. Development runs were additional. GPU and Colab
use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_fareyboxaligned.py
~~~
