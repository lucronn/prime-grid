# A 357,998-address search with one fixed theta power

A single binary coefficient reports whether an odd number of positions
on the prime grid carry a mark. Changing only the requested index gives
enough information to identify **every singleton**. Direct positive-pair
counts independently verified all 28,639,840 entries of the address table.

Using at most **57 coefficients in total**, the chance of selecting a prime
exceeds **50.6431%** under Dirichlet GRH, given exact answers. The
selector can fail on several simultaneous hits. An unconditional proof
and an independent repeat are required on the proposed integer.

The fastest tested shared reader here still visits \(2^{110730946}\)
initial residues at the target size. Applying the available divisions
by three leaves at least \(2^{166095737}\) monomials even within a
relevant residue class. Both explicit approaches miss the time budget.
The [direct median projection](grid_inspector.md) remains 165,480 T4
GPU-years before confirmation.

[Panel and selector](grid_sphere_four.py) ·
[Shared calculation and timings](grid_sphere_fourread.py) ·
[Independent replay](grid_sphere_fourcheck.py) ·
[Polynomial size proof](grid_sphere_foursections.md)

## The scalar

In characteristic two put
\[
 W(q)=\sum_{x>0,\ 3\nmid x}q^{x^2},\quad
 a_r=[q^r]W^5,\quad
 m=332192813,\quad D=2^m,\quad s=110730981.
\]
Use \(a_r=0\) at nonpositive indices. Put \(Z=24000000,\ Y=960001\),
\(K=ZD+B,\ D/2<B<D\) and \(N_r=K-Dr\). For \(c=0,\ldots,79\)
and \(h=72c^2\), Frobenius gives
\[
 \boxed{[q^{K+hD}]W^{5(1+D)}
      =\bigoplus_{-h<r\le Z} a_{r+h}a_{N_r}
      =\bigoplus_{r\in A} a_{r+h}a_{N_r}},
 \qquad
 A=\{Y<r\le Z:\ r\text{ prime},\ r=5\bmod12\}.
\]
This is a product of four unary square series with scales \(1,4,D,4D\).
The second equality uses the particular B below. At \(c=0\) every
address in A has weight one. The first and last are 960,017 and
23,999,981.

The coefficient \(a_r\) counts positive \(x^2+4y^2=r\) with both
coordinates prime to three, modulo two. It requires \(r=2\bmod3\).
For even r, swap \(x/2\) and y. Only \(r=8t^2,\ 3\nmid t\)
survive. For odd r, the [two-square count](proth_eta_window.md#one-finite-window-for-any-combination-of-bins)
gives support exactly at
\[
 r=p t^2,\quad p\text{ prime},\quad p=5\bmod12,\quad
 (t,6)=1,\quad \nu_p(t)\text{ even}.
\]
Indeed \(r=5\bmod12\) is nonsquare and the parity is \(\tau(r)/2\bmod2\).
The one odd valuation has to be 1 modulo four. In particular \(5^3\)
is absent.

## Encoding the grid

Impose \(K=1\bmod2^s,\ K=3^{14}\bmod3^{15}\). For every prime
\(5\le\ell\le Y\) impose \(K=0\bmod\ell^e\) with e minimal such that
\(\ell^e>Z\). Use the following exceptional even addresses.

* All 1,155 positive \(r=8t^2\le Z\) with \(t>0,\ 3\nmid t\).
* All 4,464 distinct negative \(r=8(t^2-9c^2)\) with \(0<t<3c\),
  \(3\nmid t,\ c\le79\).

In increasing order give each a different prime \(q_r=3\bmod4\)
from the first such primes above \(Z+72\cdot79^2=24449352\). They
run from 24,449,363 to 24,640,019. Impose \(K=Dr+q_r\bmod q_r^2\).
Thus \(q_r\parallel N_r\), excluding every two-square representation.

Write G for the product of the moduli and \(C=G/2^s\). The odd
part C has 3,049,709 bits. Choose \(B_0\) by CRT as the smallest
admissible B strictly above \(D/2+G\), then draw
\[
 B=B_0+Gv,\qquad 0\le v<L=2^{218412121}
\]
uniformly and independently for each new panel. Here \(GL<D/4\).
For every live address the interval from one step before the first
value to the last lies between \(2^{m-1}>10^{100000000}\) and
\(X=2^{332192840}<2^{3s-1}\). Each \(N_r\) is 17 modulo 24,
one modulo \(2^s\) and coprime to G. At the wheel primes from 5 to Y
its residue is \(-Dr\), and at an exceptional prime the nonzero
difference between addresses has smaller magnitude than that prime.
The [base-three half-power and discriminant test](proth_diffusion_pascalwheel.md#certificate-for-this-family)
therefore proves primality unconditionally on any successful proposal.

## Why the shifts introduce no stray addresses

If both factors contribute then \(r=2\bmod3\). For each wheel prime
from 5 through Y, \(\nu_\ell(N_r)=\nu_\ell(|r|)\) since
\(0<|r|\le Z\). If any such valuation is odd, a mark requires
\(N_r=p u^2\) with p that sole odd-valuation wheel prime and
\(p=5\bmod12\).

* For positive \(r=p t^2\) with this small p, choose one of two
  primes \(\sqrt Z<\ell\le Y\) in classes 5 or 7 modulo eight
  avoiding r. At least one does, since their product exceeds Z.
  Then \(u^2=-D t^2\bmod\ell\) is impossible as \((-2/\ell)=-1\).
* If r is odd, \(r=5\bmod12\). For negative r, \(|r|<Y\) and
  \(|r|=7\bmod12\). It cannot be a square or p times a square.
  For positive r at most one prime \(R>Y\) can divide r. Without
  a small odd valuation the only possibility is \(r=Rt^2\),
  and \(t>1\) would give \(r\ge25R>Z\). This is exactly A.
  With a small odd valuation and a large prime the only remaining
  case is \(r=pR\) with \(p=5\) or 17 and \(R=1\bmod12\).
  Then \(-2R\) must be square at all primes from 7 through 71
  except 17. The finite check starts with all 64,896 eligible
  primes \(Y<R\le Z/5\) and leaves zero.
* For even r, \(r=8(t^2-9c^2)\). Negative values are already
  excluded. For positive r the factors \(t\pm3c\) are below 2,000,
  so every odd prime factor is small. When all odd-prime valuations
  are even, \(r=2\bmod3\) forces the two-adic valuation odd.
  Then \(r=8u^2\), already excluded. Otherwise a mark would require
  \(r=2^a p t'^2\) with \(p=5\bmod12\). Now a is even by reduction
  modulo three, so the first case applies.

These exclusions hold for every allowed draw. A composite **at** a
live address can still be marked.

## Decoding and the stopping rule

Form the 80 columns \(a_{r+72c^2}\) over A. The first 77 columns
still have collisions. The first 78 distinguish all 357,998 positions.
With b answers left, stop if \(b\le12\). Otherwise spend one on
\(c=0\). On zero continue with an independent draw. On one keep
the current panel and ask the column splitting the remaining
addresses most evenly, breaking ties by lowest c. Repeat until one
address remains or the budget runs out. Only a single proposal is
allowed. The minimum, mean and maximum follow-up counts on singletons
are 12, 21.194842 and 49. The mean weights addresses equally.

Two simultaneous marks cancel in the first query. In a synthetic
three-hit test the XOR for 960,053, 960,077 and 960,137 led to
1,862,477. Count every odd multiple hit as a failure in the bound.

## Success with a fixed total budget

First suppose the marks on A are the prime indicators. Let \(n=357998\)
and \(f=G/\varphi(G)\). Directed products give
\(24.54077<f<24.54078\). Use
\[
 p=\frac{24.54077}{332192840\log2},\qquad
 q=\frac{24.54078}{332192812\log2},\qquad
 z=26140000,\quad
 P_2=q\,\frac{24.54078(1+1/Y)}{z\log2}.
\]
Under Dirichlet GRH the [fixed-step progression estimate](proth_diffusion_pascalrow.md#prime-probability-with-a-fixed-step)
gives a prime main term between p and q per address. For two distinct
addresses i,j apply the same Selberg square with cutoff \(2^z\) to
\(N_j\) conditional on \(N_i\) prime. For squarefree \(d\le2^{2z}\)
coprime to \(G(i-j)\), imposing \(d\mid N_j\) selects one reduced
progression for \(N_i\bmod Gd\). The main term is the same integral
as before times \(1/\varphi(d)\). Keep it common through the signed
sum. Beyond primes in G, at most one further prime is omitted since
\(|i-j|<Y^2\). Its totient multiplier is at most \(1+1/Y\).
The [harmonic bound](grid_sphere_overlap.md#mean-number-of-occupied-positions)
with only these primes omitted gives sieve denominator at least
\(z\log2/(f(1+1/Y))\), using \(1/(\ell-2)\ge1/(\ell-1)\).
Thus the pair main term is at most \(P_2\).
Here \(\log_2(Gd)<166060690\). The error per pair after summing
signed weights of magnitude at most one is at most
\(2^{2z+82}\sqrt X/L<2^{-35000}\).
Allow
\[
 u=p-(n-1)P_2-2^{-100},\quad v=q+2^{-100}.
\]
Then \(nu>0.01965434\).

Let \(a_b\) count addresses whose singleton path takes at most
\(b-1\) follow-ups. With prior continuation floor \(t=T_{b-1}\),
start at \(T_{12}=0\) and compute
\[
 T_b=t+(1-t)a_bu-t(n-a_b)v .
\]
To see this, let H be the number of primes and J the number on
paths short enough. The payoff is bounded below by
\[
 t+(1-t)J(2-H)-t(H-J).
\]
For H even this is at most t. At one it is exactly the singleton
payoff. For odd \(H\ge3\) it is at most zero for \(0\le t\le3/4\),
which holds throughout. Taking expectations, \(J(H-1)\) sums
ordered prime pairs, giving the recurrence without independence
within a panel.

A marked composite requires \(N_r=p' w^2,\ w>Y\) with \(p'\) prime.
For \(w\le2^{80}\) coprime to G this prime lies in one reduced
class modulo G over the original interval scaled by \(w^{-2}\).
Its expected contribution is at most
\(24.54078/(w^2(m-162)\log2)+2^{82}\sqrt X/L\).
For larger w sum \(1/w^2+1/L\) through \(\sqrt X\).
The union bound per panel is
\[
 \delta=n\left(\frac{24.54078}{Y(m-162)\log2}+2^{-79}\right)
 <3.975\cdot10^{-8}.
\]
Subtracting the risk for even 57 panels gives
\(T_{57}-57\delta>0.50643118\).
At 56 the same calculation gives 0.49653601. These are lower bounds.
Reserving 1,000 seconds of setup and two modeled proof runs of
2,256,001 seconds in 365 days leaves **474,087 seconds per answer**
at the cap, including drawing and decoding.

## Computing the answers

The shared reader computes the lower table \(a_{B+iD}\) once and
forms the desired scalar products with the small address table.
Write \(x=1+4z\) using a signed choice, with positive even coordinate
\(4j\) forced by \(N=1\bmod8\). The congruence is
\[
 F=z+2z^2+2j^2=(B-1)/8\bmod 2^{m-3}.
\]
For an upper index limit H set \(a=m+\operatorname{bitlength}(H)\),
\(R=2^{\lceil a/2\rceil},\ k=\lceil a/3\rceil,\ U=2^k,\ A'=R/(4U)\).
Take \(H=24449352\) here. In these tests \(k+3\le s\) and
\(8(A')^2\le U\). Like the [dyadic lift](grid_sphere_window.md#a-table-free-search),
one seed b modulo U gives
\[
 j_0=b/(1+4b^2),\quad z_0=-2bj_0\bmod U.
\]
This parametrizes every residue exactly once by the odd difference
quotients of the j map and \(z+2z^2\). Set
\(z=z_0+Ul,\ j=j_0+Uv\). The next k bits give
\[
 l=C+d v\bmod U,\quad
 C=\frac{(B-1)/8-F(z_0,j_0)}{U(1+4z_0)},\quad
 d=\frac{-4j_0}{1+4z_0}\pmod U.
\]
Take the last convergent \(r/q\) to \(d/U\) with denominator
\(q\le2A'\). Write \(w=qd-rU\), so \(|w|<U/(2A')\).
The coordinate box \(|x|\le R,\ 0<4j\le R\) has widths
at most \(2A',A'\) in l,v. Therefore \(ql-wv\) ranges over
length less than \(4(A')^2+U/2\le U\). There is at most one
line \(ql-wv=qC\bmod U\). For the exact integer line
\(ql-wv=qC+tU\) the original congruence also requires
\(rv=t\bmod q\). This gives step \((w,q)\) and a bounded parameter.
Substitution in F after removing the common \(U^2\) gives a quadratic
modulo \(2^{m-3-2k}\). Solve it as disjoint progressions, retaining
singular cases. Finally check the interval and divisibility by three.

The shared lift agreed with a separate half-width lift at every
eligible position. The reduced timing panels used \(Z=383\), shifts
0 and 72, and 24 active addresses on the unshifted query. They test
reader cost on small inputs without the large CRT wheel. Direct tests
give the prime decisions on those 24 addresses, also checked by FLINT.
The shared calculation returns the two parities. At \(m=39\) a
composite mark at address 200 canceled the prime at address 41
in the first answer.

| m | Initial seeds | Lines | Full-box hits tested | Shared ms | Earlier lift ms | Direct ms |
|---:|---:|---:|---:|---:|---:|---:|
| 31 | 16,384 | 506 | 531 | 22.707 | 54.496 | 0.043 |
| 35 | 32,768 | 2,015 | 544 | 50.551 | 216.675 | 0.045 |
| 39 | 65,536 | 7,901 | 549 | 115.703 | 878.271 | 0.056 |
| 43 | 262,144 | 8,063 | 613 | 430.181 | 3,548.792 | 0.054 |

Shared and direct columns use three-run median process CPU time.
The earlier [linear lift](grid_sphere_aligned.py) was timed once per
panel. The 8.25-fold improvement at 43 applies only to the two lifts.
At prize size **k = 110,730,946**. Even one operation per seed
excludes this method.

## Replay

The full-size CRT, address paths and bounds took 2.67 process CPU
seconds. With GMP seed 20261228 the digest of B in little-endian bytes
was 4b23c33bab837edd0564d76f245720e469e0ea2315642ba089849bcaaa3e786b.
The 4.95-second independent run checked all 75,617 odd wheel primes,
all 5,619 exceptional obstructions and the complete signature table.
The direct four-factor polynomial test gave 66 agreements. A separate
two-address example covered all four possible sets of prime positions
with positive-pair enumeration and the final proof. The measurements
used one low-priority thread and zero GPU time. No prize-size
coefficient was evaluated.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_sphere_four.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_sphere_fourcheck.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_sphere_fourread.py
~~~
