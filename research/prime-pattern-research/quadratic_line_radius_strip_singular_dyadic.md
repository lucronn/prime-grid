# A dyadic section by Gaussian lattice cosets

## Protocol · 2026-12-19

For the [single-coefficient centers](quadratic_line_radius_strip_singular_port.md)
with \(2^{48}\mid A\), try a dissection directly in the
Gaussian marker \(x^2+4z^2\). Seek a short list of lattice
cosets in \(x,z,t\), then split them into products of
independent square theta functions. Test whether the
individual cosets can cancel after projecting to the
actual allowed centers and parameter weights.

* For \(B=3^s,\ s=1,3,5\) and fresh \(s=7,9\),
  compare direct positive triples with the scaled lattice
  sums for every coefficient through original height 32,768
  at \(k=6,8,10,12,14\). Check the ordinary mark,
  divisibility by three and three triangular masks against
  elementary divisor counts. Reject any mismatch.
* At half-depths \(r=6,\ldots,12\) check every slope
  and count possible rectangular sublattices of bounded
  index by primitive directions. Seek any escape from
  the finite-difference lower bound. Test the arithmetic
  of the production constants without large powers.
* At \(s=15,17,19\), \(k=8,10,12\) respectively,
  use two positions \(t=1,3\). Take
  \(A\in9B+(9B/2,9B)\), \(A=1\bmod3\),
  \(2^k\mid A\). For each desired position force the
  other label to be seven modulo 49. Scan in increasing
  order until every slope occurs with an actual prime
  at the desired position or exhaust the interval.
  Verify positive examples by trial division. Use tiny
  single-thread checks and no fitted model.

## A fixed section as skew lattice sums

Over the binary field put \(\Delta(q)=\sum_{j>0,\ j\ {\rm odd}}q^{j^2}\).
Frobenius gives
\[
 U_{2^k}(\Delta^5\Delta(q^B))
  =\sum q^{(x^2+4z^2+Bt^2)/2^k}
\]
over positive odd triples for which the exponent is integral.
Here \(B=3^s\) with \(s\) odd, and \(U_d\) takes coefficients
at multiples of \(d\) and divides exponents by \(d\). An
arbitrary weight \(H(|t|)\) can accompany each term.
Independently sign the three variables to make each
\(1\bmod4\). This gives one signed triple per positive
triple and avoids division by two.

Take \(k=2r+2,\ r\ge2,\ S=2^r\). For each
\(1\le w<S,\ w=1\bmod4\), choose
\[
 x_w^2=-B-4w^2\bmod2^k,\quad x_w=1\bmod4,\qquad
 L_w=-2w/x_w\bmod S .
\]
The right side of the square congruence is \(1\bmod8\).
Choose the unique \(x_w\bmod2^{k-1}\) in the indicated
sign class. Put
\[
 c_w=\frac{x_w^2+4w^2+B}{2^k},\qquad
 d_w=\frac{x_wL_w+2w}{S}.
\]
Then the answer is the sum of the following **\(2^{r-2}\)**
theta series, each over \(u,v\in\mathbb Z,\ t=1\bmod4\).
\[
 \boxed{\quad
 \sum H(|t|)\ q^{\,c_wt^2+(x_wu+d_wv)t+(Su+L_wv)^2+v^2}
 \quad}
\]
Indeed \(w=z/t\bmod S\) and the substitution is
\[
 z=wt+Sv,\qquad x=x_wt+2S(L_wv+Su).
\]
Expansion gives the integral exponent above. Conversely
at fixed \(z,t\) the required square roots in \(x=1\bmod4\)
are one residue modulo \(2^{k-1}=2S^2\). The substitution
hits that whole residue exactly once.

At \(k=48\) the dissection has **2,097,152** terms.
It replaces the original dyadic square condition by a
binary shear \(L_w\), a mixed term with \(t\) and a
free signed sum. The same weight works for the [balanced
bits](quadratic_line_radius_strip_singular_budget.md) and
[divisor probes](quadratic_line_radius_strip_singular_divisors.md).

## Exact minimum for termwise lattice covers

Require each affine lattice in a dissection of the signed
triples to lie in the prescribed congruence and the union
to cover it. Fix \(t=1\). Take two lattice points differing
by \((\delta x,\delta z)\). If \(j=v_2(\delta z)<r\),
subtracting the square congruences gives
\(2^{j+2}\mid\delta x\), since the two \(x\)'s add to
two modulo four. The next point on the same line also
belongs to the lattice. The second difference of its
norm is
\[
                  2(\delta x)^2+8(\delta z)^2 ,
\]
of valuation \(2j+3<k\), impossible. Thus a single
lattice at \(t=1\) can cover only one \(w\). Every
\(w\) occurs there. This proves optimality in this
termwise class, including arbitrary affine changes of
variables with integral images.

### Separating the Gaussian coordinates

For each fixed \(t\), in coordinates \((x,2z)\) the
homogeneous lattice of the displayed dissection is
\(2S\Lambda_L\), where
\[
            \Lambda_L=\{(a,b)\in\mathbb Z^2:a=Lb\bmod S\}.
\]
An affine product of two independent shifted squares
in these coordinates uses two orthogonal integer
directions. A rectangular sublattice of \(\Lambda_L\)
along a primitive direction \((a,b)\) and its perpendicular
has index at least
\[
 I_L(a,b)=\frac{S(a^2+b^2)}
                   {\gcd(a-Lb,S)\gcd(b+La,S)} .
\]
The least multiples of the two directions give equality,
since the covolume of \(\Lambda_L\) is \(S\).
At most one gcd is even, as \(1+L^2\) is odd.

At \(r=23\) every \(L=6\bmod8\) modulo \(S\) occurs
exactly twice. In fact \(x_w=1\bmod4\) gives the low
bits. For distinct \(w,w'\), the root congruences give
\(2^{j+2}\mid x_w-x_{w'}\) for \(j=v_2(w-w')\).
Therefore \(L_w-L_{w'}\) has valuation \(j+1\) if
\(j+1<r\), and vanishes modulo \(S\) otherwise.

Take \(T=2^{16}<S\). If \(I_L(a,b)\le T\), exchange
the two directions if needed to make \(a-Lb\) even.
Then \(b\) is odd and \(a\) is even. Fix the sign so
\(b>0\). This direction permits at most
\(T/(a^2+b^2)\) residues of \(L\bmod S\), by the
required power of two in \(a-Lb\). At
\(h=\max(|a|,b)\) there are exactly \(h\) pairs with
these parities and sign before checking primitivity.
Indeed odd \(h\) requires \(b=h\), and even \(h\)
requires \(a=\pm h\). Thus at most
\[
       T\sum_{h\le\sqrt T}1/h<7T
\]
of the \(2^{20}\) distinct shears admit this small
index. Every other shear needs more than \(T\)
rectangles to cover even its one fixed-\(t\) lattice
by density. Rank-one subsets have density zero. The
two occurrences of each shear lie on distinct
slopes. Consequently **more than 77,309,411,328**
rectangular pieces are needed, already at \(t=1\).
This bound assumes termwise admissible affine images
with orthogonal directions at fixed \(t\). It allows
overlap and arbitrary shifts. It leaves open identities
using off-congruence terms that later cancel or changing
the meaning of the coordinates.

## Distinguishing the sums at actual eligible centers

The following separate result uses GRH for the Dedekind
zeta functions of specified abelian extensions of
\(\mathbb Q(i)\), a stronger hypothesis than the
Dirichlet GRH of the original budget. For
\[
 \begin{gathered}
 k=48,\quad 48\le K\le14700000,\quad n=2^{18},\quad Y=2n,\\
 B=3^{209590315},\quad X=3^{209590328},\quad D=3^{69863447},
 \end{gathered}
\]
use the [actual center class](quadratic_line_radius_strip_singular_port.md)
including its [eight witness residues](quadratic_line_radius_strip_singular_witness.md).
An input coordinate consists of a specified positive
odd \(t<Y\) and any pair of canonical signed residues
\(x,z\bmod2^K\) with \(x,z=1\bmod4\) and
\[
                  x^2+4z^2+Bt^2=0\bmod2^{48}.
\]
Its bit is the parity of representations of the
center at that coordinate. **Every input coordinate
can occur alone**, by a prime at that position with
no Gaussian representation at any other position.
The resulting functions on the full center class
have binary rank
\[
         2^{18}2^{K-2}2^{K-47}=2^{2K-31}.
\]
For each allowed \(z\), the signed \(x\) is a single
residue modulo \(2^{47}\), giving the count.
Pooling instead by the dissection's \(w\) and the
position gives rank \(2^{21}2^{18}=2^{39}\), since
each pool has its own singleton. In particular no fixed
nonempty subcollection of those terms can be deleted
by an identity on the allowed centers.

### Isolating a position

For every other positive odd \(v<Y\), choose a distinct
prime \(Y<q_v<2^{48}\) with \(q_v=3\bmod4\). The
[explicit progression bound](quadratic_line_radius_strip_grh.md)
at modulus four supplies enough under GRH. For
\(Z=2^{48}\) a lower bound is \(Z/(4\log Z)-\sqrt Z\log Z\),
exceeding \(Y+n\). For \(p=A-Bt^2\), require
\[
             p=q_v+B(v^2-t^2)\bmod q_v^2 .
\]
This is a unit class because the two factors \(v\pm t\)
are even with all prime divisors at most \(Y\).
Now \(q_v\parallel A-Bv^2\). An inert Gaussian prime
has even valuation in any nonzero sum of two squares.
Thus every competing term has zero representations,
including before reduction modulo two.

Combine these constraints with the fixed odd class
of the target label modulo \(DP_{19}\), where \(P_{19}\)
is the product of primes from five through \(Y\).
Denote the resulting unit class by \(a\bmod m\).
The [height bounds](quadratic_line_radius_strip_singular_budget.md)
give
\[
 \log_2 m<110730944+774905+96(n-1)=136671577 .
\]
The remaining requirement is a Gaussian prime generator
\(\pi=x+2iz\bmod2^{K+1}\) with norm \(p=a\bmod m\)
in the translated interval
\[
     B((Y-1)^2-t^2)+(X/2,X).
\]
Any representatives of the prescribed \(x,z\bmod2^K\)
can be used in this stronger congruence.

### The abelian extension and explicit prime count

Set \(F=\mathbb Q(i)\), \(R=2^{K+1}\). On the ray class
group of modulus \(Rm\mathbb Z[i]\), take the image of
the map to the ray class modulo \(R\) and the ideal
norm modulo \(m\). Principal generators congruent to
one modulo \(Rm\) have norm one modulo \(m\), so the
map is well defined. By ray class field theory its
image gives an abelian extension \(E/F\) of degree
\[
                 d\le R^2 m < 2^{166072000}.
\]
Here the Gaussian class number is one. The desired pair
of classes occurs in this image. At each odd prime power
in \(m\) the Gaussian norm maps units onto units by
the split product or the finite-field norm followed
by lifting a unit derivative. Apply CRT to a generator
with these norms and the prescribed residue modulo \(R\).
For any prime ideal in that ray class at \(R\), the
definition of ray equivalence gives an integral generator
in the prescribed residue.

Every character conductor divides \(Rm\mathbb Z[i]\).
The conductor-discriminant formula therefore gives
\[
 \log|\operatorname{disc}E|/d
 \le \log4+2\log(Rm)<2^{28}.
\]
Apply the [Grenié–Molteni bound, equation (39)](https://arxiv.org/pdf/2301.13457v2#page=24)
to \(E/F\) and the singleton class just specified.
For either endpoint \(y\), \(2^{332192809}<y<2^{332192831}\)
and \(\log y<2^{28}\). With \([E:\mathbb Q]=2d\)
the error is at most
\[
 \sqrt y\left[
  2\left(\frac{\log y}{8\pi}+\frac1{4\pi}+\frac6{\log y}\right)
  +\left(\frac1{2\pi}+\frac3{\log y}\right)
                     \frac{\log|\operatorname{disc}E|}{d}
 \right]<2^{166096447}.
\]
The main count on this interval exceeds
\(2^{332192809-166072000-28}=2^{166120781}\).
The lower endpoint is half-integral and the upper
endpoint a multiple of three. Any prime ideal counted
has norm \(5\bmod8\) by the prescribed dyadic residue.
An odd degree-two norm would be a square, so the norm
is a rational prime. Its representation by
\(x^2+4z^2\) is unique in the signed convention, by
Gaussian unique factorization and the odd real
coordinate. This proves the singleton assertion.

These centers certify independence. Producing a specified
one by searching for the prime in the quoted ray class
would already require a prime search. No frequency or
time saving for finding such a center follows.

## Checks and price

The [integer replay](quadratic_line_radius_strip_singular_dyadic.py)
compared 28,249 positive triple occurrences over the five
depths with the skew-lattice dissection. All 35,677
label parities and 17,050 weighted answer bits agreed
with direct divisor pairs, including fresh exponents
seven and nine. In 43,435 pairs of distinct slope
representatives the next point of the secant fell
outside the prescribed congruence. The rectangle checks
through \(r=12\) met the harmonic bound. At \(r=12\),
39 of 512 shears admitted index at most 128.

The two-position controls found every singleton.
Each selected prime was checked by trial division.

| \(s\) | \(k\) | Slopes per position | Centers tried for 1 | Centers tried for 3 |
| ---: | ---: | ---: | ---: | ---: |
| 15 | 8 | 2 | 19 | 20 |
| 17 | 10 | 4 | 29 | 40 |
| 19 | 12 | 8 | 99 | 97 |

The 304 visits were directed searches for fixed
examples. They provide no estimate of prime enrichment.
Using the [existing 68-answer allocation](quadratic_line_radius_strip_singular_budget.md)
at the higher product price gives 238,684 seconds per
answer after generation, checking, retries, slot charges,
proof and independent replay. Even one literal rectangular
dissection leaves under 3.09 microseconds per product at
that allocation. The [1,058-answer allocation](quadratic_line_radius_strip_singular_divisors.md)
of 15,277 seconds leaves under .198 microseconds.
Both figures optimistically give the entire answer time
to this one fixed parameter. The skew dissection avoids
the rectangular expansion, but its large coefficients
remain unevaluated. The [direct comparison](quadratic_line_deep.md)
therefore receives no improvement on 252,934–253,125
modeled T4-years. A useful follow-up would contract
the shear sum directly, allowing intermediate terms
outside the dyadic congruence.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B quadratic_line_radius_strip_singular_dyadic.py
~~~

Two M4 runs used .37 and .42 CPU seconds, .47 and .70
wall seconds, peak RSS 25,034,752 bytes. Checking the
printed Chebotarev formula used another .26 CPU seconds,
1.68 wall seconds, peak RSS 30,294,016 bytes. Total
1.05 CPU and 2.85 summed wall seconds. No production
powers, training, accelerator or cloud runs.
