# One elliptic sequence for the Gaussian descendants

Both [screened candidates](grid_affine_word_gaussian.md) and any
other survivors for this parent can share an elliptic sequence. A
single 113-bit scalar initializes it. Four modular multiplications
per two steps then suffice, followed by two gcds to recover the
product of all prime labels in a batch. In reduced tests it recovered
both primes in each of two separate bands.

A conventional batch still carries the residues modulo a product.
For the two actual candidates the last required step is **332,192,838**.
This construction by itself gives no competitive full-size search time.
The [replay](grid_affine_word_gaussian_orbit.py) checks only the
parameters of the large candidates.

## The universal point

Use \(z=a+bi,\ P=a^2+b^2,\ \pi_h=1+2^hz,\ N_h=|\pi_h|^2\).
For the screened parent
\[
 a=90107176919498753,\qquad b=2^{55},\qquad
 P=9417377547035555689313636850860033.
\]
The residues below repeat because 2 has orders 4, 3 and 12
modulo 5, 7 and 13 respectively. The odd h give \(N_h=2\bmod3\).

| h modulo 12 | 1 | 3 | 5 | 7 | 9 | 11 |
|---|---:|---:|---:|---:|---:|---:|
| \(N_h\bmod5\) | 0 | 1 | 0 | 1 | 0 | 1 |
| \(N_h\bmod7\) | 3 | 5 | 2 | 3 | 5 | 2 |
| \(N_h\bmod13\) | 12 | 12 | 11 | 4 | 6 | 0 |

Trial division by 5 and 13 leaves only \(h=3,7\bmod12\).
More generally the proof uses \(h\ge3\), a positive odd a,
\(b=2^j\) with \(j\ge1\), and
\(N_h=2\bmod3,\ N_h\bmod7\in\{3,5,6\}\).
At a prime label both 3 and 7 are nonsquares by quadratic reciprocity.
At every prime divisor q, \(q>3,\ q\ne7\), and \(q=1\bmod4\) since
the imaginary coordinate \(2^hb\) is invertible and the norm vanishes.

Use
\[
 E:\quad y^2=x^3-441x,\qquad Q=(147,1764),\qquad
 r=x/21,\qquad u=r^2 .
\]
Let \(i^2=-1,\ [i](x,y)=(-x,iy),\ \eta=1+i\).
At any such q the addition law gives
\[
 r([\eta]R)=\frac{-i(r(R)^2-1)}{2r(R)},\qquad
 u([\eta]R)=-\frac{(u(R)-1)^2}{4u(R)} .
\]
The second formula loses dependence on the choice of i.

## Initial scalar and sequence

For each label take \(u_0=u([P]Q)\) and write \(u_j=X_j/Z_j\).
Compute the initial pair by a differential ladder starting from
\(r(Q)=7\). For \(r=U/V\), duplication gives the pair
\[
 ((U^2+V^2)^2,\ 4UV(U^2-V^2)).
\]
For neighbors with normalized coordinates \(U/V,W/Y\), addition
gives
\[
 ((UW+VY)^2,\ 7(UY-VW)^2).
\]
The neighbors differ by Q. The formulas follow from the chord law
and extend through infinity. Duplication has no common zero. A common
zero for addition would force equal finite normalized abscissas
whose square is \(-1\). Then the difference would be the identity
or the zero-abscissa point, impossible for Q. Square the two
coordinates of the resulting \([P]Q\) pair to initialize u. Continue
with
\[
 X_{j+1}=(X_j-Z_j)^2,\qquad Z_{j+1}=-4X_jZ_j .
\]
At an odd prime the output pair cannot vanish simultaneously unless
the input pair did.

## First infinity at a prime

Suppose \(p=N_h\) is prime. Then 21 is square and E is isomorphic
to \(y^2=x^3-x\) over the prime field by scaling x by 21.
Choose i so that \(\pi_h\) vanishes in the field. The endomorphism
\([\pi_h]\) has degree p, by the Gaussian endomorphism norm,
and zero differential. It is the p-power Frobenius times one of
the automorphisms \(\pm1,\pm i\). Since \(\pi_h=1\bmod4\), it
fixes all the four-torsion. Frobenius fixes the two-torsion, excluding
\(\pm i\). On the isomorphic curve a rational point with \(x=i\)
and \(y=1-i\) doubles to \((0,0)\), excluding \(-1\). Therefore
Frobenius equals \([\pi_h]\).

All \(2^h\)-torsion is rational, and \([2^h z]\) kills every rational
point. Composing with \([\bar z]\) gives \([2^h P]Q=O\). On the other
hand, Q is outside the image of \([\eta]\) on rational points.
For every finite nonzero image abscissa the identity
\(x([\eta]R)=(-i/2)(y(R)/x(R))^2\) gives a square since
\(-i/2=((1-i)/2)^2\). But \(x(Q)=21\cdot7\) is a nonsquare.
As P is odd and \([2]\) factors through \([\eta]\), the point
\([P]Q\) is outside the image too.

Now \(E[\eta^{2h}]=E[2^h]\). Its image under \([\eta]\) is
\(E[\eta^{2h-1}]\) by inclusion and cardinality. Thus \([P]Q\)
first reaches infinity after precisely \(2h\) updates. Working back
from that first infinity, the preceding values are \(0,1,-1\) in
reverse order. In particular \(u_{2h-3}=-1\).

## Excluding proper prime divisors

Let \(\ell\le h\le H\) with
\[
                 2^{H-\ell}\sqrt P<2^\ell-2.                 \tag{1}
\]
At any prime divisor q of \(N_h\), if \(Z_j\) first vanishes at
\(j\ge2\ell\), then \(q=N_h\).

Indeed the first vanishing means that \([P]Q\) has exact
\(\eta\)-depth j. Its Gaussian multiples generate all of
\(E[\eta^j]\). The annihilator ideal contains \((\eta^j)\) and
no smaller power, hence is precisely \((\eta^j)\) and its quotient
has \(2^j\) elements. Since i is rational over this field, the
entire kernel is rational. Put \(R=2^\ell\). In particular \(E[R]\)
is rational.

For \(q=1\bmod4\), the usual [Gaussian Frobenius
description](grid_gaussian_orbit.md#why-a-prime-reaches-zero-at-the-prescribed-index)
gives Frobenius \([\beta]\) of norm q on this curve. Equivalently,
take a Gaussian prime of norm q whose differential vanishes and
absorb the automorphism into that prime as above. The rationality
of \(E[R]\) gives \(\beta=1\bmod R\), since an endomorphism
annihilating \(E[R]\) factors through \([R]\) and the endomorphism
ring here is \(\mathbb Z[i]\).
After conjugation if necessary \(\beta\) divides \(\pi_h\).
If q were proper, both it and its complementary Gaussian factor
would give
\[
 \pi_h=(1+Rc)(1+Rd),\qquad
 c+d+Rcd=2^{h-\ell}z,\qquad c,d\ne0 .
\]
Since \(|c|,|d|\ge1\), the left side has magnitude at least
\(R|cd|-|c|-|d|\ge R-2\), contrary to (1).

For one label take \(\ell=H=h\). Then
\(\gcd(X_{2h-3}+Z_{2h-3},N_h)\) is \(N_h\) for a prime and 1
otherwise. A zero of this sum modulo q necessarily gives its first
infinity three steps later, since infinity persists.

## Batch readout and checks

For any set of distinct eligible h satisfying (1), take
\(M=\prod_h N_h\). Compute the recurrence once modulo M. Then
\[
 \boxed{\displaystyle
 \frac{\gcd(M,Z_{2H})}{\gcd(M,Z_{2\ell-1})}
       =\prod_{h:\ N_h\ {\rm prime}} N_h .}
\]
Whenever q divides a denominator the numerator is a unit at q,
so every later denominator has the same q-adic valuation, capped
at its multiplicity in M for the modular computation. Earlier
occurrences cancel completely. Every remaining divisor is a prime
label by the exclusion. It cannot also divide a different label in
the band, by applying that same exclusion to the other label.

For the actual parent (1) holds through \(H=2\ell-57\) for
\(\ell\ge115\), since \(\sqrt P<2^{57}-1\). Starting at 166,096,347
therefore allows an elementary upper endpoint of 332,192,637.
The two screened h values have required first-infinity indices
332,192,694 and 332,192,838. These are computed indices only.

| a | b | Band | Eligible shifts tested | Prime shifts |
|---:|---:|---:|---:|---|
| 90,923 | 128 | 79–131 | 18 | 79, 115 |
| 41,783 | 524,288 | 99–177 | 27 | 99, 151 |
| 90,107,176,919,498,753 | 36,028,797,018,963,968 | 115–171 | 20 | none |

The replay retains the shifts 1 and 9 modulo 12 as known composite
controls. The smaller parents have the same coordinates modulo
2,730 as the original. All 65 individual checks agreed with FLINT
and with the base-three Euler criterion. The batch quotient matched
the individual results on 15 subsets including an empty subset.
Independent affine group arithmetic verified the initial scalar and
888 subsequent steps at the four primes. A single local run took
0.124 CPU seconds.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_affine_word_gaussian_orbit.py
~~~
