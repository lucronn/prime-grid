# How much space does the shared Gaussian orbit need?

The [two screened labels](grid_affine_word_gaussian.md) are coprime.
Their least common multiple has **664,385,758 bits**. Combining them
in a conventional residue therefore saves no bits through a common
divisor. Both primality questions remain open.

The second check concerns one particular way of compressing the
[shared sequence](grid_affine_word_gaussian_orbit.md). Each step
represents the entire batch by a pair of Gaussian-integer polynomials
in the half shift \(Y_h=2^{(h-1)/2}\). The coefficients may change
arbitrarily between steps. Suppose the batch contains a prime and
each step writes out the coefficients in dense binary. Each block of
64 successive states in the first 332,192,694 states forces at least
one real or imaginary component this large.

| Labels | Lower bound W on log₂ Gaussian LCM norm | Degree limit | Component bits | Years at 320 GB/s |
|---:|---:|---:|---:|---:|
| 2 actual | 664,385,757 | 1 | 55,365,446 | 0.00000356 |
| 500,000 | 124,091,793,868,062 | \(2^{35}\) | 9,344,550,409,628 | 0.600 |
| 1,000,000 | 293,188,194,868,062 | \(2^{35}\) | 23,435,917,159,628 | 1.506 |
| 5,000,000 | 1,717,959,402,868,062 | \(2^{35}\) | 142,166,851,159,628 | 9.134 |

The larger rows illustrate hypothetical batch sizes. The time column
prices just one component per disjoint block, 5,190,510 writes in all,
using decimal GB and 365.25 days per year. Arithmetic, reads and all
other writes are free in this model. These numbers apply to a single
successful batch under the stated materialization rule. They give no
discovery ETA or lower bound on general search work. Smaller batches,
shared storage, sparse coefficients and direct endpoint algorithms
require separate analysis.

[Arithmetic replay](grid_affine_word_gaussian_cost.py)

## Exact two-label check

Put \(z=A+Bi,\ P=A^2+B^2,\ A=90107176919498753,\ B=2^{55}\).
For \(\ell=166096347,\ t=2^\ell,\ k=2^{72}\), the two labels are
\(F(t), F(kt)\), where \(F(u)=1+2Au+Pu^2\). A common divisor divides
\[
 k^2F(t)-F(kt)=(k-1)(2Akt+k+1).
\]
Multiply \(F(t)\) by \((2Ak)^2(k-1)^2\) and substitute
\((k-1)2Akt\equiv-(k-1)(k+1)\) to show that the divisor divides
\[
 C=(k-1)^2\big(P(k+1)^2-4A^2 k\big).
\]
Computing t modulo C gives \(\gcd(C,F(t),F(kt))=1\).
The bounds \(Pu^2<F(u)<(P+1)u^2\) give the same bit length for
the product at both ends. Coprimality of the norms implies
coprimality of the Gaussian labels \(1+uz\) too.

## Shared factors in larger batches

Consider distinct odd h in \([\ell,2\ell-57]\) surviving division by
5 and 13. They satisfy \(h=3,7\bmod12\), so write
\[
 \pi_h=1+2^hz=1-\gamma\beta^j,\qquad
 h=3+4j,\quad \gamma=-8z,\quad \beta=16.
\]
The span of j is at most \(M=\lfloor(\ell-57)/4\rfloor=41524072\).
Let \(L\) be the Gaussian LCM of the \(\pi_h\). Each Gaussian prime
power \(\rho^e\) dividing at least two labels has \(\beta\) invertible
of order \(t\le M\) modulo that power. The occurrences are in one
residue class modulo t, since \(\gamma=\beta^{-j}\) there. Occurrences
after the first number at most \(\lfloor M/t\rfloor\). Counting each
e separately accounts for the full logarithmic loss in passing from
the product to L.

Let \(D(T)\) bound the sum of \(\log_2 N(\rho)\) over those levels
with \(t\le T\), counting each level once. The product of
\(\beta^u-1\) for \(1\le u\le T\) contains the highest such power
of each prime. Its log norm is at most \(4T(T+1)\).

A second product uses \(G=119>\log_2 N(\gamma)\),
\(S=\lfloor\sqrt{8T/G}\rfloor,\ R=\lfloor T/(S+1)\rfloor\).
The \((R+1)(S+1)>T\) values \(\beta^u\gamma^v\) in the rectangle
\(0\le u\le R,\ 0\le v\le S\) lie in a group of size t modulo each
power. Two coincide. Canceling common factors gives one of
\[
 \beta^a\gamma^b-1\quad (0\le a\le R,\ 0\le b\le S,\ a+b>0),
 \qquad
 \beta^a-\gamma^b\quad (1\le a\le R,\ 1\le b\le S).
\]
All are nonzero by norms since P is odd and exceeds one.
Each log norm is at most \(8a+Gb+2\), or \(8a\) when \(b=0\).
Their product again contains each highest power. With
\(U=4R(R+1),\ V=GS(S+1)/2\), take
\[
 D(T)=\min\{4T(T+1),\ (2S+1)U+(2R+1)(V+2S)\}.
\]
Summing by extra occurrence gives the loss bound
\(E=\sum_{i=1}^M D(\lfloor M/i\rfloor)=43004607131938\).
For n shifts, successive h differ by at least four, so
\[
 \log_2 N(L)>W=n(332192806+4(n-1))-E.
\]
Any ordinary integer divisible by all the norms is a Gaussian
multiple of L, giving at least \(W/2\) bits for a full ordinary
residue space. These cardinalities alone say little about the sizes
of the particular states visited by the recurrence.

## Allow a different polynomial pair at every step

Let \(K=\mathbb Q(i,s),\ s^2=-2z,\ Y=1/s\). The absolute degree is
four since \(4P\) is a nonsquare norm. For each prime power dividing
\(\pi_h\) we may lift to K with \(s\equiv Y_h^{-1}\). Indeed
\(2zY_h^2\equiv-1\), and the root is simple since \(2z\) is a unit.
The lifted prime has the same norm and preserves the exponent.
Choosing one lift for each highest power in L suffices.

A polynomial pair evaluated at \(Y_h\) must generate the unit ideal
modulo \(\pi_h\) and represent the required projective state.
Evaluation at Y then represents it at the chosen lifts. Write H
for absolute logarithmic projective height in bits. If two distinct
points U,V agree projectively at all these powers, the product
formula on their determinant gives
\[
 W<4\big(H(U)+H(V)+1\big).
\]
Indeed the determinant relative to the two local maximum norms
loses the specified powers at finite places and costs at most a
factor of two at each infinite place.

For \(f([X:Z])=[(X-Z)^2:-4XZ]\), the archimedean maximum after
updating a pair of maximum one lies between \(4(3-2\sqrt2)>1/2\)
and 4. The lower bound minimizes \(\max((1-r)^2,4r)\) for
\(0\le r\le1\). At odd finite places the normalized maximum is one.
Above two it is at least \(1/4\). Thus
\[
 2H(U)-3\le H(f(U))\le2H(U)+2.
\]
Two consecutive representatives of height at most \(W/12-1\)
must therefore follow f exactly in K, by applying the determinant
inequality to the updated first point and the second.

## Why a short exact orbit must grow

There is a unique place of K above two, with residue field
\(\mathbb F_2\) and valuation in quarters when \(v(2)=1\).
Indeed \(z\equiv1\bmod 2^{45}\) has a square root in
\(\mathbb Q_2(i)\) by Hensel's lemma. The completion is
\(\mathbb Q_2(i,\sqrt{-2})=\mathbb Q_2(\zeta_8)\), totally
ramified by the Eisenstein polynomial \((1+t)^4+1\).

The fixed points are infinity and \(\alpha=1/(1\pm2i)\).
The two finite ones differ by valuation 2 and
\(v(\alpha-1/\alpha)=5/2\). For a unit x let d be the larger
of its two distance valuations to the finite fixed points. It
cannot equal 2 because the residue field has just one nonzero
element. For either choice of \(\alpha\),
\[
 f(x)-\alpha=-\frac{(x-\alpha)(x-1/\alpha)}{4x}.
\]
When \(d<2\), one has \(d\le7/4\), and while the orbit stays
among units the next d is \(2d-2\). It leaves the units within
three steps. For a finite nonzero nonunit,
\(v(f(x))=-2-|v(x)|\), and zero maps to infinity.
When \(d>2\), the first update takes d from at least \(9/4\)
to at least \(5/2\), then each step adds at least \(1/2\).
Thus by step eight the distance valuation to a fixed point
is at least six, using \(v(1/x)\) at infinity. The replay
checks the two extremal starting depths \(7/4,9/4\) at each
finite fixed point in the local field.

In a batch containing a prime, the first \(2\ell\) states are
distinct modulo that prime since its first infinity occurs at
step \(2h\). An exact lift of 64 consecutive states therefore
cannot reach a fixed point by step eight. Since the dyadic place
has full local weight, the product formula gives
\(H(x_8)\ge6-1-\log_2\sqrt5>3.5\). The height recurrence gives
\(H(x_{63})>3+2^{54}>W/12\), using \(W<2^{55}\) throughout this
band. This contradicts a block of 64 low representatives.

Finally \(H(Y)=\tfrac12\log_2(2|z|)<29\). A pair of degree at most
d whose real and imaginary coefficient components each have at
most w magnitude bits has height at most
\(w+1+\log_2(d+1)+29d\) by evaluation at all places.
Consequently one component per block exceeds
\(\lfloor W/12\rfloor-29d-\operatorname{bitlength}(d+1)-2\)
bits. The table charges only that many bits.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_affine_word_gaussian_cost.py
~~~
