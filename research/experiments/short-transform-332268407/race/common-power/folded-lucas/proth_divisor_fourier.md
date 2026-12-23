# Trading squarings for the size of a cyclic calculation

For the [two groups of 2,950,000 survivors](proth_divisor_channels.md)
I tested an alternative to computing Euler's totient. Generating the
two exponents in one term of the Fourier sum costs **170 modular
squarings and 44 or 50 additional products** by binary powering.
Direct Monte Carlo estimation would need more
than \(2^{332192599}\) independent samples for the root mean
square error to reach the signal magnitude on a hit.

The proposed acceleration was to evaluate the sum in a small matrix
ring, so exponents could be reduced modulo the product as we go.
It runs into a precise limit. In the version with a common readout
across labels, skipping \(j\) final squarings requires at least
\(2^j+1\) coordinates in the local calculation at a prime label.
Under the additional divisor model below, matrices of dimension below
262,144 over the product modulus or any of its powers **give zero
whenever 18 or more final squarings are skipped**. At higher precision
even one skipped squaring suffices in this dimension range.
The bound concerns the specified cyclic evaluations. It leaves
noncyclic coefficient calculations and other summation algorithms open.
[Replay](proth_divisor_fourier.py)

## The sum to evaluate

Take any group queried in the two-block search. Write \(P\) for
the product of its candidates \(n_j=1+2^m h_j\), \(m=332192816\).
The anchor \(\ell=p_0\) or \(p_1\) divides every included \(h_j\).
The 26 multiplier primes have squarefree product \(w\).
The [residue scan](proth_divisor_channels.md) verifies \(\gcd(P,w)=1\).
Every prime label \(r=n_j\) occurs once, as it exceeds all nonzero
multiplier differences.

Take \(b=c2^s,\ e=\ell b\), with \(1\le s\le m\), \(c\mid w/\ell\).
Require \(b\ge a\) at every \(q^a\parallel P\), \(q\) prime.
The sieve gives \(q>2^{22}\), so
\(a\le 2950000(m+3225)/22 <2^{46}\).
Both \(c=1,s=46\) and \(c=w/\ell\) at any stated depth suffice.
With the first choice, compute \(x^b\) by 46 squarings and then
raise to the 125-bit \(\ell\). Its binary weight is 45 or 51.
The cost above covers the two powers modulo \(P\). Evaluating
complex phases and summing the terms would take additional work.

For the canonical residue \([z]_P\) define integer polynomials
\[
       A_v(X)=\sum_{x=0}^{P-1} X^{[x^v]_P},\qquad
       F(X)=A_e(X)-A_b(X).
\]
Write \(H\) for the set of prime labels as integers \(r=n_j\).
At a prime power \(q^a\parallel P\) every nonunit maps to zero
under either exponent. On units each map is uniform on its image.
The two images differ exactly when \(\ell\mid q-1\), since
\(\ell\nmid bP\). Consequently
\[
 F\ne0\quad\Longleftrightarrow\quad \ell\mid\varphi(P)
 \quad\Longleftrightarrow\quad [X^1]F\not\equiv0\bmod\ell .
\]
Indeed the coefficient at one in \(A_b\) is a product of
\(\gcd(b,\varphi(q^a))\), all coprime to \(\ell\). In \(A_e\) it
gains one factor of \(\ell\) for every qualifying \(q\). This
criterion also holds for repeated prime factors.

Call a group clean when no proper prime factor of an included
candidate is 1 modulo \(\ell\). The earlier divisor prior gives
risk below \(4.478\cdot10^{-23}\) of any such factor across both
blocks. In a clean group the differing prime components are exactly
\(H\). The coefficient at one would answer the search question
directly. Its count is unknown. The following tests address ways to
obtain a signal without enumerating the coefficients.

## One complex Fourier coefficient

Let \(\zeta_P\) be a primitive \(P\)-th root of unity. Then
\(F(\zeta_P)\ne0\) exactly when some \(q\equiv1\bmod\ell\) occurs
in \(P\) with multiplicity one. In particular every prime label
gives a signal, even if there are other qualifying factors.

CRT factors each complete sum into local sums evaluated at primitive
roots of the prime-power orders. For \(q^a\parallel P\) with
\(a\ge2\), the nonunits contribute \(q^{a-1}\) and the units cancel.
Group the units by their residue modulo \(q^{a-1}\). The \(q\)
lifts give a geometric sum with nonzero linear coefficient
\(v x^{v-1}\bmod q\), since \(v=b,e\) is coprime to \(P\).

At a prime \(r\) of multiplicity one let \(D_v=\gcd(v,r-1)\)
and let \(H_v\) be the image of the \(v\)-power map on the nonzero
residues. The local sum for a primitive root \(\eta\) is
\[
                       1+D_v\sum_{z\in H_v}\eta^z .
\]
It is nonzero since \(D_v\ge2\) and the powers
\(\eta,\ldots,\eta^{r-1}\) are independent over
\(\mathbb Q(\zeta_{P/r})\). This independence follows from coprime
conductors and the cyclotomic degree formula, and \(1=-\sum_{z=1}^{r-1}\eta^z\).

If \(r\equiv1\bmod\ell\), then \(H_e\) has index \(\ell\) in
\(H_b\). Change only this local root to \(\eta^t\). If \(t\notin H_b\),
the change of the \(b\)-sum has support on two disjoint cosets of
\(H_b\), larger than the support of the change of the \(e\)-sum.
The coefficients from the other local sums are nonzero. If
\(t\in H_b\setminus H_e\), only the \(e\)-sum changes.
Thus exactly \(H_e\) fixes the difference, proving it is nonzero
and giving **exactly \(D_e\) different conjugates** from this one
component. At a hit with the short exponents this is
\(2^{46}\ell>2^{170}\). An explicit minimal polynomial of the
answer would have at least that degree. An implicit or approximate
calculation has a separate cost question.

The coprimality condition matters. For \(P=49,\ b=70,\ \ell=3\)
the derivative of the power vanishes modulo 7. The remainder of
\(F\) modulo \(\Phi_{49}\) has degree 30, even though the only
prime component is repeated. This control lies outside the
verified multiplier conditions.

## Can we estimate the Fourier coefficient?

Take \(c=1\) and a uniform \(x\bmod P\). For any primitive root
\(\zeta_P\) the paired estimator
\[
             Z=\zeta_P^{x^e}-\zeta_P^{x^b}
\]
has mean \(\mu=F(\zeta_P)/P\). Suppose a hit \(r\) exists.
CRT factors the mean of each phase into local means, each of
magnitude at most one. Keep the factor at \(r\).
For \(e<r\), the additive Weil bound applied there to the three
polynomials \(x^e,x^b,x^e-x^b\) gives
\[
 |\mu|^2\le\frac{(e+b)^2}{r}
 < 2^{2s+125-m},\qquad
 \mathbb E|Z-\mu|^2\ge2-\frac{2(e-1)}{\sqrt r}-|\mu|^2 .
\]
In the first inequality use \(r>2^m\ell\) and the checked bound
\((\ell+1)^2/\ell<2^{125}\) for both anchors. The second uses
the cross term in \(|Z|^2\). The polynomials have nonzero leading
coefficients and degree below the field characteristic.
[Additive character bound, Lidl and Niederreiter, Finite Fields, Theorem 5.38](https://doi.org/10.1017/CBO9780511525926)

At \(s=46\) the variance exceeds one and
\(|\mu|^2<2^{-332192599}\). The sample mean from \(k\) independent
draws has mean square error equal to the variance divided by \(k\).
Even a budget of \(2^{64}\) draws would require
\(s\ge166096314\) for this method, since through \(s=166096313\)
the squared signal is below \(2^{-65}\) and the variance exceeds one.
This is a limit on estimating the complex number with this statistic.
The bound leaves open other decision rules or exact cancellation.

## How early can an expansion see a hit?

At a prime label \(r\) put
\[
 L_r=(r-1)/D_e=2^{m-s} h_j/\gcd(h_j,c\ell).
\]
In particular \(L_r\ge2^{m-s}\). Form the local difference \(F_r\)
by using modulus \(r\) alone. Its expansion at \(1+T\) over
\(\mathbf F_r\) first has a nonzero term at degree \(L_r\).

For the Euler derivative \(\theta=X\,d/dX\), one has
\[
       \theta^t F_r(1)=\sum_{x\bmod r}(x^{et}-x^{bt})
              =\begin{cases}0&0\le t<L_r,\\-1&t=L_r\end{cases}
                        \pmod r .
\]
The complete positive power sums vanish unless \(r-1\) divides the
exponent. The \(b\)-sum has its first nonzero positive moment at
\(\ell L_r\). At \(t=0\) both counts are \(r\). Ordinary Taylor
coefficients through \(L_r\) are related by a triangular transform
with invertible diagonal \(t!\) since \(L_r<r\).

The choice \(c=w/\ell\) makes every \(L_r=L=2^{m-s}\).
On a clean group CRT now gives the exact readout
\[
 \theta^t F(1)\equiv0\quad(0\le t<L),\qquad
 \theta^L F(1)\equiv-\sum_{r\in H}P/r\bmod P,\qquad
 \frac{P}{\gcd(P,\theta^L F(1))}=\prod_{r\in H}r.
\]
At a non-hit component the two distributions are identical, and
each hit contributes its local moment repeated \(P/r\) times.
Reduction of powers of \(X\) modulo \(X^P-1\) is valid for these
moments modulo \(P\). Taylor coefficients at lower orders can
retain artifacts from other components when factorials are nonunits.

There is a sharp matrix realization over \(\mathbb Z/P\).
Use the lower triangular Pascal matrix \(Y_{ij}=\binom ij\)
on indices \(0\) through \(L\). Then
\((Y^a)_{ij}=\binom ij a^{i-j}\) for \(i\ge j\), by the binomial
theorem. Thus \(Y^P=I\) and the bottom left entry of \(F(Y)\) is
the desired moment, with no factorial inversions. The formula
defines the matrix implicitly. Computing its one entry by taking
the \(L\)-th power at each input restores all \(m-s\) squarings.
At \(L=2^{18}\), a dense vector of \(L+1\) residues of the first
product alone would exceed 32 decimal exabytes.

## Can a different cyclic matrix save those squarings?

Let \(Y\) be any \(d\)-dimensional matrix over \(\mathbb Z/P^k\)
with \(Y^P=I\). This includes simultaneous tests at multiple
matrices. For a prime power \(q^a\parallel P\) let \(T_q\) be the
CRT idempotent exponent that is 1 there and 0 on all other components.
For \(Y_q=Y^{T_q}\) one has
\[
             A_v(Y)=\prod_{q^a\parallel P}
                         \sum_{x\bmod q^a}Y_q^{[x^v]_{q^a}} .
\]
The factors commute. In the clean case only the hit components
can change between \(v=e,b\).

Work modulo each \(q^{ak}\) in turn. For a hit \(r\), \(Y_r^r=I\).
If \(q\ne r\), a nonidentity reduction of \(Y_r\) modulo \(q\)
requires a primitive \(r\)-th root in a field of degree at most
\(d\) over \(\mathbf F_q\), since \(X^r-1\) is separable there.
A matrix reducing to identity has order a power of \(q\) by
successive lifting, so is already identity. The next section bounds
the chance of the required field existing for \(d<2^{18}\).

At \(q=r\), write \(Y_r=I+N\). Over \(\mathbf F_r\) this is
unipotent and \(N^d=0\). Therefore for \(d\le L_r\) the two
local sums agree. In higher precision \(k\ge2\) and for
\(2d\le r-1\), \(N^{r-1}\) is divisible by \(r^2\) because
\(N^d=0\bmod r\). The binomial expansion of \((I+N)^r=I\)
gives \(rN U=0\) where
\[
  U=I+\sum_{i=2}^{r-1}\frac{\binom ri}{r}N^{i-1}+N^{r-1}/r .
\]
Take any integral lift to make the last quotient. Modulo \(r\)
this is identity plus a nilpotent matrix, hence invertible.
Thus \(rN=0\), forcing \(N^2=0\) modulo \(r^k\).
For \(L_r\ge2\) the local constant difference is zero exactly
and the linear coefficient vanishes modulo \(r\). The local sums
therefore coincide at every higher precision as well.

It follows that, subject to the cross-component estimate, all these
matrix outputs vanish for \(d<2^{18}\) and \(m-s\ge18\), even
on a group with a hit. If \(k\ge2\) the same holds for \(m-s\ge1\).
This statement concerns the evaluated difference. An algorithm
may have other information from constructing \(Y\) or the candidates.

## Bounding a root from a different component

Conditional on \(r=n_j\) being prime, for each specified
\(1<f\le\sqrt{n_l}\) for another survivor \(n_l\) in that block,
assume \(\Pr(f\mid n_l)\le1/\varphi(f)\). This includes the specific
residues selected using the other candidate. It is a model for
fixed numbers. The following size and counting bounds are deterministic.

Write \(r=1+Bh,\ qz=1+Bg\), \(B=2^m\), with \(q\ne r\) prime.
Here \(h,g<2^{3101}\) since the all-bits label has factor 1009.
Both labels contain the same anchor. Divide it out to obtain
\(u=h/\ell,\ v=g/\ell\), each below \(2^{2977}\).
Then
\[
                        qzu=rv+u-v.
\]
If \(d_0=\operatorname{ord}_r(q)<2^{18}\), it is a power of two
since every odd prime dividing \(r-1\) exceeds \(2^{124}\).
For \(q\equiv\pm1\bmod r\), \(q\ge r-1\) gives \(zu\le v+1\),
so \(\pm zu=u-v\) would hold as integers, impossible by parity.
Otherwise \(a=d_0/2\le65536\) is even and
\[
              r\mid q^a+1,\qquad r\mid (zu)^a+(u-v)^a .
\]
The two positive integers would be below \(r\) if respectively
\(q\le 2^{5068}\) or \(z\le2^{2091}\), since
\(5068\cdot65536+1<m\). Thus both bounds must be exceeded.

For a given pair, \(q\bmod r\) belongs to the subgroup of size
\(2^{17}\) and \(z\bmod r\) to one of its cosets.
The smaller member of \(q,z\) is below \(2^{166098021}<r\),
so there are at most \(2^{18}\) possibilities. At most one
can be below \(T=2^{5068}\). Two such distinct \(z_1,z_2\) would
have ratio in the subgroup. Order one or two is impossible by
positivity and size. Any other allowed order \(2a\) would imply
\(r\mid z_1^a+z_2^a<r\).

All prime factors of a possible divisor exceed \(Z=2^{22}\).
As in the [two-block bound](proth_divisor_channels.md),
\(f/\varphi(f)\le1+\lfloor b/22\rfloor/Z=:R_b\) for \(f<2^b\).
Charge the one small possibility separately. The resulting union
bound over the two blocks, covering every subgroup query at once,
is
\[
 2(2950000)^2\left(\frac{R_{5068}}{2^{2091}}+
            \frac{2^{18}R_{166098021}}{2^{5068}}\right)<2^{-2047}.
\]
This bounds the chance of the specified escape under the assumption.
The separate clean-group assumption is still needed for the
vanishing statement about the entire sum.

## Other coefficient fields

For matrices over fields of characteristics \(3,5,7,11\) and
\(134217773\) the degree requirement at any hit is at least \(2^m\)
over the prime field. Each characteristic is a nonsquare modulo
every hit by reciprocity and the fixed multiplier residues.
Thus its order contains the full 2-part of \(r-1\).

For characteristic two the bound is **at least \(2^{47}\)**
binary dimensions. A smaller order must be a power of two and
would give \(2^{2^{45}}\equiv\pm1\bmod r\).
Use \(2^{45}=105915m+169982192\) and \(2^m h=-1\bmod r\).
Then \(2^{169982192}\equiv\pm h^{105915}\bmod r\).
Both integers are below \(2^m\), have different parity, and
their sum is below \(r\). This is impossible. Also the original
histogram difference has even coefficients in the clean case since
the local nonzero unit counts are even. The dimension bound still
applies to revealing a primitive hit root after changing precision.
A representation may encode a field element implicitly.

## Verification

The replay checked 344 small spectra by exact cyclotomic division,
including 91 with repeated factors and 74 with possible interference.
It verified 26 local conjugate counts and 121 complete moment
calculations, four with multiple hits. It compared the squared norm
of the histogram difference with the difference in collision counts.
For each exponent the collision count is
\(\prod_{q^a\parallel P}(q^{2a-2}+\varphi(q^a)\gcd(v,\varphi(q^a)))\)
by counting nonunits and unit preimages. The mixed inner product
is the smaller collision count by the nested images. An independent
calculation using the Ramanujan sums of the squared absolute values
verified 505 spectra and all 136 affected local stabilizers.

The sampling replay evaluated every nonzero frequency at 769 and
12,289 by FFT. The peak squared signal was 0.009962 and 0.005109
respectively. The corresponding minimum single-sample variances
were 1.736 and 1.7996. Both total squared signals matched the exact
collision counts after normalization to within \(10^{-10}\).

Of 15,625 lifts of two-dimensional fifth roots of identity from
modulo 5 to modulo 25, exactly 625 survived. All had square-zero
difference from identity. One replay used 0.75 low-priority CPU
seconds. The full-width computations checked the constants and
risk estimates. Evaluating even the first prize-size sum remains open.

    rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --with numpy --python 3.12 python -B proth_divisor_fourier.py
