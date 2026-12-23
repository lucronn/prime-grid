# Low words of a quadratic norm for Mersenne candidates

Two calculations reproduced the first 64 bits of each coordinate
of \(2^p-1=a^2-db^2\) at three prize-size exponents. They took
0.0030 CPU seconds together on one run. The representation exists
for **every** prime exponent \(p\ge5\), including those yielding a
composite. For the [archived population](grid_census.md), prior
trial division already rules out zero symbols in over
\(3.84\cdot10^{17}\) linear probes per candidate under the reported
screening depths.

[Replay](grid_census_coords.py) · [Gauss sum](grid_census_gauss.md)

| p | a modulo \(2^{64}\), hex | b modulo \(2^{64}\), hex |
|---:|---|---|
| 332,211,157 | CE10E63AE56A0ADE | 912E1FAD9FC4FE27 |
| 332,268,407 | 654B544784B7AD60 | 3E6F7982FC620615 |
| 337,223,773 | D09AF77813C33226 | 528240386CB238D3 |

## Orientation and norm

Put \(M=2^p-1,\ h=(p-1)/2,\ \epsilon=(-1)^h,\ d=\epsilon p\).
Use a primitive p-th root \(\zeta\) and the orientation
\(\sqrt d=\sum_{j=1}^{p-1}(j/p)\zeta^j\). Let H contain the nonzero
quadratic residues modulo p. Then
\[
 \pi=\prod_{u\in H}(2-\zeta^u)=a+b\sqrt d,\qquad a^2-db^2=M .
\]
The subgroup H fixes the product. Its other conjugate uses the
complement of H, giving the norm \(\Phi_p(2)\). Since \(\sum H=0\bmod p\),
\(\pi=1\bmod2\mathcal O_{\mathbf Q(\sqrt d)}\), so a and b are integers
even though the ring uses a half-integral basis. Reducing at \(\zeta=1\)
over p gives \(a=1\bmod p\). Reduction at \(\zeta=2\bmod M\) gives
\(a+bG=0\bmod M\) for the [oriented Gauss sum](grid_census_gauss.md#why-the-sign-is-fixed)
G. The complementary product is a unit because 2 has order p at each
prime divisor of M and the complement omits 1. Thus b is a unit
modulo M and \(\gcd(a,b)=1\). Both real embeddings of \(\pi\) are
positive when \(d>0\), by pairing the opposite indices.

Additional roots of two give compatible norm representations. For
positive n coprime to p take \(w=2^{1/n}\) and \(nr=1\bmod p\).
The polynomial \(X^n-2\) is Eisenstein at every prime over 2 in
\(\mathbf Q(\zeta)\), since 2 is unramified. Thus \(\zeta^r-w\) has
relative norm \(\zeta-2\) and absolute norm M. Evaluation at
\(\zeta=2,\ w=2^r\bmod M\) kills this element. Norms to subfields
therefore come from a common element even on composite inputs.

## Computing a short prefix

Write \(F(z)=\prod_{u\in H}(1-z\zeta^{-u})\). Then
\(\pi=\epsilon F(2)\). For \(1\le n<p\), the power sums are
\(P_n=(-1+s_n\sqrt d)/2,\ s_n=\epsilon(n/p)\). Put
\([z^j]F=(U_j+V_j\sqrt d)/2\) with \((U_0,V_0)=(2,0)\).
Newton's identities give
\[
 2j(U_j,V_j)=\sum_{n=1}^j
 (U_{j-n}-ds_n V_{j-n},\ V_{j-n}-s_n U_{j-n}).
\]
The coefficients lie in the ring of integers, so both divisions
are exact. To read L bits keep just
\[
 (a,b)=\epsilon\left((1,0)+
 \sum_{j=1}^{\min(h,L)}2^{j-1}(U_j,V_j)\right)\pmod{2^L}.
\]

An independent implementation uses Euler's criterion at p for the
small signs and works in the integral basis \(1,(1+\sqrt d)/2\).
For \(p>2(L+1)\), take \(T=1-2P_1\). Then \(F(2)/T\) belongs to
\(1+4\mathcal O\) over 2. Its 2-adic logarithm is
\[
 \sum_{n\ge1} (P_1^n-P_n)\,2^n/n .
\]
Terms past \(2(L+1)\) vanish modulo \(2^{L+1}\) because
\(n-v_2(n)\ge n/2\). Writing the logarithm as \(4z\), exponentiate
through degree L since \(2j-v_2(j!)\ge j+1\). Multiplying by
\(\epsilon T\) and converting back to \(1,\sqrt d\) costs one bit
of precision. The normalization by T makes the exponential inverse
valid at 2.

## Linear Jacobi probes

Take coprime integers \(r\ge0,s\) and set
\(u=ra+sb\ne0,\ D=r^2d-s^2,\ U=\operatorname{oddpart}(|u|)\).
Then
\[
 (u/M)=\operatorname{sgn}(u)(D/U)=(2/p)\left(\frac{s-rG}{M}\right).
\]
For any odd prime dividing u at which r is a unit,
\(M=-D(b/r)^2\) in that field and b is a unit. If the prime divides r
then it divides b, and both M and \(-D\) are nonzero squares.
Thus \((M/U)=(-D/U)\). Reciprocity and \(M=7\bmod8\) give the
first equality including zeros. A negative u requires \(D<0\)
by total positivity in the real case.

To obtain the second equality, take \(r=1,s=0\) in the first.
Reciprocity for d gives \((a/M)=(A/p)\) for the signed odd part A
of a. Modulo eight the norm forces b odd, with \(v_2(a)=1\)
for \(d=5\bmod8\) and \(4\mid a\) otherwise. Since \(a=1\bmod p\)
we get \((a/M)=(2/p)\). The identity \(a=-bG\bmod M\) and
\((-G/M)=1\) give \((b/M)=(2/p)\), hence the second equality.
Also \(b=(2/p)\bmod4\) by the first equality with \(r=0,s=1\).

## When can a zero eliminate a candidate?

A zero requires a common prime divisor q of D and M. In the
[2,329,806-label census](grid_census_stream.py) the recorded minimum
trial depth is 76 and \(p<10^9\). For \(1\le r\le2^{22}\) and
\(1\le |s|\le2^{37}\), one has \(0<|D|<2^{75}\).
Under the recorded screening this excludes every zero. The rectangle
contains \(2^{60}\) pairs. The noncoprime fraction is bounded by
\(\sum_{k\ge2}1/k^2=\pi^2/6-1<2/3\), giving the stated count.
A homogeneous polynomial in a,b also reduces modulo M to a power of b
times a linear expression in G because \(G^2=d\). The same size check
applies whenever the reduced coefficients meet its bounds.

A sharper result for \(r^2+s^2<p\) holds before prior screening.
A zero requires \(d=-p,\ |s|=1,\ 4\mid r\) and
\(q=r^2p+1\) prime dividing M. Conversely such a q gives a zero
for exactly one of the two signs of s. Indeed \(q=1\bmod 2p\)
by the order of two. If \(r=0\) or \(s=0\) then D is a unit.
Otherwise \(m=D/q\) is \(-s^2\bmod p\) with
\(|m|<r^2+1\), so \(m=-s^2\). This forces \(d=-p\) and
\(r^2p=(q-1)s^2\), giving \(|s|=1\) by coprimality.
The order of 2 is odd, so \(q=\pm1\bmod8\). Since \(q=1\bmod 2p\),
r is even and \(r=2\bmod4\) would give \(q=5\bmod8\).
Finally \((rG)^2=1\bmod q\), giving the two orientations.

The replay checked all 107 prime exponents from 5 through 599.
The same norm and orientation held on 11 prime and 96 composite
Mersenne numbers. The linear comparisons agreed on all 20,649
eligible pairs with \(0\le r\le10,\ |s|\le15\), including 27 zero
symbols. For a separate positive control, \(p=1459,\ r=8\)
gives \(q=93377\). The symbol at \(8a+b\) is zero and that
at \(8a-b\) is positive. This shows the small zero test recovers
a trial divisor already specified by the coefficients.

## Offline replay

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_census_coords.py
~~~
