# Dropping high bits of the strip discriminant

The [arithmetic strip count](grid_order_new_theta36_axisstrip.md) uses
one integer square test per strip to evaluate a mark on the
[23-bit grid](grid_order_new_theta36_axisrounds.md). Replacing that test
by a square congruence modulo \(2^b\) gives a fast but empty prediction
through \(b=2\log_2 M+3\). **Every strip passes**, each label has an
even number of strips, and the predicted pilot and word are both zero.

Even at **every binary precision together**, at least half the strips
pass the square congruences. Requiring a nonnegative discriminant as
well leaves at least \(2^{110730923}\) strips per label at the original
local modulus, simultaneously over all 8,371,200 slots, except with
probability below \(2^{-55147300}\). Processing every survivor is still
infeasible. This count concerns square congruences and the sign.
An integer square test can use the size of the root.

There is also a prediction bound. At a common M, give the selector all
the first \(2\log_2 M+3\) discriminant bits from the low end, plus up to
\(2^{54900000}\) adaptive exact strip reads as detailed below. Even with
731 nominations, the chance of finding a prime is **below 0.061264%**.
The sign of each unqueried discriminant is outside this last model.

[Replay, interval checks and small grids](grid_order_new_theta36_axissketch.py)

## What the binary test misses

At \(n=13\bmod24\) the mark is the parity of positive solutions of
\(x^2+12y^2=n\). Use a power of four M with \(M^3\ge8n\).
For each odd \(1\le v<M/2\), consider \(y=\pm v\bmod M\).
Take \(u=1\bmod4\) with \(u^2=n-12v^2\bmod 2M\), unique modulo M.
As in the exact strip calculation put
\[
 I=(u+M/2)^{-1}\bmod M,\qquad a=12vI\bmod M,\qquad
 c=I(n-u^2-12v^2)/(2M)\bmod M .
\]
In the last formula divide the parenthesis before reducing. Stop the
Euclidean algorithm on M and a at its first remainder \(e\le\sqrt M\),
writing \(e=da-kM\). Then \(0<|d|\le\sqrt M,\ (d,k)=1\) by the
consecutive determinant, and \(4\mid e\) since \(4\mid a\).
For the sizes here \((a,M)=4\), so e is positive. The exact solver
uses
\[
 F=\operatorname{center}_{M^2}(du+ev+Mdc),\qquad
 D=12d^2+e^2,\qquad \Delta=Dn-12F^2.
\]
It tests whether \(\Delta\) is a nonnegative square and checks the
integrality and orientation of each possible point.

Choose a lift \(x_v=1\bmod4\) with
\(x_v^2=n-12v^2\bmod 8M^2\). Such a lift exists since the right side
is 1 modulo 8. Substitution of \(x_v=u+MX\) gives
\((u+M/2)X=(n-u^2-12v^2)/(2M)\bmod M\) using \(X^2=X\bmod2\).
Hence \(F=dx_v+ev\bmod M^2\). Changing F by a multiple of \(M^2\)
leaves \(12F^2\bmod8M^2\) fixed. The norm identity gives
\[
 \Delta\equiv(e x_v-12dv)^2\pmod{8M^2},\qquad
 G=\Delta/M^2\equiv ((eu-12dv)/M)^2\pmod8 .
\]
Indeed \(e(u+M/2)=12dv\bmod M\), and replacing \(x_v\) by u changes
the quotient by a multiple of four. Thus G is integral and the entire
low part of \(\Delta\) through \(2\log_2 M+3\) bits is determined by
\(n\bmod 2M\). An exact implementation could test the smaller G
before recovering a root of \(\Delta\).

Pair v with \(v+M/4\) for odd \(v<M/4\). They have the same u, a,
d and e. The quotient in the square changes by \(-3d\). If d is
odd, one quotient is odd. If d is even, k is odd and substituting
\(e=da-kM\) shows both quotients odd, since \(4\mid e\).
At least \(M/8\) strips therefore satisfy \(G=1\bmod8\), which
guarantees a square residue modulo every power of two.

## Retaining the sign

Fix a slot j, an eligible q and a legal B. Before the row screen,
\(A\) is uniform in \([K,2K)\), \(K>2^{221243920}\), and
\(n=1+S/2+S(A+jB)\), \(S=4\cdot9699690q\). All labels lie between
\(2^N\) and \(2^{N+27}\) at \(N=332192810\).
First use a fixed \(M=2^m\), m even between 110,730,938
and 110,730,948 inclusive. Fix A modulo M. The quantities u, a, d, e
and the low residue of G are fixed for each v.

At least \(M/16\) strips have both G odd and \(D\ge M/64\).
To see this, each a occurs at most twice. Equal a fixes \(v/u\bmod M/4\).
The identity \(u^2(1+12(v/u)^2)=n\bmod2M\) then fixes \(u^2\bmod2M\)
since the ratios are odd. This fixes u modulo M and v modulo \(M/4\).
For \(H=\sqrt M/8\), count strips with \(|d|,e\le H\). For each of at
most 2H choices of d, let \(g=(d,M)\). At most \(H/g\) positive e
are possible, with at most g solutions a each. Counting both copies
gives at most \(4H^2=M/16\). Remove them from the odd-G set.

Call the remaining set V. Write \(A=A_0+Mz\), with z uniform on J
consecutive integers, \(J\ge2^{221243920-m}\). The intercept obeys
\[
 F_v(z)/M^2=F_v(0)/M^2+\beta_v z/M\pmod1,\qquad
 \beta_v=(S/2)d I\bmod M .
\]
Use \(e_1(t)=\exp(2\pi i t)\). For \(1\le |h|\le2^{46}\) consider
\(T_h(z)=|V|^{-1}\sum_{v\in V} e_1(h F_v(z)/M^2)\).

A frequency \(h\beta_v\bmod M\) has multiplicity at most
\(2^{77}\sqrt M\). For fixed d it fixes I up to at most
\(\gcd((S/2)hd,M)\le4|h|\gcd(d,M)\) possibilities. Each I fixes u.
Each u allows at most four v because \(v^2\bmod M/2\) is fixed
and v odd. Sum over both signs of d using
\(\sum_{d=1}^{\sqrt M}(d,M)\le\sqrt M(1+m/2)<2^{26}\sqrt M\).
Grouping equal frequencies and applying Parseval over a complete
period, then bounding the run by complete periods, gives
\[
 E_z |T_h|^2\le(1+M/J)\frac{2^{77}\sqrt M}{|V|}
 \le 2^{1+2m-221243920+81-m/2}\le 2^{-55147416}.
\]

Take the triangular window \(f(t)=(1-\|t\|/\delta)_+\) with
\(\|t\|\) distance to the nearest integer. Its Fourier coefficients
\(\delta(\sin(\pi h\delta)/(\pi h\delta))^2\) are nonnegative, sum to
one and have constant term \(\delta\). Use \(\delta=2^{-22}\) for
the common upper modulus \(m=110730948\). For the least allowed
modulus at each n use \(\delta=2^{-10}\). On that local range
\(n>M^3/512\), and on the common range \(n> M^3/2^{34}\).
In either case \(|F|<\delta M^2\) implies \(12F^2<Dn\).

The total Fourier tail beyond \(2^{46}\) is at most
\(2/(\pi^2\delta 2^{46})<\delta/4\).
Weighted Cauchy–Schwarz bounds the second moment of the retained
nonconstant sum by \(2^{-55147416}\). Except with probability
\(16\cdot2^{-55147416}/\delta^2\), its magnitude is below
\(\delta/4\). Then at least \(\delta |V|/2\) strips pass the sign
and every binary condition. The calculation is on the original
unrestricted start interval for each fixed M. For the local choice
take a union over the six possible m before selecting one.
Conditioning on the row screen costs a factor below six. Summing
over fewer than \(2^{23}\) slots gives the stated simultaneous
bound. The common modulus leaves at least \(2^{110730921}\) strips.

## Paying for a few exact probes

Keep the common upper M and reveal q, B, all \(A_i\bmod M\) and
independent coins. This includes every low discriminant residue
described above. Per row the remaining progression has at least
\(2^{110512972}\) positions before screening. The extra wheel L has
96,805,547 bits and is odd. Complete periods leave more than 0.18216
of this progression accepted, by the
[screen bounds](grid_order_new_theta36_axisrounds.md#bounds-for-the-screened-rows).
Conditional on these observations, rows remain independent.

An exact probe chooses a v and may return **all** its positive points
across every slot. On the path with no such points and failed
nominations, all queried indices are fixed. For any specified slot
and v, the two y classes supply fewer than \(2^{166096419-m+2}\)
choices below the square-root limit. For each y the observations
fix \(x^2\bmod qM\), with at most \(2^{216699}\) roots since x is
odd and q is a product of 216,697 distinct odd primes. The modulus
exceeds the coordinate range, so every root gives at most one x.
Each pair fixes A. Summing over all slots and \(2^{54900000}\)
probes costs less than \(2^{-30000}\) probability.

For a fixed nomination use [Brun–Titchmarsh](https://doi.org/10.1112/S0025579300004708)
on the progression of step SM before screening. Divide by the
screen fraction to obtain
\[
 p=\frac{2(9699690/\varphi(9699690))(1+2^{-492})}
 {0.18216\cdot110512972\log2}<8.381\cdot10^{-7}.
\]
Thus g nominations give at most \(gp+2^{-30000}\).
Conditional on draws where the exact word certifies a prime,
a predictor using these observations is within three wrong bits
less than **0.322%** of the time. Decode all 2,048 nearby words
and divide the list bound by the exact lower probability 0.5331743.

## Reduced replay

Use \(q=503,\ S=24q,\ K=87,\ B=180,\ L=5\), 70 accepted starts,
six columns and common M = 1,024. On 420 labels there were 107,520
strips, 72,240 with G odd. The sign left 7,478. Adding the binary
square condition at every precision left 5,550, versus 452 actual
positive points. Ordinary y enumeration verified those points.
A separate period replay at M = 256 checked the intercept shifts,
the double slope multiplicity and four Parseval identities.

For each sign-based approximation count one mark contribution per
passing strip, before the exact root and orientation checks. The
four- and eight-bit tests use G. The sampled approximation counts
actual points on the first 1/64 of strips. Each test recomputes
both pilot and selected word. The table shows whole 23-bit agreements
and base-two order certificates checked independently by FLINT.

| Approximation | Agreements in 4,900 two-row draws | Certified | Agreements in 32,768 eight-row draws | Certified |
|---|---:|---:|---:|---:|
| Binary through three normalized bits | 512 | 0 | 46 | 0 |
| Sign alone | 57 | 212 | 1 | 0 |
| Sign and four bits | 0 | 0 | 0 | 0 |
| Sign and eight bits | 0 | 318 | 0 | 0 |
| Sign and every binary precision | 0 | 200 | 0 | 0 |
| First 1/64 exact | 496 | 0 | 35 | 0 |
| Complete | 4,900 | 2,346 | 32,768 | 733 |

The first test exhausts ordered pairs. The second samples with
replacement. Wrong words sometimes selected different primes in the
dense two-row test. No approximation reproduced a word on an exact
success. The finite hit rates concern these small grids only.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_order_new_theta36_axissketch.py
~~~
