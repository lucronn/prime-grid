# Exact factor checks on a grid of binary shifts

A 1,024-term common-factor check at exponent 4,000,009 took 1.985 ms of
CPU time, down from 287.113 ms with the full integers. The first run
gave 1.613 and 234.753 ms. The two ratios were 145× and 146× after
rounding. The benchmark measures one GCD. A GCD of one leaves the
primality question open.

At the actual exponent, eight eligible inputs took 106.581 ms combined
on one 4,096-term check. All eight gave one. A second check with
three terms also gave one on those inputs. Both independent algorithms
recovered 24 known factors when given specially constructed inputs.
There are **zero new exclusions**.

[Grid code and full replay](principal_grid.py) · [Independent trinomial method](principal_trinomial.py) · [Original correspondence with divisors](principal_onenorm.md)

## The calculation

Use \(n=1+k2^m\) with \(m=332192807,\ k=2+3t,\ 0\le t<2^{26}\).
On the eligible list \(k2^m\) is not a proper power. For a power
of two \(r\) choose arbitrary integers \(c_j\) and compute
\[
 P=\sum_{j=0}^{r-1} c_j 2^{\lfloor mj/r\rfloor},\qquad
 g=\gcd(n,P).
\]
Shifting the whole row by any common number of binary positions
preserves the answer. Factor \(m=ar+v\) with \(0\le v<r\).
Use \(z^r=-1/(k2^v)\) and the basis
\(U_j=2^{\lfloor vj/r\rfloor}z^j\). Substitution of \(z=2^a\) is
valid modulo n. Write \(s=i+j\), \(q=\lfloor s/r\rfloor\) and
\(\epsilon=\lfloor vs/r\rfloor-\lfloor vi/r\rfloor-\lfloor vj/r\rfloor\).
Then
\[
 U_i U_j=2^{-\epsilon}(-1/k)^q U_{s-qr},\qquad \epsilon,q\in\{0,1\}.
\]
Multiply \(\sum c_j U_j\) by \(\sum(-1)^j c_j U_j\) and by \(2k\).
Only even indices remain. Their basis elements are exactly the new
ones at size \(r/2\), since the new generator is
\(z^2/2^{\lfloor 2v/r\rfloor}\). Each fold preserves divisibility by g.

One ordinary polynomial product suffices at each level. Put coefficient
j at index \(I(j)=2j+\lfloor vj/r\rfloor\). All contributions for s
are at \(I(s)\) or \(I(s)-1\), according to the carry. These pairs of
positions for distinct s are disjoint. Combine twice the first slot
and once the second, then multiply by k for \(s<r\) or by \(-1\)
for \(s\ge r\). A row of absolute sum C produces a new row with
absolute sum at most \(2k C^2\).

The final scalar R, up to sign, satisfies
\[
 |R|=(2k)^{r-1}\left|\prod_{z^r=-1/(k2^v)}
    \sum_j c_j 2^{\lfloor vj/r\rfloor}z^j\right|
 \le (2k)^{r-1} C^r.
\]
For a nonzero row on the eligible list it is nonzero. For \(r>1\)
the reciprocal binomial \(X^r+k2^v\) is irreducible by the binomial
irreducibility criterion. Indeed \(k2^v\) is nonsquare since \(m-v\)
is even, also excluding the exceptional \(4b^4\) case. The row
polynomial has smaller degree. The implementation falls back to
direct GCD on a vanishing norm outside this setting, for instance
\(n=65,\ r=4,\ c=(1,2,2,0)\), where the answer is 13.

Compute \(h=\gcd(|R|,1+k(2^m\bmod |R|))\), then
\(g=\gcd(h,P\bmod h)\). This last evaluation removes contributions
from other roots. It mattered in 493 of 2,400 grid controls.
The row lengths halve as the coefficient bit bounds roughly double,
so fast polynomial multiplication gives quasi-linear work in
\(r\log(2kC)\) up to logarithmic factors for forming R. Final powering
and the evaluation modulo h are separate costs. For 4,096 coefficients
of absolute value below \(2^{64}\), \(\log_2 g<430051\).
For the fixed sign row the observed R had 39,439 to 127,517 bits.

## Three arbitrary shifts

For \(P=A+B2^e+C2^f\) with \(ABC\ne0\), reduce the lattice with rows
\((L,0,e),(0,L,f),(0,0,m)\), using the bit length of
\(k(|A|+|B|+|C|)\) for L. The first two rows give integer relations
\((a,b,c)\) with \(\delta=ae+bf+cm\). At \(X=2^e,Y=2^f\) modulo g,
\[
 (-1)^c X^a Y^b k^{-c}=2^\delta,\qquad A+BX+CY=0.
\]
Clear negative powers, then replace \(Y\) by \((-A-BX)/C\) and
multiply through by \(C^{|b|}\). This works even if C shares a factor
with g. Each resulting polynomial vanishes modulo g at the same X.
The integer resultant of the two polynomials is therefore divisible
by g by the Sylvester adjugate identity. Use the same two GCDs as
above, or the direct calculation if the resultant vanishes or the
pair is degenerate. Any two rows with these identities work for
correctness. Reduction makes the degrees and coefficients smaller.

The independent three-term code matched 2,400 direct checks, including
218 nonunit results, five involving a repeated small prime and
738 where the last GCD removed an extra factor. On the grid side
there were 343 nonunit results, 27 involving a repeated small prime.
A separate Sylvester resultant reproduced 264 grid norms including
their scaling factors.

| Exponent m | Grid length | Grid ms | Direct grid ms | Trinomial ms | Direct trinomial ms |
|---:|---:|---:|---:|---:|---:|
| 100,003 | 128 | 0.144 | 1.236 | 0.203 | 0.529 |
| 1,000,003 | 512 | 0.757 | 37.997 | 6.890 | 13.370 |
| 4,000,009 | 1,024 | 1.985 | 287.113 | 12.917 | 87.483 |

Times are medians of three CPU measurements with \(k=29\).
The grid and trinomial columns use different probes. The two
algorithms were compared on identical three-term probes at full m
using \(e=\lfloor59m/256\rfloor,\ f=\lfloor203m/256\rfloor\),
\(B=-1,\ C=1\). For the first and last four eligible positions use
\(A=1\). For each known factor p choose \(A\equiv2^e-2^f\bmod p\)
in \([1,p]\). Each method returned p exactly. The largest integers
used as GCD covers on these 32 checks had 15,915 and 15,606 bits,
respectively. Direct full-width timings were omitted to conserve CPU.

## What this says about reaching another norm point

Write \(M=2k,\ B=2^{166096403}\) and
\(F(x,y)=ax^2+2t'xy+by^2\) for a reduced form of determinant M.
Put \(X=ax+t'y\). On the eligible list both diagonals are units
modulo n because they are at most M. For \(F(x,y)=n\), the
[divisor label](principal_onenorm.md) is \(d=\gcd(n,X-MBy)\).
The other sign has GCD \(n/d\). In fact
\[
 (X-MBy)(X+MBy)=n(a-My^2).
\]
At a prime of n dividing both factors, y vanishes modulo that prime,
so the valuation of the product equals the valuation of n. At any
other prime of n just one factor supplies the full valuation.

With \(u^2=-M\), the real part of \((X+uy)/(1+uB)\) is
\((X+MBy)/n\), with reduced denominator **exactly d**. The other
endpoint gives \(n/d\). Thus a denominator supplied as a nonzero
4,096-term grid row of 64-bit chunks cannot reach a point with both
divisors above \(2^{430051}\) from either endpoint. The GCD can be
checked before evaluating the numerators. Small controls verified
3,612 pairs of denominators, including 332 noncoprime pairs.

### A common factor of n in a formula

A different calculation handles polynomial descriptions even if the
denominator evaluates to a multiple of n. Suppose
\(z=(x,y)=(P(B),S(B))/Q(B)\) is integral with \(F(z)=n\).
Let all three polynomials have integer coefficients of absolute value
at most \(H=2^{83048185}\). There is no degree bound. Here \(9MH^2<B\).

Set \(l=\deg Q,\ q=Q_l,\ f=(P_{l+1},S_{l+1})\). With
\(\|z\|=\sqrt{F(z)}\) we have
\(\|z\|_2/\sqrt 2\le\|z\|\le\sqrt{3M}\|z\|_\infty\).
Since \(|x|,|y|<2\sqrt M B\), leading-term domination gives
\(\deg P,\deg S\le l+1\). For the integer vector \(D=qz-Bf\),
subtract the leading terms of the polynomials and divide by \(B^l\)
to obtain
\[
 \|D\|\le H(B\sqrt{3M}+\sqrt n)/(B-1)<3\sqrt M H.
\]
In \(B^2(F(f)-Mq^2)+2B\langle f,D\rangle+F(D)-q^2=0\), reduction
modulo B first forces \(F(D)=q^2\). Then
\(2|\langle f,D\rangle|\le2\sqrt{3M}H^2<B\), so the middle term
vanishes and \(F(f)=Mq^2\). The coefficients of
\(q(P,S)-(D+Tf)Q\) have absolute value at most
\((2+\sqrt2)H^2<B\). Its value at B vanishes, hence it vanishes
identically by reducing repeatedly modulo B.

Write the resulting affine vector in lowest terms as
\(((r,v)+T(s,w))/h\), with h positive. Integrality at B implies
\(\gcd(h,s,w)=1\). The two column norms and orthogonality give
\(rw-sv=\epsilon h^2\) with \(\epsilon=\pm1\). Multiplying the
columns by the form matrix gives \(\epsilon(w,-s)\) and
\(\epsilon M(-v,r)\), respectively. Hence
\[
 X+\epsilon MBy=\epsilon w n/h,\qquad
 t'x+by-\epsilon MBx=-\epsilon s n/h.
\]
It follows that \(h\mid n\). At a prime of h neither slope numerator
can vanish, since \(F(s,w)=Mh^2\) and both diagonals are units.
The two signed GCDs now show that \(h=d\) or \(h=n/d\).
In particular \(|q|/\gcd(q,P_{l+1})\) gives the factor directly,
as does the same expression with S. On the 24 known controls both
expressions still worked after multiplying all three polynomials by
\((1+MT^2)(2-T+7T^2-5T^3)^{19}\). This result concerns bounded
coefficients in B. More general ways to construct dense points
remain open.

## How much selection gain could the checks offer?

Under the [shared trial-prime model](proth_eta_artin.md), give the
selector all prime factors from every permitted nonzero probe for
free. Assume each extra trial prime p independently eliminates a
label with probability at most \(1/(p-1)\), with prime odds scaled
by the inverse survival probability. The modeled log gain is at most
\(\sum_p 1/(p-2)\). This assumption concerns screening by fixed
prime divisibility alone and can fail for the specific sequence.

For D description bits there are at most \(2^D\) distinct probes,
each of fewer than \(2^{29}\) bits here. Even their union has fewer
than \(2^{D+29}\) prime factors. Above \(2^b,\ b=D+39\), their
contribution to the sum is below \(1/1023\). From \(2^{34}\) to
\(2^b\) the [elementary harmonic bound](proth_divisor_group.md)
yields the following ceiling on the modeled gain
\[
 \frac b{34}\exp\left(\frac4{34\log 2}
                   +\frac2{2^{34}-1}+\frac1{1023}\right).
\]

| Entire family given free | D | Modeled gain below |
|---|---:|---:|
| Three signed chunks below \(2^{64}\), two arbitrary shifts through m | 253 | 10.19× |
| All 4,096-term sign rows | 4,096 | 144.26× |
| All 4,096-term signed rows with magnitudes below \(2^{64}\) | 266,240 | 9,290× |

The fixed list still has 4,798,529 eligible positions through the
complete factor cutoff 17,188,351,453. With the
[earlier planning assumptions](proth_eta_band34.md), the direct
Proth estimate is 3,802,298 attempts for 50% discovery, about
272,006 T4 GPU-years at 2,256,001 seconds per test and 365 days
per year. The separate Mersenne baseline is about 110,663 T4
GPU-years. No measured gain in end-to-end time follows from
the faster GCDs. The next useful target would be an aggregate
test on the remaining candidates with a signal beyond the factors
exposed by these probes.

Both scripts ran offline at low priority on one CPU thread. The
last grid replay used 3.05 CPU seconds with peak resident memory
under 135 MB, including the mask reconstruction. The trinomial
replay used 0.49 CPU seconds. Development runs were additional.
No Colab or GPU time was used for these checks.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B principal_trinomial.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B principal_grid.py
~~~
