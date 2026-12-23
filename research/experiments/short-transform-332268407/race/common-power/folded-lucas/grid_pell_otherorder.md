# A prime certificate from the opposite elliptic twist

The [Pell grid](grid_pell_six.md) admits a certificate with **47,456,117
x-coordinate doublings**. A verifier takes a supplied point, a root and
a scale and checks them using 237,280,585 modular products plus setup.
The point alone proves primality. Producing it still requires two long
elliptic scalar multiplications in the method below.

On 512 reduced labels this certified all ten primes and accepted none
of the 502 composites. Producing and checking witnesses took 14.5 to
18.8 times as much CPU as the direct Euler test. [Replay](grid_pell_otherorder.py)

## The other sign of the trace

Write
\[
 b=2^su,\quad A=22b^2,\quad N=2A^3-2A+1,\quad
 \delta^2=-11,\quad \pi=2A-1+2b(A-1)\delta ,
\]
with s a positive multiple of four and u positive, \(u=1\bmod10\).
In \(\mathcal O=\mathbf Z[(1+\delta)/2]\) the norm of \(\pi\) is N.
The [earlier CM test](grid_pell_ladder.md) used \(\pi-1\).
The opposite sign gives
\[
 \operatorname{Norm}(\pi+1)=N+1+\operatorname{Tr}\pi
 =2A(A^2+1),\qquad
 \pi+1=2b\delta(A-1-2b\delta).
\]
The first expression has exact two-part \(2^{2s+2}\), even though
\(N+1\) has just one factor of two. The second gives two independent
directions of two-power torsion at a prime, because 2 is inert in
\(\mathcal O\).

Choose \(k\ge0,\ g=s+1-k,\ F=2^g,\ d=2^ku\delta,\ t=|d|\) with
\(F>64t^6\). This is a check with small integers, since
\(t^6=2^{6k}11^3u^6\). On the full original grid \(s=55365436\)
and \(u\le1335544311\), take \(k=7909319,\ g=47456118\).

## Why a single point suffices

Use \(E:y^2=f(x)=x^3+ax+c,\ a=-237600,\ c=45738000\).
**N is prime exactly when a point of order F on E has x-coordinate
defined modulo N**, interpreted on a composite as a point of exact
order F after reduction at every prime divisor. The ordinate can be
in a quadratic extension. The explicit checker below verifies the
condition without knowing any prime divisors.

Each prime \(q\mid N\) is at least 47 by the six-root screen. Take
\(\delta=22b(2A-1)(A+1)\bmod q\). Then \(\delta^2=-11\)
and \(\pi=0\bmod q\) by substitution. This selects a prime ideal
above q dividing \((\pi)\). The ring \(\mathcal O\) has class number
one by Minkowski's bound and inertness of two, so this ideal has a
generator \(\gamma\) of norm q.

The [explicit CM map](grid_pell_ladder.md#checking-the-endomorphism-and-its-sign)
reduces at q. The endomorphism \([\gamma]\) has zero differential
and degree q, so equals Frobenius up to an automorphism of E. Only
the signs occur, since \(j=-32768\) differs from 0 and 1728 at q.
On a point with rational x-coordinate Frobenius acts as one of the
two signs. Consequently \(\gamma\equiv\pm1\bmod F\) if the point
has order F. Indeed any element of \(\mathcal O\) coprime to two acts
invertibly on \(E[F]\), by multiplication by its conjugate and
inversion of its odd norm. Inertness permits removing just the exact
power of two from \(\gamma\mp1\). The exclusion below forces \(q=N\).

Conversely at a prime, \(\pi\) itself gives Frobenius up to sign and
\(\pi\equiv-1\bmod F\). Thus every point in \(E[F]\) has rational
x-coordinate.

### Excluding a proper oriented factor

We have
\[
 -\pi=1+Fd+F^2d^2+F^3d^3/2 .
\]
If a proper factor is one or minus one modulo F, adjust the signs of
both factors to write
\[
 -\pi=(1+Fx)(1+Fy),\qquad x+y=d+Fv,\qquad
 xy=d^2+Fd^3/2-v
\]
with \(x,y,v\in\mathcal O,\ 1\le|x|\le|y|\).

For \(v=0\), \((x-y)^2=d^2(-3-2Fd)\). The norm of the last factor
would be a square \(z^2=9+4F^2t^2\), with \(3<z<2F^2-3\). Yet
\((z-3)(z+3)\) is divisible by \(4F^2\) and one factor has exact
two-part two. The other must be divisible by \(2F^2\), a contradiction.

For \(v\ne0\), \(|y|\ge F|v|/4\), whence
\[
 1\le |x|\le(4t^2/F+2t^3)/|v|+4/F .
\]
Thus \(|x|,|v|<3t^3\). Substitution gives
\[
 F(2xv-d^3)=2(x^2-xd+d^2-v).
\]
The right side has magnitude below F. A nonzero algebraic integer of
this imaginary quadratic field has magnitude at least one, so both
sides vanish. Then \(w=x/d\) satisfies
\(2w^3-2w^2+2w-1=0\). This cubic has no rational root and therefore
no root in the quadratic field either.

## Checking the point

Supply \((r,h,X)\) with \(f(r)=0,\ h^2=3r^2+a,\ \gcd(h,N)=1\).
Use normalized abscissa \(X=(x-r)/h\), so the cubic becomes a
constant times \(X(X^2+(3r/h)X+1)\). With
\(C=(3r+2h)/(4h)\), start at \((X,Z)=(X,1)\) and repeat
\[
 U=(X+Z)^2,\quad V=(X-Z)^2,\quad D=U-V,\quad
 (X,Z)\leftarrow(UV,\ D(V+CD))
\]
exactly \(g-1\) times. Accept if \(X=0\bmod N,\ \gcd(Z,N)=1\).
The Montgomery doubling law gives the nonzero order-two point
\((r,0)\) at every divisor. Conversely for any point W of order F
take \(r=x([F/2]W)\) and \(h=x([F/4]W)-r\). The ordinary duplication
formula shifted by r implies \(h^2=f'(r)\). This supplies the scale
from a penultimate coordinate.

## Producing the witness

At a prime the sign on E is Frobenius \(=[\pi]\), as in the
[CM sign check](grid_pell_ladder.md#checking-the-endomorphism-and-its-sign).
Take \(r_0=30(4+12A-6A^2)\), a root of f. Seek x with Jacobi
symbols \((f(x)/N)=-1,\ ((x-r_0)/N)=1\). The replay tries
\(0\le x<64\), treating an exhausted search as unresolved. At a prime
there are at least \((N-5-2\sqrt N)/4\) choices across the field.
Expand the two character indicators off the three roots of f. The
cubic sum has magnitude at most \(2\sqrt N\) by Hasse, the linear
sum changes from zero by at most two, and the product sum reduces to
the quadratic with the other two roots, whose complete sum is minus
one, with one term removed.

Put \(P=(x,\sqrt{f(x)})\). It belongs to the anti-fixed subgroup
\(\ker[\pi+1]\). It is outside twice that subgroup. Indeed on the
rational twist by \(D=f(x)\) it has abscissa \(Dx\), and the
difference \(D(x-r_0)\) from a two-torsion root is nonsquare. For
every double the corresponding difference is square by the shifted
duplication formula. The two-primary subgroup equals
\(E[2^{s+1}]\) by the norm and divisibility above. P therefore has
two-primary order exactly \(2^{s+1}\).

Use the degree-three map for \((1+\delta)/2\) to obtain \(Q=[\delta]P\).
Then compute
\[
 W_0=[u]\big([22b](P+[b]Q)-Q\big)=[(\pi+1)/2^{s+1}]P,\qquad
 W=[2^k]W_0.
\]
The bracketed endomorphism defining \(W_0\) has odd norm and kills
the odd part of the point. Hence W has order F. The replay generates
the additional scale and root by continuing from W.

## Reduced comparison

Each row uses \(u=1+10i,\ 0\le i<256\). All labels had a seed in the
64 trials. FLINT independently established primality of the positives
and rejected the rest. Ordinary affine doubling with Python integers
rechecked each accepted certificate. Changing the expected order by
a factor of two or using normalized abscissa zero failed each time.

| s | g | Prime labels | Produce and verify, ms | Euler, ms |
|---:|---:|---:|---:|---:|
| 100 | 99 | 7 | 333.709 | 17.727 |
| 128 | 123 | 3 | 490.405 | 33.850 |

These single-thread CPU measurements use affine point operations in
Python with FLINT integers and modular powering inside FLINT. The
verifier uses two squares and three multiplications per doubling.
The [supplied scalar witness](grid_pell_jump.md) needs only
88,132,873 squarings. Even granting a free scale, the displayed
producer has two b-length walks before the final dyadic chain.
This approach gives a different proof and no measured discovery gain.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_pell_otherorder.py
~~~
