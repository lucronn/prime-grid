# Reading the four horizontal Pell counts without iterating over labels

The four [Pell histograms](grid_sphere_pellfilter.md) can be computed
by scanning the horizontal direction alone. Rational approximations
to \(\sqrt2\) skip the gaps between possible points. This reproduced
all 20 counts on five smaller spheres. At \(K=256\), 1,103,154
proposals gave the four counts **124, 108, 108, 124**.

The scan still uses \(O(K^2)\) proposals. An exact involution cancels
an unrestricted version of each row, but sends every term in the
required high horizontal range outside the allowed arc. A spacing
bound also excludes near matches after rational rescaling, even for
very large coefficients. [Replay](grid_sphere_pellswap.py)

## A scan in x alone

Use \(K=2^k,\ H=2^h,\ P=H/8,\ R=2K^2\). In the initial queries
\(k=r+b=166096420,\ h=r+3=166096396\). The four horizontal residues
are \(w_i=1+(2i+1)P\) for \(0\le i<4\). Write
\(\epsilon^t=a_t+b_t\sqrt2\), with \(\epsilon=3+2\sqrt2\).

Every primitive orbit has \(2y^2-x^2=R-z^2>0\), where z is odd,
prime to three, and signed 1 modulo four. We use \(y>0\),
\(x-y=1\bmod4\) as in the [scaled form](grid_sphere_scalefold.md).
The horizontal histogram signs x separately to give \(X=\pm x=1\bmod4\).
Replacing a reduced point by its negative conjugate reverses the
order of the unit steps and leaves this signed histogram over a
period unchanged.

For each orbit take the P consecutive steps starting with the first
one at which \(x>R\). This choice computes the same counts because
the horizontal residue has period P. The horizontal coordinate
increases strictly through the whole orbit. An equivalent condition
on a single point is
\[
             x>R,\qquad a_P x-2b_P y\le R .                  \tag{1}
\]
Here \(0<\sqrt2 y-x=(R-z^2)/(\sqrt2 y+x)<K^2/x\).
Thus there is at most one y for this x, namely
\[
          y=1+\left\lfloor x/\sqrt2\right\rfloor .
\]
For every integer \(x>R\) with \(X=w_i\bmod H\), count it exactly
when (1) holds, \(x-y=1\bmod4,\ \gcd(x,y)=1\), and
\[
       0<x^2+R-2y^2<R
\]
is a square prime to three. The root is automatically odd, with one
sign 1 modulo four. These tests give \(C_h(w_i)\) without a loop over z.

## Jumping past empty intervals

In (1), \(x<(a_P+2b_P)R\). Indeed, write x at a displacement P
from a horizontal coordinate \(u\le R\). The function
\(a_P u+2b_P\sqrt{(u^2+R-z^2)/2}\) is strictly increasing, and
at \(u=R\) the square root is below R.

For each dyadic band \(A\le x<2A\), starting at \(A=R\), take
the first \(p+q\sqrt2=\epsilon^t,\ t>0\), with \(qK\ge A\).
Then \(q<6A/K\) by the recurrence for q. Since \(p^2-2q^2=1\),
\[
  0<s=py-qx=q(\sqrt2 y-x)+(p-\sqrt2 q)y
       <qK^2/A+A/q<7K ,
\]
using \(y<2A\) and \(p-\sqrt2 q<1/(2q)\).
The union of the four rows is \(x=\pm(1+P)\bmod H/4\). For each
s and each sign, solve
\[
           p y=s\pm q(1+P)\bmod qH/4 .
\]
The inverse exists because \(p\) is odd and coprime to q.
List the nonnegative solutions below \(2A\), recover
\(x=(py-s)/q\) and apply the tests above. Each accepted x has just
one band, sign and s. There are \(O(P)\) bands and at most
\(1+8K/H\) proposed ordinates per s and sign. This gives
\(O(PK(1+K/H))=O(K^2)\) proposals here, allowing integers with
\(O(P+\log K)\) bits. The loop over the bands alone is infeasible at
the target height.

## Why completing each horizontal row loses the signal

Allow all positive representations
\[
                      z^2+2y^2=x^2+2K^2
\]
at a fixed positive odd x, imposing only \(3\nmid z\). The number
is even except at \(x=K^2/2-1\). A multiple of three for x would
force \(3\mid z\) by reducing the equation modulo three.

Otherwise the norm is divisible by three. In \(\mathbf Z[\sqrt{-2}]\)
write \(\delta=\sqrt{-2}\), \(\pi=1+\delta\) and
\(3=\pi\bar\pi\). This ring is norm Euclidean by rounding both
coordinates. A valid \(z+y\delta\) has the entire 3-power on one
side since \(3\nmid z\). Interchange \(\pi^e\) and \(\bar\pi^e\),
where \(e=v_3(x^2+2K^2)\), retaining the other factor. This is an
involution up to coordinate signs. A fixed point must have the
remaining factor equal to its conjugate up to sign, hence a rational
integer since the norm is odd. Conversely such a factor gives a
fixed point. Neither coordinate can vanish, since that would either
give an even norm or violate \(3\nmid z\).

Thus \(x^2+2K^2=3^e u^2\), which is 1 modulo eight, so e is even.
The norm is a square \(v^2\) and
\((v-x)(v+x)=2K^2\). The two even factors have gcd two, forcing
\(v-x=2,\ v+x=K^2\). At the resulting x the norm is
\((K^2/2+1)^2\) and there is exactly one fixed point up to signs.
Its signed horizontal residue is 1 whenever \(H\mid K^2/2\).

At \(x>R\) this involution sends every required point to
\(z'^2>R\), since there is only one positive y with \(0<2y^2-x^2<R\).
Equality \(z'^2=R\) is impossible. Completing the row therefore
pairs the entire desired part with excluded terms. Even at \(K=16\)
and \(x=5\) the two positive solutions \((z,y)=(5,16),(23,2)\)
lie on opposite sides. The involution also need not preserve
\(\gcd(x,y)=1\). For \(K=32,\ x=7\) the points \((7,32)\) and
\((23,28)\) have gcds with x of one and seven respectively.

## Spacing within any choice of phase

Set \(h=2d,\ M=2^{d-1},\ U=M/2\) at prize size. For a target label
\(z=1+P\bmod H/4\), membership of a horizontal position in the
union of the four rows is equivalent to \(M\mid y\). In fact the
test is \(X=z\bmod H/4\), and \(X+z=2\bmod4\). Use
\(X^2-z^2=2(y^2-K^2)\) and \(M^2=H/4\).
The [unit permutation](grid_sphere_scalefold.md#one-coordinate-as-a-filter)
therefore spaces selected positions exactly U steps apart. Each
target orbit supplies \(P/U=M=2^{83048197}\) positions.

Write \(\lambda=\log_\epsilon((x+y\sqrt2)/\sqrt{R-z^2})\).
Unit steps increment \(\lambda\) by one. At most one selected
position has \(|\lambda|<U/2\). For every other one,
\[
 |x|=\frac{\sqrt{R-z^2}}2
       (\epsilon^{|\lambda|}-\epsilon^{-|\lambda|})>2^U,\qquad
                       U=2^{83048196},
\]
since \(R-z^2\ge7\) and \(\epsilon>4\).

These points remain separate even under approximate rational
rescaling. Take positive horizontal magnitudes \(X_1,X_2\) from
any two primitive points with ordinates \(y_1,y_2>0\). For integers
\(1\le p,q\le L\), suppose
\[
             X_1>8L^3K^2,\qquad |pX_2-qX_1|\le L.
\]
Then \(X_2>X_1/(2L)\). Put \(a=pX_2-qX_1,\ b'=p y_2-q y_1\).
Each \(\sqrt2 y_i-X_i\) is positive and below \(K^2/X_i\), so
\[
 |a-\sqrt2 b'|<2L^2 K^2/X_1<1/(4L).
\]
Multiplication by \(|a+\sqrt2 b'|\le 2L+1/(4L)\) forces the integer
\(a^2-2b'^2\) to vanish. Thus both differences vanish. Primitivity
gives \(p=q\), and the two points coincide up to signs.
This applies to every high position above with \(L=2^{U/4}\).
It rules out local pairing of distinct points by these rescalings.
The existing whole-orbit count already bypasses the need to write
the high coordinates. A compressed calculation across many orbits
remains open.

## Checks

Each row below agrees with an independent histogram obtained by
starting at the reduced primitive points and iterating modulo H.
The last column applies the two signed differences to recover the
two group parities.

| \(k,h\) | Bands | Proposals | Four counts | Parities |
|---|---:|---:|---|---|
| 4, 6 | 21 | 4,280 | 2, 4, 0, 6 | 0, 1 |
| 5, 6 | 21 | 17,619 | 8, 8, 14, 14 | 1, 0 |
| 6, 8 | 82 | 67,385 | 28, 20, 20, 28 | 0, 0 |
| 7, 8 | 82 | 270,781 | 46, 54, 66, 58 | 1, 0 |
| 8, 10 | 326 | 1,103,154 | 124, 108, 108, 124 | 0, 0 |

The replay checked the involution on 3,386 positive representations
in 1,368 unrestricted rows. All four fixed points had the predicted
x. For the fourth test it also checked 71,509 nearby integer
coordinates after rational rescaling. At \(k=15,\ h=16\), two
target orbits gave 256 selected positions with two short exceptions.
The replay used 0.72 CPU seconds on one low-priority thread.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_sphere_pellswap.py
~~~
