# How much can Lambert's continued fraction skip?

On the [ternary grid](grid_parallel_pellternary.md), recovering either
full rounded integer by truncating the same continued fraction for both
Bernoulli terms needs about **99.999999772%** of the depth for exact
coefficients. The lower bound exceeds \(2^{438557961}\) levels. The
required residues can agree much earlier. In a 144-depth control,
the first-position residue matched at depth 3 and failed at depth 4.
The [replay](grid_parallel_pelllambert.py) checks both signed roundings
and the target inequalities.

## Signed normalization

Set \(s=332192932,\ t=2^{26}-1,\ R=2^s,\ L=R/4,\ n=A=R3^t\).
For prime positions H in \(N_j=1+R3^j,\ 1\le j\le t\), write
\(C=|H|\) and \(S_1=\sum_{j\in H}1/N_j\). The grid identities give
\[
 \Delta=B_{n/2}-B_n=J+S_1,\quad
 Z=\operatorname{round}(\Delta/L)=(J+C)/L,\quad
 Y=\operatorname{round}(n\Delta)=nJ+\sum_{j\in H}3^{t-j}
\]
for integral J. Here Y denotes the integer before reducing the bitmap.
Use \(\operatorname{round}(x)=\lfloor x+1/2\rfloor\). Its two inputs
are below or equal to their rounded values by
\[
 \eta=Z-\Delta/L=(C-S_1)/L<1/8,\qquad
 \nu=Y-n\Delta=\sum_{j\in H}3^{t-j}/N_j<1/8.
\]
The bounds use \(C\le t\) and \(\nu<(3^t/R)\sum_{j\ge1}3^{-2j}\).

For an approximation \(\Delta_r=\Delta-D_r\) with \(D_r\ge0\), let
\(Z_r,Y_r\) use the same roundings. Their exact integer losses are
\[
 Z-Z_r=\lceil\eta+D_r/L-1/2\rceil,\qquad
 Y-Y_r=\lceil\nu+nD_r-1/2\rceil .
\]
For either gap \(g=\eta+D_r/L\) or \(g=\nu+nD_r\), the full answer
matches iff \(g\le1/2\). The residue modulo \(3^t\) matches iff
\[
         a3^t-1/2 < g \le a3^t+1/2
         \quad\text{for some integer }a\ge0 .
\]
The first position only uses \(\min(v_3(Z),t)\), an even weaker
condition. The depth bound below concerns exact integer rounding.
It gives no lower bound for a method computing residues directly.

## Lambert convergents and positive coefficients

The Bernoulli generating function gives
\[
 f(z)=1-\sqrt z\cot\sqrt z
   =\sum_{m\ge1}\frac{2^{2m}|B_{2m}|}{(2m)!}z^m
   =\frac{z}{3-\dfrac{z}{5-\dfrac{z}{7-\cdots}}}.
\]
For the last equality put
\(h_j=\sum_{k\ge0}(-z)^k/((2k)!!(2j+2k-1)!!)\), with
\((-1)!!=0!!=1\). Then \(h_0=\cos\sqrt z,\ h_1=\sin(\sqrt z)/\sqrt z\)
and comparing coefficients gives \(h_j=(2j+1)h_{j+1}-zh_{j+2}\).
Iterate the ratios starting at \(f=zh_2/h_1\).

Stop at the denominator \(2r+1\) to get \(f_r\). Normalizing the
denominators gives prefactor \(z/3\) and successive numerators
\(\lambda_j z\), where \(\lambda_j=1/((2j+1)(2j+3))\).
Thus \(3[z^m]f_r\) counts weighted walks of length \(2m-2\) starting
and ending at zero, with unit up and down steps, heights in
\([0,r-1]\), and weight \(\lambda_j\) per ascent to j. Indeed, at
height i a walk is a sequence of excursions, each consisting of the
step up, a walk based at \(i+1\), then the step down. Summing this
geometric series reproduces the continued fraction. Removing the
height limit gives f.

The first missing coefficient has degree \(r+1\). The usual numerator
and denominator recurrences \(P_r=(2r+1)P_{r-1}-zP_{r-2}\) give
degrees at most \(\lceil r/2\rceil,\lfloor r/2\rfloor\) respectively,
so these are Padé approximants. To estimate \(B_{2m}\) use
\((-1)^{m+1}(2m)![z^m]f_r/2^{2m}\). Write \(E_{2m}(r)\) for the
absolute error, zero at \(r\ge m\).

## Two-sided error and cancellation

For \(1\le r<n/2\), put \(q=n/2-1-r\). Then
\[
 U=\frac{n!}{2^n15^q(2r+1)!!(2r+3)!!},\qquad
             U\le E_n(r)\le\binom{n-2}{q}U .
\]
An omitted walk climbs to r. Its weight is at most
\((\prod_{j=1}^r\lambda_j)\lambda_1^q\), achieved by climbing straight
up and down, then taking q single-step excursions. This gives U after
normalization. Reflect a walk's suffix about height r at its first
visit there. This injects the omitted walks into unrestricted walks
ending at \(2r\) with exactly q down steps.

Both Bernoulli numbers are negative since \(8\mid n\). Consequently
\(D_r=E_n(r)-E_{n/2}(r)\). Each omitted walk for the smaller index can
be extended by \(n/4\) single-step excursions, so
\[
 E_n(r)\ \ge\ \frac{n!}{(n/2)!\,60^{n/4}} E_{n/2}(r).
\]
The factor exceeds two since it is at least
\(((n/2)^2/60)^{n/4}\). This proves \(E_n/2\le D_r\le E_n\), even
at depths where both coefficients are inexact.

## Full-size bounds

Use binary logarithms. The replay checks \(h<\log n<h+1\) with
\(h=438557963\) by interval arithmetic. Let \(b=2r+2=n-2q\).
Since \((b-1)!!\le b!!\le(b+1)!!\), the ratio
\((b-1)!!(b+1)!!/b!\) lies between 1 and \(b+1\).

* At \(q_0=\lceil n/877115919\rceil\) we have \(b>n/2\). Hence
  \(\log U>q_0(2(h-1)-4)-n-\log(n+1)\ge q_0-\log(n+1)\).
  For all \(q\ge q_0\) the omitted positive weight can only increase.
  Then \(D_r\ge E_n/2\) makes both normalized gaps exceed one half.
* For \(1\le q\le n/d,\ d=877115958\), use
  \(\binom{n-2}q\le(en/q)^q\), monotonicity of \(q\log(en/q)\),
  and \(\log(ed)<32\). These give
  \[
   \log E_n\le -n+q(2(h+1)-3)+q\log(en/q)
                <-n+(n/d)(d-1)=-n/d .
  \]
  At \(q=0\) the upper bound \(E_n\le2^{-n}\) suffices. Both gaps
  are then below one half since \(n/d>2^{40}\) and
  \(\max(s,\log(n+1))<2^{30}\).

Converting these bounds by \(r=n/2-1-q\) gives the quoted fraction of
full depth. This measures the order of this rational approximation.
The time to obtain the required modular answers remains open.

## Reduced replay

At \(s=5,t=2,n=288\) only \(N_1=97\) is prime. Both residues modulo
nine equal 3, with \(\eta=12/97,\ \nu=3/97\). The replay used
exact rational Taylor coefficients for all 144 depths. It checked
512 coefficients independently by summing path weights, and verified
the bounds and the signed rounding inequalities at every depth.

| Quantity | Matching depths | First exact integer depth |
|---|---:|---:|
| Z | 24 | 121 |
| Z modulo 9 | 39 | |
| First position from Z | 51 | |
| Y | 23 | 122 |
| Y modulo 9 | 35 | |

At depth 120 the residues were 3 and 6, respectively, while both
integers were wrong. At depth 121 the first integer was exact and the
second residue was 4. Both integers were exact from depth 122 onward.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelllambert.py
~~~
