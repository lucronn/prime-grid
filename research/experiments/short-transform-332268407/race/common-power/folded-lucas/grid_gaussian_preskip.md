# Shorter exact elliptic tests for the Gaussian bitmap

The individual certificate can replace 69,205,950 doublings from
the rotation norms by **34,602,975** using the signed rotations
themselves. Including the wheel and final test, the leading count
drops from 1.626 billion modular squares and products to 1.072 billion
per label compared with applying the common ladder at that label.
The reduced tests agreed on 154 inputs. The larger prime found in
these controls has 2,175 bits. The full grid still needs a faster
way to obtain a hit.
[Replay](grid_gaussian_preskip.py) · [Family and common test](grid_gaussian_bitmap.md)

## Using the chosen orientation

Use the bitmap notation \(L=FW,\ F=2^s,\ \alpha=a+ib\),
\(\pi=1+L\alpha,\ N=|\pi|^2\). The curve is
\(E:y^2=x^3-225x,\ P=(60,450),\ T=(0,0)\).
When \(Lb\) is a unit modulo N take
\[
             i=-(1+La)/(Lb)\bmod N .
\]
Its square is minus one. Failure of the unit check proves compositeness,
since b is odd and \(0<|Lb|<N\). Use \([i](x,y)=(-x,iy)\).
Construct
\[
       J=[W\alpha]P,\qquad
       \alpha=\big(c+(c+1)i\big)
              \prod_{j=0}^{r-1}(1+\epsilon_j i\,15\cdot2^{k_j}),
       \quad c=30\cdot2^h,\quad k_j=33\cdot2^j .
\]

At prime N the [Frobenius calculation](grid_gaussian_shared.md#forward-construction-at-a-prime-label)
gives \([L\alpha]P=O\). Thus \([F/2]J\in E[2]\).
Applying \([H/\alpha]\) to this point gives T by the common
criterion, where \(H/\alpha=(H/|\alpha|^2)\bar\alpha\)
has odd norm. It is invertible on \(E[2]\) and fixes T. Consequently
\([F/2]J=T\).

Conversely, validate that J is a finite point with unit denominator
and satisfies the curve equation modulo N. Apply the usual terminal
recurrence and require zero modulo N, equivalent to \([F/2]J=T\)
at each prime divisor q of N. This forces all \(E[F/2]\) rational
over \(\mathbf F_q\), so the [Gaussian split exclusion](grid_gaussian_bitmap.md#a-common-prime-criterion-with-a-larger-coefficient-range)
forces \(q=N\). This argument applies even if an intermediate formula
was exceptional at a composite input, since it uses only the final
validated point. The individual test requires the signs of the chosen
label. It loses the common terminal integer of the batch test.

## Recovering the ordinate cheaply

Use ordinary projective coordinates \((X:Y:Z)\) with
\(x/15=X/Z,\ y/15=Y/Z\), so \(Y^2 Z=15X(X^2-Z^2)\).
The differential ladder for W returns adjacent abscissas u and v.
With \(u=x([W]P)/15,\ v=x([W+1]P)/15\), the chord equation gives
\[
              y([W]P)/15=
      \frac{u^3-u+60-(u-4)^2(v+u+4)}4 .
\]
The replay clears denominators. At primes these are finite since
P has two-part of its order F and \(W+1<F\).

For a run of k doublings put
\[
 U_0=X^2-Z^2,\quad V_0=X^2+Z^2,\qquad
 U_{j+1}=V_j^2,\quad V_{j+1}=2U_j^2-V_j^2 .
\]
Track a single additional product
\(D_k=\prod_{j=0}^{2k-3}V_j\), empty for \(k=1\).
After k doublings the abscissa pair and ordinate ratio are
\[
 \begin{aligned}
 X_k&=V_{2k-2}^2,\\
 Z_k&=4^k X Z U_0 D_k^2,\\
 \frac{y_k}{y_0}&=
 \frac{V_{2k-2}V_{2k-1}Z}{2^k XU_0 D_k Z_k}.
 \end{aligned}
\]
Indeed \(U_{2k}=X_k^2-Z_k^2,\ V_{2k}=X_k^2+Z_k^2\) by direct
doubling, with \(Z_{k+1}=4X_kZ_k U_{2k}\).
One tangent step gives \(y_1/y_0=V_0V_1/(8X^2U_0^2)\).
The identities follow inductively using
\(D_{k+1}=D_k V_{2k-2}V_{2k-1}\) and
\(X_k U_{2k}=V_{2k-2}^2V_{2k-1}^2\).
The extra product costs one multiplication per half-step.
Counting fixed small constants and shifts separately, this uses
\(4k\) modular squares and \(2k+6\) variable products.

For the seed, add \(Q=[W]P\) to \(iQ\), multiply by c, and add
\(iQ\). Each rotation sends its input R to
\(R+\epsilon_j i[2^{k_j}][15]R\). Use \([15]R=[16]R-R\).
On a prime label, each odd-norm factor preserves the two-part F
and the top point T. Thus Q and \(iQ\) have distinct abscissas,
and \(Q+iQ\) has two-part \(F/2\) since \([1+i]\) kills T
and composition with \([1-i]\) doubles. The remaining sums have
distinct two-parts and all shift counts are safely below s. The
factored integer comparison instead uses \([225]=[15]^2\)
and \(2k_j\) doublings at each rotation.

## Cost and deletion checks

The table counts each full-width modular square or product once.
The initial differential ladder costs five squares and six products
per bit. The tail costs \(4s-6\) squares. The middle block uses the
ordinate recovery above. The leading counts omit the short seed,
constant work per rotation, one inversion, gcds, and small shifts.
The final row is a 34% reduction on this operation-count model.
It does not measure full-size wall time.

| Individual calculation | Squares | Products | Combined |
|---|---:|---:|---:|
| Original ladder at WH | 920,407,546 | 705,654,984 | 1,626,062,530 |
| W then factored integer norms | 851,200,101 | 428,829,390 | 1,280,029,491 |
| W then signed Gaussian factors | 712,788,201 | 359,623,440 | 1,072,411,641 |

At reduced size, each row uses one modulus at a time and the same
terminal test. The integer ladder uses the individual scalar
\(W|\alpha|^2\). Timings are CPU milliseconds for the whole row,
medians of two runs in one replay.

| r | W bits | Tests | Primes | Common ladder | Integer ladder | Factored integer | Signed factors |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 19 | 48 | 3 | 22.65 | 13.30 | 9.01 | 7.33 |
| 2 | 19 | 96 | 4 | 105.08 | 71.38 | 57.89 | 40.80 |
| 4 | 19 | 8 | 1 | 138.07 | 128.62 | 73.92 | 44.04 |
| 4 | 707 | 2 | 0 | 179.08 | 169.52 | 132.31 | 104.96 |

The first two rows are the original 144 FLINT-checked controls.
The last two use the common exact certificate and a separate
probable-prime check. At \(r=4,s=551,h=2,t=0,W=323323\)
both exact certificates passed. At all eight primes the computed
point also agreed in both coordinates with two separate ladders
for \([Wa]P+[i][Wb]P\).

On those eight primes I deleted each of the five wheel primes
individually and each rotation individually. All 55 deletions lost
the required terminal point. Deleting the entire wheel or all
rotations also failed each time. This rules out unconditional
deletion in these examples. The cost reduction retained those
factors and applied them at lower arithmetic cost.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B grid_gaussian_preskip.py
~~~
