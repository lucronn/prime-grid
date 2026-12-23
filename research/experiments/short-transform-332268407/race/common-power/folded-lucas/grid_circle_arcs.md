# Six straight lines per arc of a thin window

For the [2,097,152-position window](grid_circle_windows.md), a single count in a thin annulus gives the parity of the whole window. The same method computes all three counts for a deterministic decision at a finalist. Each block uses at most **six integer line equations**. This replaces square-root enumeration with cube-root work up to logarithms, using a constant number of large integers at a time. Even so, each full-size pass here takes more than **\(2^{110730937}\) blocks**.

[Implementation and checks](grid_circle_arcs.py) · [Binary decision](grid_circle_cube.md) · [Earlier two-adic circle sweep](grid_octic_circle.md)

The [rational-direction replay](grid_circle_rays.md) takes longer arcs around Pythagorean directions on one full-size annulus. It finds 2,980 points without expanding the radius.

## Region

For a contiguous interval \(g_0\le g\le g_1\), take
\[
 N=17+9240g_1,\quad W=9240(g_1-g_0).
\]
Count positive \(t<u\) with \(N-W\le u^2+t^2\le N\) and \(u^2+t^2=17\bmod9240\). Each representation has one odd coordinate, so sorting the coordinates counts each odd-first representation once. Its parity gives the desired answer. Use one operation of this kind per window and per descent, at most 47 in all.

For the exact final check set \(W=0\), omit the congruence, and consider \(a u^2+b t^2=N\). The pair \((a,b)=(1,1)\) gives the first count. Add \((1,2)\) and \((2,1)\) for the second. For \((1,-2)\) impose \(2t^2\le N\), the first real unit interval. There is no equal-coordinate case since N is 17 modulo 24. Verify that all three counts are one. [Why this proves primality](grid_circle_score.md)

## Why six lines suffice

Write \(R=\sqrt N\), \(f(t)=\sqrt{(N-bt^2)/a}\). For positive b it suffices to use \(1\le t\le R/\sqrt{a+b}\). In the real case take \(1\le t\le R/\sqrt2\). Throughout these intervals \(f(t)\ge R/\sqrt3\) and \(t\le f(t)\).

Use blocks \(t=T+i,\ 0\le i<h\), allowing a shorter last block. Choose
\[
 h=\max(1,\lfloor N^{1/6}/4\rfloor)
\]
and if necessary reduce h so \(2hW\le R\). For a thick window where even \(h=1\) fails, use [cumulative disks](grid_circle_windows.md). At prize size \(W<2^{35}\), so the first h already works.

Take the last continued-fraction convergent \(v/d\) of \(bT/(a\lfloor f(T)\rfloor)\) with \(1\le d\le h\). Its error after multiplying by d is at most \(1/h\), by the next convergent's denominator or exact termination. The last convergent matters here. Merely minimizing the absolute error of the fraction can violate the bound on the scaled error.

Every admissible point is on a line \(d u+vi=C\). Bound its distance from \(d f(T)\) by four contributions.

* The change from the top curve to the actual point costs at most \(dW/(a f(t))\le\sqrt3 hW/R<1\).
* The derivative of f at T is \(-bT/(a f(T))\). Replacing its denominator by the integer part of the ordinate changes the slope by at most \(2|b|/(a f(T))<7/R\), using \(T\le f(T)\) and \(\lfloor f(T)\rfloor\ge f(T)/2\). This costs at most \(7h^2/R\).
* Replacing the rational slope by the convergent contributes at most \(i/h<1\).
* The curvature satisfies \(|f''|=|b|N/(a^2 f^3)\le6\sqrt3/R\). The Taylor remainder costs at most \(6h^3/R\).

If \(h\ge2\) then \(64h^3\le R\), so the sum is below three. If \(h=1\), only the first contribution remains. Thus for \(K=\lfloor d f(T)\rfloor\) every point is on a line with \(C\in[K-2,K+3]\).

## Summing each line

Solve \(v i=C\bmod d\). The reduced fraction fixes one residue, including the trivial modulus one case. Starting with the least nonnegative i gives a point \((t,u)\), and all other points in the block are \((t+dk,u-vk)\). Clip k by the block endpoints and \(u-vk>t+dk\).

The norm is \(Ak^2+2Bk+C_0\), where
\[
 A=av^2+bd^2,\quad B=btd-auv,\quad C_0=au^2+bt^2 .
\]
A is nonzero since \(v^2=2d^2\) would require a rational square root of two. If A is negative, negate the polynomial and reverse the negated target bounds. For positive A complete the square
\[
 A(Ak^2+2Bk+C_0)=(Ak+B)^2+AC_0-B^2 .
\]
Two integer square roots give at most two closed ranges for k. To count the congruence, each full period of 9,240 consecutive k has the same number of hits. The replay evaluates at most one period per surviving range. An exact final norm uses just the lengths of the ranges.

For fixed modulus the block count is \(O(N^{1/3})\) when the initial h works, with polynomial cost in \(\log N\) per block. In the prize interval \(N>2^{332192810}\), and every arc has at least \(\lfloor R/\sqrt3\rfloor\) possible t. Dividing by h gives the stated limit for this explicit loop. Any useful breakthrough here must aggregate across blocks.

## Checks

All three counts matched direct enumeration for 1,036 test values, including the first 1,024 numbers equal to 17 modulo 24. Separate enumeration also checked the full counts for each window below, and both 9,240-step windows matched cumulative disk parity. The two smaller moduli allow a thinner numerical interval at small radii.

| Approximate binary exponent | Positions | Gap | Points |
|---:|---:|---:|---:|
| 19 | 8 | 24 | 11 |
| 28 | 16 | 24 | 28 |
| 34 | 32 | 24 | 56 |
| 36 | 64 | 24 | 76 |
| 39 | 2 | 9,240 | 2 |
| 41 | 3 | 9,240 | 2 |

The 34-bit case caught a missed point at \((6227,130924)\) when the slope was approximated by the nearest fraction of bounded denominator. The script now asserts the scaled error at every block. An independent test of the clipping and square completion passed 12,000 signed intervals and 48 form and boundary combinations.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_circle_arcs.py
~~~
