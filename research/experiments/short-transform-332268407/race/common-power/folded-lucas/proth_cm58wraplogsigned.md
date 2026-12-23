# Sampling the signed finite logarithm after Gaussian filtering

The [period-56 scan](proth_cm58wraplogscan.md) uses one residue
of a finite logarithm. Its Fourier approximation is accurate at
that residue. Before the projection, a periodic copy of the
Gaussian falls on small prime powers with amplitudes of order
\(Q^2\). Sampling characters retains noise from that copy.

For each of the two filters and every fixed center in the certified
scan interval, give the principal character and the Möbius
correction exactly. Draw N independent uniform nonprincipal
characters with replacement and average after the full symmetric
filter. Then

* the variance per draw exceeds \(Q^4/2^{49}\), or \(Q^4/2^{43}\)
  on the actual grid;
* for \(4\le N\le2^{4M-80}\) the probability of **absolute error
  at most one** is below **0.004**. For one to three draws the
  bound is 0.067;
* even after adjusting arbitrary fixed coefficients in up to
  \(2^{128}\) residue classes, the variance per draw exceeds
  \(Q^4/2^{534}\).

The last statement concerns variance only. These are bounds for
the specified sampling method at a fixed center. A different
period, an unperiodized filter, structured deterministic sums or
an estimator designed directly for the peak location require
separate analysis. [Replay](proth_cm58wraplogsigned.py)

## Exact draw and periodic images

Use \(M=332192807,\ Q=2^M,\ D=3Q,\ a=1+2Q,\ Z=2^{28}\).
For \(L=56\) take \((1/\sigma,H)=(21,2304)\) or \((64,7040)\).
Write \(J=e^u,\ X=DJ\) with
\(-1-\sigma\le u\le\log Z-11.5\sigma\). The truncated filter is
\[
 K_H(t)=\frac{\sigma\sqrt{2\pi}}L
  \sum_{|h|\le H}\exp\big(-(2\pi\sigma h/L)^2/2+2\pi iht/L\big).
\]
In the formal Dirichlet algebra write \(A_D=\sum_{n<D,(n,6)=1}[n]\)
and \(b_n=[n]\log A_D\). For a unit v modulo D set
\[
 B_v=\sum_{n=v\bmod D} b_n (X/n)^2 K_H(\log(X/n)),\qquad
 R_\chi=\Re\sum_v B_v\chi(v/a).
\]
A draw uses the same character at all frequencies. Equivalently
average a character and its conjugate when evaluating the
nonnegative frequencies. Orthogonality gives
\(\mathbb E_{\rm all}R_\chi=B_a\). With
\(d=(Q-1)/Q\), the estimator of \(B_a\) is
\(R_{\rm principal}/Q+d\operatorname{Avg}_{N}R_\chi\).
The scan then adds its deterministic correction.

With \(G(t)=\exp(-t^2/(2\sigma^2))\), Poisson summation gives
the full periodic filter \(\sum_{k\in\mathbf Z}G(t-kL)\).
The omitted Fourier tail is at most
\(\delta=\sqrt{2/\pi}\exp(-z^2/2)/z,\ z=2\pi\sigma H/L\)
by comparison with the decreasing Gaussian integral.
In particular \(|K_H|\le2\).

## A small prime at every grid point

At the actual exponent put
\[
 \lambda=M\log 2+\log3-56\cdot4111759
         =4.6729563527699\ldots,\quad Y=e^{\lambda+u}.
\]
One image of the Gaussian is centered at \(Y=107.0136453\ldots J\).
For \(n<D\), \(b_n\) equals \(1/e\) at a prime power \(p^e\)
and is zero otherwise. Retain just this one image on
\(Ye^{-3/4}\le p^e\le Ye^{3/4}\). All such powers are below
\(2^{37}\) and at most one exponent occurs for each prime
because \(e^{3/2}<5\). In units of \(Q^2\), their contribution is
\[
 U_\chi=\sum_{p^e}c_{p^e}\Re\chi(p^e/a),\qquad
 c_n=\frac{1}{e}\left(\frac{3J}{n}\right)^2
             G(\log(Y/n)).
\]

For each grid center \(u_k=k\sigma\), the replay finds a prime
p close to \(e^{\lambda+u_k}\) and checks primality with FLINT.
Let \(b=|\lambda+u_k-\log p|/\sigma\).
Throughout its closed half-step cell,
\[
 \log c_p\ge2(\log3+u_k-\log p)-\sigma-(b+1/2)^2/2 .
\]
Ball arithmetic checks that p stays in the retained range.
The first center is \(-1-\sigma\) and the final center rounds
the interval's upper endpoint upward. The cells cover every u.

| Width | Centers | Largest witness p | Minimum grid \(\log_2 c_p\) | Minimum cell lower bound |
|---:|---:|---:|---:|---:|
| 1/21 | 420 | 17,364,925,913 | −11.601 | −12.748 |
| 1/64 | 1,297 | 24,144,715,003 | −19.810 | −22.653 |

Thus some \(c_p>2^{-23}\) everywhere, and \(c_p>2^{-20}\)
on the grid.

## Bounding all omitted terms, including the signs

Let \(\alpha=\pi^2/9\). The absolute Dirichlet norm at two of
\(\log A_D\) is at most \(-\log(2-\alpha)<1/8\) by the
log series about the identity. For \(A=\sum_{(n,6)=1}[n]\)
put \(T=(A-A_D)A^{-1}\). Then \(\|T\|_2\le\alpha/(D-1)\)
by the Möbius inverse. Using \(\log A_D=\log A+\log(1-T)\)
gives
\[
 \sum_{n\ge D}|b_n|/n^2
 \le\frac{1+\alpha/(1-\alpha/(D-1))}{D-1}<\frac4{D-1}.
\]
The infinite log contributes at most the sum of \(n^{-2}\)
above the cutoff.

For \(n<Y e^{55.25}\) every image other than the retained one
is at distance at least \(3/4\), including the preceding image
below one. Outside the retained interval the central image also
has that distance. The residual Gaussian sum is at most
\(4G(3/4)\) by geometric decrease. From \(Y e^{55.25}\) up
to D use \(|b_n|\le1\) and sum \(n^{-2}\). This proves
\[
 \left|R_\chi/Q^2-U_\chi\right|\le
 (3Z)^2(\delta+4G(3/4))/8
 +36Z e^{-\lambda-55.25}+\frac{8(3Z)^2}{D-1}<2^{-52}.
\]
The two bounds before rounding up have base-two logs below
−53.18 and −53.21. Both \(|R_\chi/Q^2|\) and \(|U_\chi|\)
are below \(2^{58}\).

## Character moments and variance

Under the uniform law on **all** characters, the moments of
\(U_\chi\) through order \(m=2^{23}\) are exactly those of
\(\sum_n c_n\cos\theta_n\) for independent uniform angles.
To see this, expand the real parts into characters and their
conjugates. Surviving products agree modulo Q, since \(a=1\bmod Q\).
Each side is below \(2^{37m}<Q\), so they agree as integers.
Distinct retained powers have distinct prime bases. Equality
therefore pairs every occurrence with a conjugate occurrence,
also cancelling the factors of a modulo D. These are exactly
the terms surviving the independent angle averages.

In particular \(U_\chi\) has mean zero and variance
\(v^2=\sum c_n^2/2>2^{-47}\), or \(>2^{-41}\) on grid.
Conditioning away one character loses at most
\(2^{116}(1/(Q-1)+1/(Q-1)^2)\) in its variance.
The bounded residual changes standard deviation by at most
\(2^{-52}\). Restoring \(dQ^2\) proves the variance bounds.

The same mean square obstruction holds with independent draws
at separate frequencies and any fixed positive allocation
\(N_h\). For raw contributions \(T_h\) at a common character,
\[
 \operatorname{Var}\sum_hT_h
 \le\big(\sum_h\sqrt{\operatorname{Var}T_h}\big)^2
 \le\big(\sum_hN_h\big)\sum_h\operatorname{Var}(T_h)/N_h.
\]
Averaging conjugate characters can only reduce variance. Thus
this bound also covers using just the positive-frequency real
parts with their usual factor of two.

## Probability of getting within one

First suppose \(N\le2^{200}\). For
\(S=\sum_{i=1}^N U_{\chi_i}/(v\sqrt N)\) use the all-character law.
The corresponding independent-cosine sum has variance one and
the same moments through m. Its moment generating function is
bounded coefficient by coefficient by \(\exp(t^2/2)\), since
the single-cosine series is
\(\sum_{k\ge0}(t^2/4)^k/(k!)^2\).
Taylor expansion of each characteristic function through degree
\(m-1\) therefore bounds their difference for \(|t|\le T_0=1600\)
by \(2(\exp(1)T_0^2/m)^{m/2}<2^{-100}\).

For real x one has
\(|J_0(x)|\le(1+x^2/2)^{-1/4}\).
On \([0,1]\) the alternating series gives
\(0\le J_0(x)\le1-15x^2/64\), below the tangent
\(1-x^2/8\) to the right side as a function of \(x^2\).
For \(x\ge1\), put \(z=\sqrt{x}J_0(x)\). The Bessel
equation gives \(z''+(1+1/(4x^2))z=0\).
Then \(E=z^2+(z')^2\) satisfies \(|E'|\le E/(4x^2)\).
The replay checks \(E(1)<0.6\), so \(E(x)<0.78\), giving
the bound since \(0.78^2(1+1/2)<1\).
Multiplying the bounds for the individual angles and using
\(\prod(1+a_i)\ge1+\sum a_i\) for nonnegative \(a_i\) yields
\[
 |\phi_S(t)|\le(1+t^2/N)^{-N/4}+2^{-100}.
\]

For any center b and radius \(\rho=2^{-15}\), the triangular
Fourier kernel gives
\[
 \Pr(|S-b|\le\rho)\le
 \frac{2\int_0^{T_0}(1-t/T_0)|\phi_S(t)|\,dt}
 {T_0(1-(T_0\rho)^2/12)} .
\]
Indeed the normalized inverse transform is
\((\sin(T_0x/2)/(T_0x/2))^2\), at least the denominator's
last factor in the given interval. For \(N\ge4\) the integrand's
main bound is at most \((1+t^2/4)^{-1}\), giving numerator at most
\(2\pi+T_0 2^{-100}\). For smaller N use \(t^{-1/2}\),
retaining the triangular weight.

Returning to nonprincipal draws costs at most \(N/Q\) in total
variation. For their independent centered residuals, Chebyshev
bounds the chance of a change above \(2^{-16}\) in S units
by \(2^{-104+32}/v^2<2^{-24}\).
The unit tolerance in the original measurement becomes
\(\sqrt N/(dQ^2 v)<2^{-16}\). All deterministic terms only
shift the center. The resulting probability bounds are
0.003928 for \(N\ge4\) and 0.066680 otherwise.

For \(2^{200}<N\le2^{4M-80}\) directly standardize one full
nonprincipal draw to mean zero and variance one, calling it V.
The previous bounds give \(|V|\le2^{85}\).
For an independent copy \(V'\) and \(|t|\le T_0\), the argument
\(x=t(V-V')/\sqrt N\) has \(|x|<1\). Using
\(\cos x\le1-x^2/3\) shows
\(|\phi_V(t/\sqrt N)|^2\le1-2t^2/(3N)\).
Thus the normalized sum has characteristic function bounded by
\(\exp(-t^2/3)\). The unit tolerance in these coordinates is
less than \(\rho\) by the variance bound. The same triangular
kernel gives an upper probability of 0.001920.

## Subtracting known classes

Consider fixed control terms changing \(B_v\) on at most
\(2^{128}\) residue classes, with those terms restored exactly
after sampling. Set \(Y'=Y e^{112}\). Then \(115<\log Y'<137\).
On \([Y',Y'e^{1/64}]\), the explicit prime counting bounds give
more than \(2^{149}\) primes. In detail the interval count is
at least \(Y'/\log Y'\) times
\[
 e^{1/64}\frac{115}{115+1/64}-1-\frac{1.2762}{115}>1/256 .
\]
[Dusart, Theorem 6.9](https://arxiv.org/pdf/1002.0442#page=9)

For each such prime p, \(p<2^{198}\), \(X/p>Q2^{-168}\)
and \(K_H(\log(X/p))>1/2\). Each p has a distinct inverse
above \(D/p\). After excluding any changed class and its inverse,
at least \(2^{148}\) of these primes remain. Match them to
different unchanged units b with b and its inverse both above
\(D/10\), avoiding a. This is possible since at most \(D/5\)
units violate the size restriction.

Write \(C_v=(B_v+B_{v^{-1}})/2\), since \(a^2=1\bmod D\).
For each matched pair,
\(C_p-C_b>Q^2 2^{-340}\).
In fact at p the single prime term exceeds \(Q^2 2^{-337}\).
Each inverse or large representative contributes at most
\(Q^2 2^{-500}\) in magnitude, by the signed tail estimate
and its representative's size. The same tail bound applies
to all terms beyond p in its own class.

Real orthogonality and removal of the principal term give
\[
 \operatorname{Var}_{\rm nonprincipal}(dR_\chi)
 =d\sum_{v\ne a}(C_v-\overline C)^2,
 \qquad \overline C=\frac1{Q-1}\sum_{v\ne a} C_v .
\]
Each disjoint pair contributes at least
\((C_p-C_b)^2/2\) before scaling. The resulting variance exceeds
\(Q^4 2^{-534}\). The argument allows arbitrary real adjustments
on the changed classes.

## Reduced experiment

The replay formed every finite logarithm at exponent 9 and the
grid point nearest the first prime, then sampled this explicit
population with exact principal contribution. With \(Q=512\)
the original period is too long to put a repeated image at a
small prime. Period 5 places one near 79. The last Fourier mode
was scaled proportionally and rounded up. The reported RMS uses
the entire nonprincipal population for a 32-draw mean. The final
column counts estimates within one of the full filtered value.

| Width | Period | Full filtered | Direct prime sum | RMS | Empirical RMS | Within one / 4096 |
|---:|---:|---:|---:|---:|---:|---:|
| 1/21 | 56 | 1.046736 | 1.046736 | 1.175 | 1.160 | 2514 |
| 1/21 | 5 | 1.048526 | 1.046736 | 3370.294 | 3362.166 | 0 |
| 1/64 | 56 | 0.924625 | 0.924625 | 0.778 | 0.779 | 3290 |
| 1/64 | 5 | 0.925268 | 0.924625 | 2729.419 | 2759.669 | 1 |

An independent two-prime population at \(Q=8192\) gave moments
\(0,2.5,0,12.375\) as predicted. The replay used 0.242709
internal CPU seconds, 0.57 seconds elapsed and 67,223,552 peak
resident bytes on one low-priority thread.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_cm58wraplogsigned.py
~~~
