# Separating the starting point and the step of a signed row

Let \(x,y\) be independent uniform integers in \([0,K)\) and
\(N_i=o+m(x+i y)\), with \(o\) a unit modulo the wheel \(m\).
Use the [common shift score](prime_norm_window_sampler_dither.md)
\(A_U\) at stride \(s\) and let
\[
 Z_U(x,y)=\sum_{i=0}^{w-1}\sigma_i A_U(N_i),\qquad
 T_U(x,y)=\sum_{j=1}^r f_{j,U}(x)g_{j,U}(y).
\]
The signs \(\sigma_i\in\{-1,1\}\) can depend on the shift but must
be fixed across the \(x,y\) grid. The factors may depend arbitrarily
on all signs and shift bits. For both the continuous shift and the
implemented leading word, the following lower bounds hold for
\(\mathbb E_U(\mathbb E_{x,y}|Z_U-T_U|^2)^{1/2}\), hence also
for joint RMS.

| Stride | Rank through | RMS exceeds | Requested additive error |
| ---: | ---: | ---: | ---: |
| 13 | \(2^{190000000}\) | .03530173 | 1/32 |
| 26 | \(2^{217000000}\) | .00336598 | 1/512 |

The estimate concerns the full, unwrapped signed root under the
uniform row law. Finding the modular reply directly, allowing failure
on a small exceptional set, masking slots according to the inputs or
mixing the two inputs before the separation are separate questions.
This is a different split from cutting the starting value at its
[middle bit](prime_norm_window_sampler_implicit.md).

## A witness from the mean score

Here \(W=2^{20}, K=2^{219000000}, w=32767,\ell=109051904\),
\(z=2^\ell,\ L=\ln z,\ R=\ell/s,\ V=\varphi(m)/m\).
The prime support of \(m\) consists of all primes through \(W\).
For squarefree \(b\le z\) coprime to \(m\), let \(c_b(U)\)
be the coefficient at each primitive numerator of denominator \(b\).
For divisor weights \(u_d\), restricted to units modulo the wheel,
this is \(\sum_{b\mid d}u_d/d\). Write
\[
 G(X)=\sum_{b\le X}\frac1{\varphi(b)},\quad G=G(z),\quad
 P_b=\frac{\mu(b)}{G\varphi(b)},\quad
 \|c\|^2=\sum_b\varphi(b)|c_b|^2.
\]
All sums here retain the squarefree and wheel restrictions. The
[harmonic estimates](prime_norm_window_sampler_stair.md) give
\(VL\le G\le VLg,\ g=e^{1/W}(1+251/L)\).
The untwisted mean estimate in the common shift analysis gives
\(\sqrt{VL}\|\mathbb E_U c-P\|<.004719\) for the continuous shift.
Only the deterministic part of that argument is required.

Rounding the shift and the leading word crosses a weight boundary
for any given divisor with probability at most
\(\Delta=2^{-96}+2/(s\,2^{63}\ln2)\). Each crossing costs \(1/R\).
Writing \(d=bt\) and bounding the coprime harmonic sum over \(t\)
through \(z\) bounds each mean coefficient change by
\(\Delta V(L+251)/(bR)\). Since \(\sum_b\varphi(b)/b^2\le G\),
the extra cost in units of \(1/\sqrt G\) is below \(2.69\cdot10^{-14}\).
For either shift, with \(\epsilon=.00473\),
\[
 \sqrt G\|\mathbb E_U c-P\| \le .004719\sqrt g+
 G\Delta V(L+251)/R <\epsilon .
\]

Use \(B=2^a\) with \(a=96000000\) or \(108900000\) respectively.
The same harmonic upper bound at \(B\) gives
\[
 f=1-G(B)/G\ \ge\ f_0=1-e^{1/W}(a\ln2+251)/L .
\]
Restrict \(P\) to \(b>B\) and form the signed sum \(H_U\) from
this restricted score over slots \(1\) through \(w-1\). Slot zero
would depend on \(x\) alone.

Write \(e(v)=\exp(2\pi\mathrm i v)\). For a primitive pair \(h,b\)
and \(\alpha=hm/b\bmod 1\), slot \(i\) contributes a term
\(e(ho/b)e(\alpha x)e(i\alpha y)\). The \(x\) frequencies identify
the primitive pairs uniquely. For \(b>1\) each nonzero slot
permutes the primitive frequencies of that denominator in \(y\)
because all primes dividing \(b\) exceed \(w\). Different slots
give distinct \(y\) frequencies for fixed nonzero \(\alpha\).
Writing \(\mathcal Z_U,\mathcal H_U\) for the two coefficient
matrices and \(n=w-1\), it follows that
\[
 h_0^2=\|\mathcal H_U\|_F^2=n f/G,\qquad
 \mathbb E_U\Re\langle\mathcal Z_U,\mathcal H_U\rangle
 \ge n(f-\epsilon\sqrt f)/G .
\]
In the pairing each sign occurs twice before averaging. The bound
then follows by Cauchy–Schwarz on the mean coefficient vector.
Each slot in the witness is a weighted partial permutation. Since
\(b/\varphi(b)\le\exp(\sum_{p\mid b}1/(p-1))
\le\exp(\ell/(20W))<2^8\),
\(\|\mathcal H_U\|_{\rm op}\le n2^{8-a}/G\).

## Finite grid and projection

Include frequency zero in the frame \(E_{x,\alpha}=e(\alpha x)/\sqrt K\).
The [spacing estimate](prime_norm_window_sampler.md) gives
\(\|E^*E-I\|_{\rm op}\le\eta=z^2(1+2L)/K<2^{-896000}\).
The normalized value matrices are
\(Z_U/K=E\mathcal Z_U E^\top\) and similarly for \(H_U\).
Thus either norm of the normalized witness grows by at most a
factor of \(1+\eta\). The tensor product Gram matrix differs from
identity by at most \(2\eta+\eta^2\) in operator norm, so the
pairing costs at most \((2\eta+\eta^2)\|\mathcal Z_U\|_F h_0\).
Uniformly in the shift, \(|c_b|\le(1+L)/b\) by the harmonic sum.
Summing its square with multiplicity and using the triangle
inequality over slots gives
\(\|\mathcal Z_U\|_F\le w(1+L)^{3/2}<2^{56}\).

Project onto the column space of \(T_U\). On its complement the
projected score has norm bounded by the approximation error. On
the column space the projected witness has Frobenius norm at most
\(\sqrt r\) times its operator norm. Consequently
\[
 \Re\langle Z_U/K,H_U/K\rangle
 \le \|(Z_U-T_U)/K\|_F(1+\eta)h_0+
 2^{57}\sqrt r(1+\eta)n2^{8-a}/G .
\]
After division by \(h_0\) both finite grid and projection costs
together are below \(2^{-100}\) at the stated ranks. Averaging
therefore gives the lower bound
\[
 \frac{\sqrt{n/(VLg)}}{1+\eta}(\sqrt{f_0}-\epsilon)-2^{-100}.
\]

The [check](prime_norm_window_sampler_shiftfold.py) verifies the
constants using 192-bit Arb intervals. With \(m=6,o=17,w=4,z=16\),
\(B=5,K=256,s=2\), eight shifts and two alternating masks, direct
divisibility and Ramanujan sums agree with the normalized matrix
expansions within \(10^{-13}\) entrywise. The mean finite-grid
rank-one lower bound is .0225241 and the mean optimal rank-one
RMS from singular values is .3207963.
