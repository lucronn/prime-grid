# A logarithmic staircase for the signed sampler

Use the unwrapped prime population and disjoint complex phase blocks in
[the sampler](prime_norm_window_sampler_bulk.md) and the harmonic Möbius
score in [the implicit construction](prime_norm_window_sampler_implicit.md).
The goal is a coefficient magnitude computable from the exponent and a
short prefix of the mantissa. A shared random shift per exponent lets
one express those magnitudes by 128 or 256 integer cutoffs per octave.
The remaining task is to evaluate the signed divisor sums at those cuts.

## Integer weights

Write \(w=2^{20}\), \(z=2^\ell\), \(L=\ln z\). Use
\((\ell,s)=(109499900,14)\) or \((57000000,13)\).
The prime wheel modulus \(m\) includes 2, so the endpoint \(d=z\)
never divides a label. Put \(B=2^{21}\),
\(R=B\ell+\operatorname{round}(B\gamma/\ln 2)\), where
\(\gamma\) is Euler's constant. For \(1\le d<z\) write
\(d=2^e t,\ 1\le t<2\). Retain \(h=\lfloor 2^{24}(t-1)\rfloor\)
and set \(j,f=\operatorname{divmod}(h,2^{14})\). The entire table is

\[
 T_j=\operatorname{round}\big(2^{29}\log_2(1+j/1024)\big),\qquad 0\le j\le1024 .
\]
\[
 Q_h=\left\lfloor\frac{2^{14} T_j+f(T_{j+1}-T_j)+2^{21}}{2^{22}}\right\rfloor,
 \qquad W_d=R-Be-Q_h .
\]

Both \(Q_0=0\) and \(W_1=R\) hold exactly. In natural logarithm units,

\[
 \left|\frac{W_d\ln 2}{B}-\ln(z/d)-\gamma\right|
 \le E=2^{-24}+\frac1{8\cdot1024^2}+\frac{\ln 2}{2^{30}}
               +\frac{\ln 2}{B}<5.1\cdot10^{-7}.
\]

The first term bounds dropping the low bits of \(t\), the second
bounds linear interpolation since \(|(\ln t)''|\le1\), and the last
two bound the table and the two final rounding operations.

Draw one uniform word \(0\le \xi_e<2^s\) per exponent with pairwise
independence across exponents. For \(b=\ell.\mathrm{bit\_length}()\),
take the top \(s\) bits of \(e\alpha+\beta\bmod2^{b+s}\) with
independent uniform seeds \(\alpha,\beta\) modulo \(2^{b+s}\). Fixing
one full residue leaves \(\alpha\) uniform. The second residue is uniform
on a coset of stride at most \(2^{b-1}\), dividing the size of each
high-word cell. This uses 82 or 78 random bits per draw.

Put \(w_d=\lfloor (W_d+\xi_e)/2^s\rfloor\). One shift is shared by
all divisors in an octave and all sites in a draw. Normalize by the
actual integer \(w_1\). The score at \(n\) is
\(a(n)=\sum_{d\mid n,\ d<z}\mu(d)w_d/w_1\).
Every prime in the population scores exactly one.

## Deterministic error

Condition on a prime at slot \(i\). For slot \(j\ne i\) write
\(M=m|i-j|,\ V=\varphi(m)/m\in(.04,.041),\ V'=\varphi(M)/M\).
All possible divisors are coprime to \(M\). Use the earlier bound
\(V/V'\le1+2^{-20}\). The norm on primitive-frequency coefficients,
constant within each denominator, is
\(\|t\|^2=\sum_{b\le z,(b,M)=1}\varphi(b)|t_b|^2\).
For divisor coefficients \(c_d\), take
\(t_b=\sum_{b\mid d,\ d\le z,(d,M)=1}c_d/d\).
Then \(\sum_b\mu(b)t_b=c_1\) by Möbius inversion. For unit prime
response the minimum norm vector has entries
\(P_b=\mu(b)/(G\varphi(b))\) where \(G=\sum_b\mu(b)^2/\varphi(b)\).
Every residual \(t-P\) is orthogonal to \(P\).

Let \(H_x=\sum_{k\le x}1/k\). For the harmonic coefficients
\(\mu(d)H_{z/d}/H_z\), the [harmonic norm calculation](prime_norm_window_sampler_implicit.md)
gives \(\|t^{H}\|^2\le1/(V'H_z)\), so \(G\ge V'H_z\).
For the reverse estimate use
\(b/\varphi(b)=\sum_{k\mid b}\mu(k)^2/\varphi(k)\). With
\(A(x)=\sum_{r\le x,(r,M)=1}1/r\),

\[
 G\le A(z)\prod_{p>w}(1+1/(p(p-1)))\le V'(L+251)\exp(2^{-20}).
\]

Indeed inclusion-exclusion gives
\(A(x)=V'(\ln x+\gamma+\sum_{p\mid M}(\ln p)/(p-1))
 +O_*(2^{\omega(M)}/x)\), with absolute constant one, using
\(|H_u-\ln u-\gamma|\le1/u\) also for \(0<u<1\).
The shift after \(\ln x\) is less than 250 by the
[wheel bound](prime_norm_window_sampler_bulk.md).
Set \(D=2^{530000}\). For \(x\ge D\) the error is less than
\(2^{-5000}\) since \(\omega(M)\le2^{19}+2\).
This also gives \(A(z)-A(z/D)\le V'(\ln D+1)\).
Counting coprime integers similarly gives at most
\(.04101x\) in any interval of length \(x\ge D\).

Measure norm errors in units of \(1/\sqrt{V'L}\). For the deterministic
score \(\sum_{d\mid n,\ d<z}\mu(d)W_d/R\), bound the residual from
\(P\) by the sum \(\delta\) of four quantities.

1. Orthogonal projection of the harmonic score costs at most
   \(\sqrt{1-e^{-2^{-20}}/(1+251/L)}\).
2. Changing the harmonic denominator to \(R\ln2/B\) costs less than
   \(2^{-40}\) since \(R\ln2/B\ge L\) and the difference in denominators
   is at most \(\ln2/(2B)+1/z\).
3. Replacing \(H_{z/d}\) with \(\ln(z/d)+\gamma\) costs at most
   \[
   .041\sqrt{(1+251/L)(.04101)^2+(\ln D+1)/L}.
   \]
   At denominator \(b\), let \(u=z/b\). Before division by
   \(bR\ln2/B\), the absolute sum of errors is bounded by
   \(\sum_{r\le u,(r,M)=1}(r/u)/r\), at most .04101 for \(u\ge D\),
   and at most one otherwise. Sum with \(\varphi(b)\le b\) and use
   the preceding bounds for \(A\).
4. With \(C=.041(L+251)\), replacing the logarithm by the table costs
   at most \(.041\sqrt{1+251/L}\,CE\). Here the analogous absolute
   sum at each denominator is bounded by \(A(u)E\le CE\).

The new response is still one on primes, so the cross term with the
projection vanishes. The squared norm is at most
\(1/G+\delta^2/(V'L)\). The [averaged line Gram bound](prime_norm_window_sampler_bulk.md)
therefore bounds \(V\) times the conditional second moment by
\[
 U_0=(1+2^{-20})(1+2^{-122})(1+\delta^2)/L .
\]

## Shared rounding covariance

For fixed labels, \(w_d-W_d/2^s\) has mean zero. Distinct octaves have
zero covariance. Within one octave the absolute covariance is at most
\(1/4\) even with the Möbius signs. Count ordered pairs of divisors
within a common octave, writing \(C_0=.041(\ln D+251)\). Their expected
count conditional on a prime at the other slot is at most
\[
 J=C+2C(.04101 C+C_0)+1 .
\]
The diagonal costs \(A(z)\le C\). For an unequal pair write
\(d=ga,\ f=gb,\ a<b<2a,\ (a,b)=1\). Its mean contribution before
line endpoints is \(1/(gab)\). Enlarge the sum by dropping \((a,b)=1\)
after this substitution. For \(a\ge D\) use
\(\sum_{a<b\le2a,(b,M)=1}1/b\le .04101\) by counting. Below \(D\)
use one and \(A(D)\le C_0\). Sum \(1/g\) to \(z\) and double for the
two orders. The \(+1\) covers all clipped endpoints since the earlier
bound \(Nz^2/(\rho K)<1\) applies to the at most \(z^2\) pairs.

To account for dependence on the random prime scale, bound the
denominator of the squared score below by \(r^2\) **before** averaging,
where \(r=\lfloor R/2^s\rfloor\). The raw numerator has the stated
zero-mean error and deterministic multiplier \(R/2^s<r+1\). Hence
\[
 V\,\mathbb E[a(n_j)^2\mid n_i\ {\rm prime}]
 \le U=(1+1/r)^2U_0+.041J/(4r^2).
\]

| Level bits | \(r\) | \(LU_0\) | \(LU\) | Prior \(LU\) |
|---:|---:|---:|---:|---:|
| 109,499,900 | 14,015,987,306 | 1.004963061 | 1.008480029 | 1.008603837 |
| 57,000,000 | 14,592,000,213 | 1.001671307 | 1.002173527 | 1.002333480 |

## Reversible cuts and cost

In octave \(e\), start at \(\lfloor(R+\xi_e)/2^s\rfloor-eB/2^s\).
Subtract one for each \(Q_h\ge q\) with
\(q=1+((R+\xi_e)\bmod2^s)+k2^s,\ k\ge0,\ q\le B\).
Find the first such mantissa by locating the first table endpoint
where \(2^{14}T_j\ge 2^{22}q-2^{21}\), then ceiling-dividing on
the preceding affine segment. If that mantissa is \(h_*\), the
suffix starts at \(2^e+\lceil 2^e h_*/2^{24}\rceil\). Equalities belong
inside the suffix. The suffix may be empty at small exponents.

The cuts can be reused across draws and exponents. Each signed reply
reduces to differences of prefixes of
\(\mu(d)\sum_{i\ {\rm in\ node},\ d\mid n_i}s_i\) in the divisor index,
with \(s_i\) the original quarter-turn phases. The short formal
[Dirichlet inverse](prime_norm_window_sampler_implicit.md) survives
the wider replies since \(\nu_2(64!)-2=61\ge49\). Charge its original
exception probability \(2^{-35}\) over at most \(2^{28}\) slots.

Using the same conditional prime supply under Dirichlet GRH, phase
law, energy cap, execution loss and proof calendar gives these
conditional specifications. Seconds per call are the available
average budget for two signed components. Floors are rounded down.

| Level | Draws | Blocks | Depth | Bits/component | Calls | Net floor | Seconds/call |
|---|---:|---:|---:|---:|---:|---:|---:|
| Long | 2 | 32 | 21 | 49 | 106 | .503382 | 110,713 |
| Long | 3 | 6 | 21 | 48 | 81 | .508673 | 92,183 |
| Long | 4 | 5 | 20 | 47 | 100 | .516105 | 31,183 |
| Short | 4 | 64 | 20 | 49 | 336 | .506627 | 8,544 |

There are 14,015,987,200 long or 14,592,000,000 short formal cut
occurrences per full response before clipping and reuse. At the highest
allowance in each family, visiting every occurrence leaves about
7.90 or 0.586 microseconds each, including the underlying arithmetic.
An affordable method for computing those signed prefixes remains open.

## Miniature checks

[The script](prime_norm_window_sampler_stair.py) uses 160-bit Arb
for the table and margins. On an offline M4 with one thread the initial
run took 0.70 s real, 0.62 s user, 0.04 s system and 83,771,392 bytes
maximum RSS. With extra endpoint and norm checks the run took 0.70 s
real, 0.64 s user, 0.03 s system and 83,951,616 bytes maximum RSS.

* 528,376 reconstructed weights and 3,072 cutoff sides matched.
  Changing the tie direction failed at 1,536 cuts. The log error
  passed at 6,144 sample cell endpoints. Four rational Gram norms
  agreed with independent lcm sums and the projection identity.
* 4,096 toy affine seed pairs reproduced 361 covariance entries and
  256 site energies. Taking low bits failed at 26 entries. Discarding
  within-octave covariance failed at 12 sites.
* 90 signed tree components matched direct miniature scores including
  20,610 empty suffixes. All 15 prime-score checks passed. The
  largest-magnitude score in each toy block supplied one label for
  a proof-versus-trial check. These three checks exercise arithmetic
  only. The discovery probability above comes from the phase-tree law.

Run from the project with

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_sampler_stair.py
~~~
