# A common geometric shift for a full signed row

One random 96-bit word per row suffices for all the arithmetic
weights in the [signed admission schedule](prime_norm_window_sampler_admission.md).
The smaller representation uses a **24-bit accumulator** and
4,194,304 nested unweighted sums, all with the same leading word
and exponents spaced 26 bits apart. There is also a single
unweighted sum on extended indices. The previous
[staircase expansion](prime_norm_window_sampler_word.md)
used 14,015,987,200 formal cuts. The reduction concerns the
number of cuts needed to represent a score. The cost of acquiring
one of these sums at the physical scale is open.

The [replay](prime_norm_window_sampler_dither.py) computes whole
32,767-position rows at toy cutoffs with a short inverse table.
The largest trial used 505 entries in that table at a cutoff
of 255,833 and took 0.427 CPU seconds. At the prize size the
table in that implementation would need at least
\(2^{54525939}\) entries. Retire this explicit implementation.

## Two sufficient schedules

Use the [cubic grid](prime_norm_window_sampler_cubic.md),
the [unwrapped labels](prime_norm_window_sampler_bulk.md)
and the [calendar](prime_norm_window_sampler_spacing.py).
Put \(W=2^{20}, K=2^{219000000}, \ell=109051904\),
\(z=2^\ell,\ L=\ln z\). The wheel modulus \(m\) has all
primes through \(W\) and no others. Write \(V=\varphi(m)/m\)
and use the [computed endpoints](prime_norm_window_sampler_log.md)
\(V_-=.04049846092781,\ V_+=.04049846092782\).
There are 300 rows of 32,767 slots. All estimates of prime
supply use Dirichlet GRH. The twist estimate below uses its
Riemann hypothesis consequence.

For stride \(s=13\) or 26 let \(R=\ell/s\). Draw **one** uniform
\(U\in[0,1)\) independently on each row and use
\[
 a(n)=\frac1R\sum_{d\mid n,\ d\le z}\mu(d)
          \left\lfloor \frac{\ln(z/d)}{s\ln 2}+U\right\rfloor .
 \tag{1}
\]
Every prime has score one. Use the signed root, orientation,
contrasts and final check of the admission schedule, including
its independent row order, abort on overflow, three primary
proof attempts, separate replay, reserve days and execution
allowances. The arithmetic word has modulus \(4R\).
The following net discovery probabilities are conditional on
timely acquisition and the proof and supply assumptions.

| Stride | \(R\) | Word bits | Aggregate error | Admitted cap | Bit replies | Net floor |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 13 | 8,388,608 | 25 | 1/32 | 32 | 844 | .50477975 |
| 26 | 4,194,304 | 24 | 1/512 | 48 | 1,116 | .50299455 |

The same completed approximate root gives the orientation as
well as admission. With that reuse the two plans need at most
812 or 1,068 signed sums. After the optional initial screen
the budget is 7,199,776.88 seconds including all unpriced
steps. This allows 8,866 or 6,741 whole seconds per signed sum
on average. A literal expansion into separate unweighted prefix
calls has 1.057 or 1.607 milliseconds per call. Splitting each
contrast into two simple intervals gives 1,292 or 1,788 intervals
and 0.664 or 0.960 milliseconds per prefix. A joint computation
may share work across all these thresholds.

## One leading word

Write \(sU=j+\theta\), \(0\le\theta<1\). For an odd index
\(d=2^e t,\ 1\le t<2\), the magnitude in (1) is
\[
 R-\lfloor e/s\rfloor-[e\bmod s>j]
       -[e\bmod s=j][t>2^\theta].
\]
Equivalently it counts the inclusive thresholds
\(d\le 2^\theta 2^{j+ks}\), \(0\le k<R\). If
\(T=\lfloor 2^\theta 2^{j+(R-1)s}\rfloor\), it counts the
nonnegative integers \(k\) with \(d\,2^{sk}\le T\). Thus for
a signed mask \(\epsilon_i\) the integer answer is the single sum
\[
 \sum_{\substack{h\le T\\s\mid v_2(h)}}\!
       \mu(h_{\rm odd})\sum_i\epsilon_i
                [h\mid 2^{\ell} n_i]\pmod{4R}.
\]
The dyadic extension only describes the arithmetic. One can
test the odd part on the original row. This transformation
uses no index-specific rounding seed.

Use \(U'=\lfloor2^{96}U\rfloor/2^{96}\) and recompute \(j,\theta\)
from \(U'\). Enclose \(2^{63+\theta}\) with 192-bit intervals
and round its lower endpoint down to \(A\), checking
\(0\le 2^{63+\theta}-A<2\). The lower bound can be clamped to
\(2^{63}\) and the upper to \(2^{64}\). The 64-bit word \(A\)
replaces \(2^\theta\) by \(A/2^{63}\). For a longer odd index,
equality of its leading 64 bits with \(A\) forces a strictly
larger significand because the discarded tail is nonzero.
For a shorter index compare after zero padding. Use the same
leading word at every cut.

The effective shift only decreases and its decrease is at most
\(\Delta=2^{-96}+2/(s\,2^{63}\ln2)\). For any fixed \(d\)
the probability of crossing an integer boundary is at most
\(\Delta\). A unit index \(d\) coprime to \(m\) is active
at a specified slot with probability at most \(1/d+1/K\),
independently of this shift. By the
[coprime harmonic bound](prime_norm_window_sampler_stair.md)
a union bound over all positions costs at most
\[
  9830100\,\Delta\,[V_+(L+251)+z/K].
\]
The two debits are below \(7.242\cdot10^{-7}\) and
\(3.621\cdot10^{-7}\). Even a single changed contribution
anywhere is charged as a failure, covering every later query.
Total packed randomness is 219,005,013 bytes for eight starting
coefficients, the row order, sign masks and threshold words.

## Controlling the shared rounding error

The crucial issue is dependence between every pair of
coefficients. We use a uniform bound on oscillatory sums
before averaging over the single shift.

### A twist estimate

For \(k\ge1\) put
\[
 t=\frac{2\pi k}{s\ln2},\quad l=\ln W,\quad a=l+4\ln k,\quad
 c=V_+e^\gamma(1+1/(2l^2)),\qquad
 J(a)=\frac{(a^2+4a+8)e^{-a/2}}{4\pi}.
\]
For every \(X\ge1\),
\[
 \left|\sum_{d\le X,\ (d,m)=1}\frac{\mu(d)}{d^{1-it}}\right|
 \le C(k)=c\left[
 a+\frac{3.4}{t}+\frac{2}{at^2}
 +\left(t+3+\frac{2t+3}{at}\right)J(a)\right].             \tag{2}
\]

To prove this, use the RH inequality
\(|\vartheta(x)-x|\le\sqrt x\ln^2 x/(8\pi)\) for \(x\ge599\)
from [Schoenfeld, Theorem 10 and Corollary 1](https://doi.org/10.1090/S0025-5718-1976-0457374-X).
For \(l\le v\le w\), partial summation of
\(x^{-1+it}/\ln x\) gives
\[
 \sum_{v<\ln p\le w}p^{-1+it}
   =\int_v^w e^{itq}\frac{dq}{q}+O_*(F_t(v)),\qquad
 F_t(v)=\frac{(t+3)(v+2)e^{-v/2}}{4\pi}.
\]
Here \(O_*\) denotes an absolute upper bound with constant one.
The two endpoints cost at most \(2v e^{-v/2}/(8\pi)\).
The derivative integral costs at most
\((t+2)(2v+4)e^{-v/2}/(8\pi)\).

Throughout the proof \(r\) denotes squarefree integers coprime
to \(m\), including 1. Write \(v_r=\max(a,\ln P^+(r))\) with
\(P^+(1)=1\) and \(P^+\) the largest prime. For \(v\ge a\),
\[
 D(v)=\sum_{v_r\le v}\frac1r
    =\prod_{W<p\le e^v}(1+1/p)\le cv,\qquad
 \sum_{v_r\le v}\frac{\ln r}{r}\le1.006cv^2.
\]
The first follows from the [prime product inequality](quadratic_line_radius_strip_square_budget.md).
For the second, mark each prime in the product to obtain
\(D(v)\sum\ln p/(p+1)\), then use the
[log-product integral](prime_norm_window_sampler_resonant.md)
with \(1+2/(2l^2-1)<1.006\). Consequently
\[
 \sum_r v_r^{-2}/r\le 2c/a,\qquad
 \sum_r F_t(v_r)/r\le c(t+3)J(a)
\]
by integrating the decreasing functions against \(D\).

The terms with all primes through \(e^a\) cost at most \(ca\).
Split off the largest prime of every remaining term as \(d=rp\).
For \(u=\ln X\) its logarithmic limits are \(v_r<\ln p\le
w_r=u-\ln r\). Empty intervals contribute zero. Replace the
prime sum by the integral above with total error
\(c(t+3)J(a)\). Define
\[
 H_t(v)=\int_0^\infty\frac{e^{-vz}}{z-it}\,dz .
\]
Then \(|H_t(v)|\le1/(tv)\), \(|H'_t(v)|\le1/(tv^2)\), and
differentiating \(e^{itv}H_t(v)\) gives \(-e^{itv}/v\).
The integral therefore has exact endpoints
\(e^{itv_r}H_t(v_r)-e^{itw_r}H_t(w_r)\).

The upper endpoints cost at most \(2.4c/t\). Indeed
\[
 \sum_{w_r\ge v_r}\frac1{rw_r}
 \le c+\int_a^u\frac{\min(cv,1.006cv^2/(u-v))}{v^2}\,dv
 \le c[1+2.006\ln2].
\]
For \(u\ge a\) expand \(1/w_r=1/u+\int_{w_r}^u dv/v^2\).
In the integrand \(v_r\le v\) and \(\ln r\ge u-v\).
Use the marked sum up to \(u/2\) and \(D(v)\) above that.
At \(u<a\) there are no such terms.

Lower endpoints with \(v_r=a\) cost at most \(c/t\).
For the rest write \(r=hq\), where \(q\) is now the
largest prime of \(r\). Its interval is
\(v_h<\ln q\le(u-\ln h)/2\). The phase includes \(q^{it}\)
from \(r\) and a second \(q^{it}\) from the endpoint.
At fixed \(h\), sum \(q^{-1+2it}H_t(\ln q)\).
The prime approximation has error at most
\(F_{2t}(v_h)/(tv_h)\) since the endpoint bound on \(H_t\)
plus its integrated derivative bound is at most \(1/(tv_h)\).
The remaining oscillatory integral has absolute value at most
\(1/(t^2v_h^2)\) by one integration by parts using
\(|(H_t(v)/v)'|\le2/(tv^3)\). Sum over \(h\) using the
two decreasing-function estimates. This proves (2).

### The zero frequency and the average score

Let \(b\) range over squarefree integers through \(z\)
coprime to \(m\). A primitive frequency of denominator \(b\)
for a divisor score with coefficients \(u_d\) has coefficient
\(t_b=\sum_{b\mid d}u_d/d\). Use squared norm
\(\|t\|^2=\sum_b\varphi(b)|t_b|^2\). Every score with
\(u_1=1\) has \(\sum_b\mu(b)t_b=1\), so its minimum norm
projection is \(P_b=\mu(b)/(G\varphi(b))\) with
\(G=\sum_b1/\varphi(b)\). By the
[projection and support estimates](prime_norm_window_sampler_stair.md),
\[
 VL\le G\le VLg,\qquad g=e^{1/W}(1+251/L).
\]
The [harmonic Möbius vector](prime_norm_window_sampler_implicit.md)
\(t^H\) for coefficients \(\mu(d)H_{z/d}/H_z\) has
\(\|t^H\|^2\le1/(VL)\). All slot gaps are below \(W\).
Conditioning on a prime at another slot therefore adds no
new prime support to the wheel.

At \(X=z/b,\ M=mb\), let
\(M_0=\sum_{r\le X,(r,M)=1}\mu(r)/r\).
Both \(|M_0|\) and the fraction of integers through \(X\)
coprime to \(M\), with denominator \(X\), are bounded by
\(h(X)=.041\) for \(X\ge 2^{4096}\) and by one below that.

* The sum of \(\mu(r)\lfloor X/r\rfloor\) over these \(r\)
  counts integers supported on the primes of \(M\).
  The other terms in \(X M_0\) have absolute sum at most
  the count of coprime integers. For the universal bound,
  separate \(r=1\), contributing \(\{X\}\) to this remainder.
  Coprime integers above one are disjoint from the supported
  integers, proving \(|M_0|\le1\).
* For large \(X\), order-40 Bonferroni on primes through \(W\)
  bounds the coprime fraction by
  \(V_++(-\ln V_-)^{41}/41!+2^{800}/X\).
  Each subset gives a distinct integer through \(W^{40}\).
  Bound the supported fraction by
  \(X^{\sigma-1}\prod_{p\mid M}(1-p^{-\sigma})^{-1}\)
  for \(\sigma=39/40\). The log product is at most
  \(W^{1-\sigma}(1-\ln V_-)/\sigma+
    \ell/(20(W^\sigma-1))<14\).
  This uses \(p^\sigma-1\ge\sigma p^{\sigma-1}(p-1)\),
  the bound \(\sum_{p\le W}1/(p-1)\le1-\ln V_-\)
  and at most \(\ell/20\) extra primes. The two fractions
  sum to less than .041.

The lower bound on \(G\) at \(z/2^{4096}\) gives
\[
 \sum_b h(z/b)^2/\varphi(b)\le VL\,h_*^2,\qquad
 h_*^2=.041^2g+g-1+4096/\ell .
\]
Averaging (1) gives coefficients \(\mu(d)\ln(z/d)/L\).
At primitive denominator \(b\), replacing \(H_{X/r}\)
by \(\ln(X/r)\) after scaling the harmonic vector by \(H_z/L\)
costs at most \((1+\gamma)h(X)/(bL)\). The constant
\(\gamma\) multiplies \(M_0\), while
\(|H_{X/r}-\ln(X/r)-\gamma|\le r/X\) charges the coprime count.
Thus in units of \(1/\sqrt{VL}\) the mean vector has distance
from \(P\) at most
\[
 D=(1+1/L)\sqrt{1-1/g}+1/L+(1+\gamma)V_+h_*<.004719.
\]
Its squared norm costs \(1+D^2\) in squared units by orthogonality.

### Variance with common randomness

For \(k\ne0\) the Fourier coefficient of \(\lfloor v+U\rfloor\)
as a function of the shared shift is
\((e^{2\pi i k v}-1)/(2\pi i k)\). The subtraction is essential.
At \(b\) the first term uses (2) with the primes in \(b\)
removed. This costs at most \(b/\varphi(b)\) by convolution
with integers supported on \(b\), as seen by multiplying
the two Möbius series. The subtractive term uses \(M_0\).
Apply Parseval in the shift and the triangle inequality
between the two parts in the joint squared norm over \(b,k\).
In the same squared units the variance costs at most
\[
 B=(V_+s\ln2)^2
     \left(\sqrt{g\sum_{k\ge1}\frac{C(k)^2}{2\pi^2 k^2}}
                         +h_*/\sqrt{12}\right)^2 .
\]
For \(k\ge N=2048\), \(C(k)\le C(N)+4c\ln(k/N)\).
All terms of \(C/c-a\) decrease, including \(kJ(a)\)
whose logarithmic derivative in \(k\) on a log scale is
at most \(8/l-1<0\). Integrating the decreasing squared
envelope divided by \(k^2\) bounds its tail after \(N\)
by \((C(N)^2+8cC(N)+32c^2)/N\).

The [line Gram argument](prime_norm_window_sampler_bulk.md)
now bounds the unconditional slot second moment and the one
conditional on any other prime slot by
\[
         u=(1+2^{-122})(1+D^2+B)/(V_-L).
\]
In the two plans \(B<.024769,.142114\) respectively,
and \(u<3.347635\cdot10^{-7},3.730960\cdot10^{-7}\).
Use these in the [admission proof](prime_norm_window_sampler_admission.md)
with quartic pairs \((10,18)\) and \((11,18)\). Gross
floors are .51102016 and .50539313. Overflow costs less
than .00413768 and .00029623. Deduct the finite-grid errors,
\(10^{-9}\) tape debit and \(.002102+2^{-60}\) for execution.
The slot proof and independent replay remain deterministic.

## Computing a row on reduced inputs

In the Dirichlet convolution ring through the sole cutoff
\(T\), let \(C(d)=[(d,m)=1]\), \(\delta\) be its ring unit
and \(M\) the coefficients of \(C^{-1}\) through
\(\lfloor\sqrt T\rfloor\), zero above. Then
\((\delta-M*C)^2=0\) since every retained nonzero index
in its base exceeds \(\sqrt T\). Thus \(C^{-1}=2M-M*M*C\).
The pilot applies this to the signed functional, evaluating
the geometric multiplicity from the exponent and leading
word. Each term counts the signed slots on a clipped progression
by the [two floor sums](prime_norm_window_sampler_fold.md).
The wheel limits the inverse support. The actual row step
may be zero or have extra prime support.

| Slot spacing in wheel units | Cutoff | Inverse limit | Signed evaluations | CPU seconds | Residue | Root |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | 3,869 | 62 | 3,447 | .00157 | 1 | 0 |
| 5 | 3,869 | 62 | 3,447 | .00724 | 13 | 1 |
| 1 | 63,785 | 252 | 83,162 | .11510 | 9 | 1 |
| 1 | 255,833 | 505 | 392,411 | .42718 | 37 | 0 |

A separate direct cumulative sieve verified all four
32,767-position sums. It ran outside the timings.
A first variance check failed because it omitted the
subtraction in the shared floor's Fourier coefficient.
With the correction, all 28 continuous-shift checks passed.
In six controls even the first 256 harmonic pairs of the
uncorrected sum exceeded the true variance. There were
1,080 odd-index boundary checks, including discarded nonzero
tails. An independent scalar audit reproduced both net floors.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_sampler_dither.py
~~~
