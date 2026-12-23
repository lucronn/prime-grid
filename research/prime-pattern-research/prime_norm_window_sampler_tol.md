# One fixed dyadic staircase for every row and every mask

The [geometric shift](prime_norm_window_sampler_dither.md) can be fixed
at exactly **one half** for all rows. This gives a common set of pure
powers of two, a 24-bit residue and a conditional one-year floor above
**.50159814** with aggregate tolerance \(1/512\). A coarser tolerance
of \(1/256\) still gives a floor above .50010835. This removes the
leading-word comparison and makes the whole arithmetic kernel common
to all 300 rows. Acquisition of its signed sums remains open.

Keep the [cubic rows](prime_norm_window_sampler_cubic.md), Dirichlet
GRH, the [admission decoder](prime_norm_window_sampler_admission.md),
three proof attempts and one independent replay. Put \(R=2^{22}\),
\(\lambda=26\ln2\), \(L=R\lambda\), \(z=e^L=2^{109051904}\).
Use the score
\[
 a(n)=\frac1R\sum_{d\mid n,\ d\le z}\mu(d)
       \left\lfloor\frac{\ln(z/d)}{\lambda}+\frac12\right\rfloor .
\]
For any positive \(d\le z\) the magnitude counts the inclusive
thresholds \(d\le2^{13+26k},\ 0\le k<R\). Equivalently it equals
\(R-\lfloor(\operatorname{bitlength}(d-1)+12)/26\rfloor\)
with zero of length zero. The extended-index form has the single
upper endpoint \(2^{109051891}\). For odd \(d>1\) equality at any
threshold is impossible, so its exponent alone suffices. A prime
always returns exactly one.

| Aggregate tolerance | Admitted cap | Signed sums | Whole seconds per sum | Net floor |
| ---: | ---: | ---: | ---: | ---: |
| 1/512 | 48 | 1,068 | 6,741 | .50159814 |
| 1/256 | 48 | 1,068 | 6,741 | .50010835 |
| 1/512 | 40 | 940 | 7,659 | .50100434 |
| 1/512 | 36 | 876 | 8,218 | .50012680 |

Reuse the completed root for orientation. Rounding a completed
24-bit residue to its nearest multiple of \(2^{15}\) leaves nine
bits and incurs error at most \(2^{14}/R=1/256\). The tighter
setting keeps ten bits. The table assumes every acquisition,
reduction and handoff fits the 7,199,776.88 seconds left after
the optional first screen and the earlier calendar reserves.
Changing the shift from row to row would preclude sharing a single
fixed threshold table. The remaining number of formal cuts is
4,194,304 per sum.

## From a fixed shift to an integral over denominators

Use \(m,W,V,V_-,V_+,C(k),c\) from the [twist and projection
bounds](prime_norm_window_sampler_dither.md). Write
\(B(t)=\lfloor t+1/2\rfloor-t\), a periodic function of mean zero.
Let
\[
 J(x)=\sum_{r\le e^x,\ (r,m)=1}\frac{\mu(r)}r
                         B((x-\ln r)/\lambda).
\]
Write \(J_b\) for the same sum with \(mb\) replacing \(m\).
At squarefree primitive denominator \(b\) coprime to \(m\), the
coefficient **difference** between the fixed score and the
unrounded logarithmic score is
\(\mu(b)J_b(L-\ln b)/(bR)\). Other denominators contribute zero.

The extra restriction in \(J_b\) can be removed exactly by
convolving with the reciprocal weights of integers supported on
\(b\). At each prime of \(b\) the two local series are inverses.
Cauchy with weights \(1/h\), whose sum over \(h\mid b^\infty\)
is \(b/\varphi(b)\), gives
\[
 \begin{aligned}
 J_b(x)&=\sum_{h\mid b^\infty}J(x-\ln h)/h,\\
 \sum_b\frac{\varphi(b)}{b^2}|J_b(L-\ln b)|^2
 &\le\sum_{n\le z,\ (n,m)=1}\frac{|J(L-\ln n)|^2}{n}.
 \end{aligned}
\]
Each \(n=bh\) on the right occurs once by choosing \(b\) to be the
product of its distinct prime divisors. This step permits averaging
over the log coordinate of the denominator while keeping the shift
fixed.

## A centered cell

Define \(M(X)=\sum_{r\le X,(r,m)=1}\mu(r)/r\). The earlier
[zero-mode argument](prime_norm_window_sampler_dither.md) gives
\(|M(X)|\le1\). We use a sharper bound **.018** for \(X\ge2^{4096}\).
Order-20 Bonferroni over the wheel primes bounds the count of
coprime integers in any interval of length \(Y\) by
\[
 A Y+2^{400},\qquad A=V_++(-\ln V_-)^{21}/21!.
\]
Indeed the discarded product error is bounded by the sum over
21 distinct primes, and the retained products are distinct integers
through \(W^{20}\).

In \(XM(X)\) the floor terms count integers supported on \(m\),
a fraction at most \(\exp(14)X^{-1/40}\) as before. Bound the
remaining terms with \(\{X/r\}\). For \(r\le X/65\) use one.
On each of the other 64 intervals \(X/(j+1)<r\le X/j\), the
fractional part decreases from one to zero. Integrate its
superlevel intervals using the count bound. After division by
\(X\) the fractional terms cost at most
\[
 A\left(\frac1{65}+\ln65+1-H_{65}\right)+65\cdot2^{400}/X .
\]
Together with the supported fraction this is below .018.

Write \(x=(j+t)\lambda\), \(-1/2\le t<1/2\), and freeze the
upper limit of \(J\) at \(e^{j\lambda}\), retaining the phase
at \(x\). Call this periodic sum \(F_j(t)\). Since indices
between the two endpoints have zero rounded integer term,
\[
 J(x)-F_j(t)=-\int_0^t
        [M(e^{(j+v)\lambda})-M(e^{j\lambda})]\,dv .
\]
This holds with either sign of \(t\). The RMS difference on a
whole cell is at most \(h/\sqrt3\) if \(|M|\le h\) throughout.
Use \(h=.018\) for \(j\ge159\) and one earlier.

The nonconstant Fourier coefficients of \(B\) have absolute
value \(1/(2\pi|k|)\). The frozen set and the earlier uniform
twist estimate therefore give
\[
 \int_{-1/2}^{1/2}|F_j(t)|^2\,dt
 \le S=\sum_{k\ge1}\frac{C(k)^2}{2\pi^2 k^2}<.25454948 .
\]
Here the centered periodic function has no constant mode. Integrate
over all cells intersecting \([0,L]\), enlarging the two half cells
to whole cells. At most \(R\) cells use the small bound and 159 use
the large bound. Hence
\[
 I=\int_0^L |J(x)|^2\,dx
 \le L\left[(\sqrt S+.018/\sqrt3)^2+
             (159/R)(\sqrt S+1/\sqrt3)^2\right].
\]

## Controlling individual endpoints and the sampling error

For \(0\le x\le L\) average the tooth in \(J\) over forward phase
increments from zero to \(1/N\), \(N=2^{26}\), keeping the set of
indices fixed. The smoothed Fourier coefficients contract by at
most \(\min(1,N/(\pi |k|))\). Use
\(C(k)\le C(1)+4c\ln k\) from the twist proof. With \(l=\ln N\)
the smoothed sum has magnitude at most
\[
 H=\frac{C(1)(1+l)+4c(l^2/2+1)}\pi+
         \frac{C(1)+4c(l+1)}{\pi^2}.
\]
The second term integrates the tail beyond \(N\). The linear
slope changes the sum by at most \(P/(2N)\), where
\(P=V_+(L+251)\) bounds the total reciprocal mass. A jump requires
\(r\) in one of at most \(R+1\) intervals \((a,a e^{\lambda/N}]\).
Even using every integer each such interval costs at most
\(\lambda/N+1/a\) in reciprocal mass by separating the first
integer. The smallest contributing lower endpoint is at least
\(e^{-\lambda/N}\), and consecutive endpoints differ by a factor
\(e^\lambda\). Thus
\[
 |J(x)|\le U=H+\frac P{2N}+(R+1)\lambda/N+
                 \frac{e^{\lambda/N}}{1-e^{-\lambda}}<28.83.
\]

For \(n<2^{480}\) bound the reciprocal sum by the wheel-restricted
Euler product \(c\cdot480\ln2\). Above that point set
\(f(y)=|J(L-\ln y)|^2/y\). The variation of each tooth, including
its support boundary, is at most \(2R+2\). Therefore
\[
 \sup f+\operatorname{Var} f
 \le 2^{-480}\left(2U^2+2U(2R+2)P\right).
\]
Apply the interval count bound to every superlevel component of
\(f\) and integrate over levels. The integrated component count
is at most \(\sup f+\operatorname{Var}f\), by charging each
additional crossing to a variation of the function. The weighted
sum over all denominators is bounded by
\[
 T=c(480\ln2)U^2 + A I +
       2^{-80}\left(2U^2+2U(2R+2)P\right).
\]
The last term is below \(1.23\cdot10^{-9}\) and
\(T/(V_- L)<.27172121\).

## Moment and checks

In units of \(1/\sqrt{VL}\), the rounding residual has norm at
most \(V_+\lambda\sqrt{T/(V_-L)}<.38045132\). Add the prior
logarithmic projection residual \(D<.004719\) by triangle
inequality. Both scores still have unit coefficient at index one,
so the residual is orthogonal to the minimum-norm projection.
The [line Gram bound](prime_norm_window_sampler_bulk.md) gives a
second moment, also conditional on a prime at any different slot,
of at most
\[
 u=\frac{(1+2^{-122})
                [1+(D+V_+\lambda\sqrt{T/(V_-L)})^2]}{V_-L}
 <3.751279\cdot10^{-7}.
\]
The [replay](prime_norm_window_sampler_tol.py) uses the existing
degree-four order certificate and admission overflow roots
\(11,12,18,19\), and charges the tape and execution debits.
The initial .041 zero-mode estimate gave .49990743 at cap 48
and tolerance \(1/512\). The fractional-part bound above is
needed for the reported improvement.

The 192-bit replay checks 54 exact dyadic boundary cases,
1,920 rational frozen-cell identities and 32 restricted
convolutions on finite synthetic alphabets. Three runs including
the initial bound used 1.46 CPU seconds and 1.72 summed wall
seconds with peak RSS 73,203,712 bytes.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_sampler_tol.py
~~~
