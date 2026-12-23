# How much of a two-frequency measurement is classically reproducible?

In the [two-register Fourier experiment](proth_projection.md), condition
on the measured frequencies \(a,b\) both being units modulo a
[sieved Proth candidate](paired_band.md). This event has probability
above 97.9%. Keep all of \(a\). After seeing it, choose any affine
remapping \(Y=\lambda(a)b+c(a)\bmod n\) with unit slope. Read any
**one circular window of 300,000,000 bits** of the canonical residue
\(Y\), padded to 332,192,839 bits. The window position may depend on
\(a\) too. This includes windows of the nonlinear product \(ab\) and
the ratio \(b/a\).

For every such choice, the resulting joint law is within
\(2^{-3177700}\) in total variation of this classical experiment:
draw a uniform unit \(a\) and an independent uniform residue \(b\),
then make the same choices and measurements. Consequently an arbitrary
decision from these data changes its probability by less than that
amount. This also covers algorithms requiring a result robust to an
absolute error of \(2^{-300000000}\) turns in \(Y/n\), since truncation
to that many binary places is one allowed approximation.

The bound concerns the stated classical readout after measuring the
quantum state. Exact access to both frequencies exposes additional
structure. For example, on unit outcomes \(ab\) is always a square.
Other coherent measurements require their own analysis.
[Independent finite calculations](proth_interference.py)

## Product law on the high-probability branch

Write \(U\) for the units, \(\chi\) for the Jacobi symbol and
\(e_n(w)=\exp(2\pi i w/n)\). The joint probability is
\[
 P(a,b)=\frac{1}{n^2\varphi(n)}
    \left|\sum_{v\in U}\chi(v)e_n(av+b/v)\right|^2.
\]
Each marginal is uniform on all residues by orthogonality and the
injectivity of inversion. For unit \(a\) substitute \(w=av\). The
squared sum depends only on \(T=ab\), and
\[
 \frac1n\left|\sum_{w\in U}\chi(w)e_n(w+T/w)\right|^2
 =\left|\sum_{x^2=T\bmod n} e_n(2x)\right|^2 .
\]
To verify this, expand the square-root constraint by additive
orthogonality with phase \(u(x^2-T)+2x\). If \(u\) is a nonunit,
translation by \(n/\gcd(u,n)\) makes the inner sum zero. For a unit,
completing the square gives the quadratic Gauss factor
\(\chi(u)G_n(1)\), with \(|G_n(1)|=\sqrt n\), times
\(e_n(-uT-u^{-1})\). Set \(w=-u^{-1}\) and take magnitudes.

For \(Q=q^e\parallel n\), let \(\kappa=(n/Q)^{-1}\bmod Q\).
On unit \(T\), the right side factors by CRT. A unit square has
exactly two opposite roots locally, giving local weight
\[
  W_Q(T)=\sum_{x^2=T\bmod Q}(1+e_Q(4\kappa x)),\qquad
  Z_Q=\sum_{T\in U_Q}W_Q(T)=\varphi(Q)+\mu(Q).
\]
Here \(U_Q\) denotes the units modulo \(Q\), and the last exponential
sum equals \(-1\) for \(e=1\) and zero otherwise. Thus
\[
  \Pr(a,b\in U)=\prod_{Q\parallel n}\frac{Z_Q}{Q}
\]
where the product is over maximal prime powers. Given this event,
\(a\) is a uniform unit independent of \(T\). The CRT coordinates
of \(T\) are independent with probabilities \(W_Q/Z_Q\).

Every factor exceeds \(2^{30}\) and the number with multiplicity
is \(\Omega(n)\le11073094\). The marginal union bound therefore
loses at most \(2\Omega(n)/2^{30}<0.021\).

## Comparing the other outcomes with random gcd tests

The local probability of two units is \(1-2/q\) for \(e=1\) and
\(1-1/q\) for \(e\ge2\). For two independent classical residues it
is \((1-1/q)^2\). Subtracting the products by telescoping shows
that the quantum probability of any nonunit exceeds the corresponding
classical probability by at most \(\sum_{q\mid n}1/q^2\), counting
each prime once. A classical zero draw need not give a proper factor,
costing at most \(2/n\) more.

The 7,826,559 survivors are pairwise coprime. A shared prime would
divide the difference of two distinct multipliers \(1+6j<2^{30}\).
For one sweep, the excess in expected nonunit hits over the number
of classical inputs yielding a proper factor is at most
\[
 \sum_{j>2^{30}}\frac1{j^2}+\frac{2\cdot7826559}{2^{332192807}}
 <9.314\cdot10^{-10}.
\]
This comparison counts each input once and allows every quantum
nonunit to count as a hit.

## Fourier coefficients at all conductors

Let \(\Phi(s)=\mathbb E e_n(sT)\) under the joint unit condition,
and \(d=n/\gcd(n,s)\), the additive order of \(s\). We claim
\[
             |\Phi(s)|\le 2.001^{\omega(d)}/\sqrt d,             \tag{1}
\]
where \(\omega\) counts distinct primes. By CRT it is enough to treat
one local frequency \(r=\kappa s\bmod Q\) of order \(q^h>1\).
Its coefficient is
\[
   Z_Q^{-1}\sum_{x\in U_Q} e_Q(r x^2)(1+e_Q(4\kappa x)).
\]

* For \(e=1\), each of the two sums costs at most \(\sqrt q+1\)
  by completing a quadratic sum and deleting zero. Divide by \(q-2\).
* For \(e\ge2\) and \(h=e\), the untwisted sum vanishes by grouping
  lifts under \(x\mapsto x+Q/q\), since \(2rx\) is a unit. In the
  twisted sum the omitted nonunits cancel by the same translation
  because \(2rx+4\kappa\) is a unit there. The complete twisted
  sum has magnitude \(\sqrt Q\). Divide by \(\varphi(Q)\).
* For \(e\ge2\) and \(h<e\), the twisted sum vanishes on all units
  since \(q\mid r\). The untwisted average reduces to the unit
  average at \(q^h\). It vanishes for \(h\ge2\) and is bounded by
  \((\sqrt q+1)/(q-1)\) for \(h=1\).

The largest constant after multiplying by \(q^{h/2}\) is bounded
by \(2(1+2^{-15})/(1-2^{-29})<2.001\). This proves (1).
An affine remapping of \(T\) with unit slope preserves the bound,
since the slope preserves the additive order. Conditional on any
first frequency \(a\), this includes all the stated remappings of
\(b=T/a\).

## A bound for every union of intervals

Suppose a binary decision on such a remapped residue has indicator
\(f\) changing value at most \(K\) times around the cyclic residue
grid. Use normalized additive Fourier coefficients \(\widehat f\).
Group signed nonzero frequencies into shells
\(L\le |s|<2L,\ |s|\le(n-1)/2\) for powers of two \(L\).
The number of indices of order \(d\) in a shell is at most
\(4Ld/n\), by counting nonzero multiples of \(n/d\). Therefore
\[
 \sum_{\rm shell}|\Phi(s)|^2
 \le \frac{4L}{n}\sum_{d\mid n}2.001^{2\omega(d)}
 = \frac{4L}{n}\prod_{q^e\parallel n}(1+2.001^2 e)
 \le\frac{4L}{n}5.01^{\Omega(n)}.
\]

To bound the decision's Fourier energy on the same shell take
\(j=\max(1,\lfloor n/(4L)\rfloor)\). Then
\(1/8\le |s|j/n\le1/2\), so \(|e_n(sj)-1|^2>1/2\).
A shift by \(j\) changes at most \(jK\) indicator entries. Parseval
applied to \(f(x+j)-f(x)\) gives
\[
              \sum_{\rm shell}|\widehat f(s)|^2
               \le 2jK/n\le K/L.
\]
Cauchy–Schwarz on each shell and fewer than \(2^{29}\) shells give
the absolute difference from the uniform decision probability
\[
                 \le 2^{30}\sqrt{K\,5.01^{\Omega(n)}/n}.        \tag{2}
\]
All bounds hold after fixing \(a\) and any independent coins.
The first frequency has the same distribution in both experiments,
so averaging gives the joint bound.

## Why a circular bit window qualifies

Put \(N=332192839,\ m=332192752,\ W=300000000\). Number bits
from zero at the least significant end. A decision can use any
function of the \(W\)-bit window starting at position \(i\).
We may replace \(Y\) by \(z=2^{-j}Y\bmod n\) in (2), as powers
of two are units. Count the number of window changes as \(z\)
runs cyclically through the residues.

* If \(i+W\le m\), take \(j=i+W\). Put
  \(l=\lfloor 2^jz/n\rfloor\). Then \(Y\bmod 2^j=-l\bmod2^j\)
  since \(n\equiv1\bmod2^j\). The \(W\) high bits of this
  \(j\)-bit residue change at most \(2^W\) times in cyclic order.
* If \(m<i+W\le N\), take \(j=0\). The window changes at most
  \(\lceil n/2^i\rceil\le2^{N-i}\le2^{W+87}\) times.
* If \(i+W>N\), take \(j=i+W-N\). The observed bits are the low
  \(j\) bits and all those from \(i\) up. On each interval where
  \(l=\lfloor 2^jz/n\rfloor\) is fixed, \(Y=2^j z-ln\) increases
  in steps of \(2^j\) and the low bits are constant. Across at most
  \(2^j\) such intervals, including transitions between them, there
  are at most \(2^j(1+\lfloor(n-1)/2^i\rfloor)\le 2^j+2^W\)
  changes.

Thus \(K\le2^{300000088}\) suffices throughout. Since \(5.01^3<128\)
and \(n>2^{332192807}\), the negative base-two exponent in (2)
exceeds 3,177,700. For truncating \(Y/n\) directly there are just
\(2^W\) consecutive intervals.

## Checks

On 12 odd moduli including repeated factors, direct two-register
amplitudes matched root-sum weights on 14,912 unit pairs. An
independent CRT transform checked 494 frequency coefficients,
including the zero cases above. The numerical tolerance was
\(10^{-9}\). The replay checked the window partitions and the
Fourier estimates on 398 circular windows, and verified the shell
estimate for all 680 binary masks on grids of sizes 3, 5, 7 and 9.
The large-size exponent checks use rational arithmetic.

    rtk proxy nice -n 19 python3 -B proth_interference.py
