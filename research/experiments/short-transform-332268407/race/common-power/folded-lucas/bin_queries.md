# Can a small number of quantum memory reads predict the root bin?

For the [root-bin screen](bin_signal.md), even **2,595,255 quantum
reads of aligned 64-bit words** in a square residue leave an absolute
prediction advantage below \(2^{-41}\) on a prime. The 1% coverage,
95% precision target needs an advantage above 0.0094. A read may use
a superposition of addresses and all processing between reads is free.

| Quantum reads at most | Addressed unit | Advantage below |
| ---: | --- | ---: |
| 83,000,000 | One bit | \(2^{-39}\) |
| 2,595,254 | One aligned 64-bit word | \(2^{-85}\) |
| 2,595,255 | One aligned 64-bit word | \(2^{-41}\) |

These bounds price access to a particular representation. A full scan,
a wider arithmetic operation or a different primality test requires its
own cost analysis. In particular the query count measures total accesses.
It gives no lower bound of millions of qubits.

## Distribution and oracle

Fix a prime \(p=k2^m-1\) from the [Riesel list](paired_band.md),
\(m=332192808\), and \(K=256\) or \(65536\). Choose \(t\) uniformly
modulo \(p\). The input is the ordinary binary expansion of
\(x=At^2+D\bmod p\) for fixed \(A\ne0\bmod p,D\). Predict
\(B(t)=\lfloor 2K\min(t,p-t)/p\rfloor\), with an option to abstain.
For coverage \(c\) and conditional precision \(\rho\), the advantage is
\[
 \Delta=|\Pr(\text{correct})-c/K|=c|\rho-1/K|
\]
when \(c>0\), and zero otherwise. Independent random coins and advice
depending on the modulus are allowed. The algorithm gets the top bits
for free. Its only access to the remaining \(L=\lfloor m/w\rfloor\)
aligned words of width \(w\) is by XOR of a selected word into a register.
The value of \(t\) and the input-generating seed stay with the scorer.

## The low-degree part of the signal

On the grid \(0,\ldots,p\) use uniform expectation and sum over the \(K\)
components in the inner product. Put
\[
 f_j(t)={\bf1}_{B(t)=j}-1/K,\qquad
 F_j(x)=\sum_{t:\ At^2+D=x\bmod p}f_j(t)
\]
for \(x<p\), and set \(F(p)=0\). The extra label makes the \(L\)
words independent and uniform under the grid measure. We have
\(\|F\|_2^2\le2\), since each label has at most two preimages and
\(\sum_j f_j(t)^2=1-1/K\).

Let \(P_j(x)\) be the probability of returning \(j\), including on
the dummy input. Then \(\|P\|_2^2\le1\) and
\(\Delta=(1+1/p)|\langle F,P\rangle|\). Each XOR query has matrix
entries linear in the indicators of individual word values. Amplitudes
after \(q\) queries have degree at most \(q\) in these indicators.
Deferring measurements and summing squared magnitudes gives degree
at most \(d=2q\) for \(P\). Thus its Walsh expansion uses at most
\(d\) distinct low words per term, with arbitrary high-bit dependence.

Let \(T_r\) average over redrawing \(r\) uniformly selected distinct
low words. A Walsh character supported on \(a\) low words has eigenvalue
\(\binom{L-a}{r}/\binom Lr\), the chance of missing its support. These
eigenvalues are nonnegative and decrease with \(a\). Orthogonal
projection and Cauchy–Schwarz therefore give, for \(r\le L-d\),
\[
 \Delta^2\le(1+1/p)^2
 \frac{\binom Lr}{\binom{L-d}r}\langle F,T_r F\rangle.                 \tag{1}
\]

## Estimating the effect of redrawing words

For each fixed selection let \(b=wr\le192808\). Leaving the selected
bits identical contributes at most \(2\cdot2^{-b}\). For two distinct
patterns \(u,v\), changing \(u\) to \(v\) shifts the label by a
constant integer \(\delta\) with \(0<|\delta|<2^m\). Restrict \(x\) to
the original pattern \(u\). For \(x,x+\delta<p\), the term in the
correlation for bin \(j\) is obtained by summing
\[
 {\bf1}_{u}(At^2+D\bmod p) f_j(t) f_j(y),\qquad
 y^2-t^2=\delta/A .
\]
The pattern makes the shift legal on the padded grid. If the new
label is \(p\), discard the term for \(x=p-\delta\) when present,
at a cost of at most \(4/(p+1)\) per bin after normalization.

Expand the three functions in additive Fourier series modulo \(p\).
The pattern costs at most \(2^{29b}\) in Fourier absolute sum by the
[dilated interval estimate](power_readout.md#fourth-moment-across-frequencies)
applied to each bit. Each \(f_j\) costs at most \(2^{31}\), since a
bin is a union of two intervals. Its mean has magnitude at most \(2/p\).
The constant frequency triple thus contributes at most \(4/p^2\).

For other frequencies write \(s=y-t\ne0\) and \(y+t=\delta/(As)\).
The phase is a combination of \(s^2,s,s^{-1},s^{-2}\) and a constant.
The quadratic coefficient forces the input frequency to vanish if
the phase is constant. Then the two linear coefficients force both
bin frequencies to vanish. The [elementary eighth-moment bound](bit_spectrum.md#a-cancellation-estimate-without-an-arithmetic-conjecture)
therefore bounds every nonconstant sum by \(4p^{7/8}\). Summing the
\(K\) bins and the fewer than \(2^{2b}\) ordered distinct pattern pairs
with weight \(2^{-b}\) bounds the total absolute off-diagonal contribution by
\[
 2^b K\left(4/p^2+4/(p+1)+2^{29b+62}\,4p^{-1/8}\right)
 \le 2^{30b+82}p^{-1/8}<2^{-35000000}.
\]
This proves the estimate for every choice of words and hence for \(T_r\).

## Numerical checks

In (1) replace \((1+1/p)^2\langle F,T_rF\rangle\) by
\(2.01\cdot2^{-wr}\). With 64-bit reads \(L=5190512\), take \(r=L-2q\)
equal to four or two. For the bit row choose \(r=L-2d=192808\).
The product of \(2^{-r}\) with the binomial ratio in (1) is at most
\[
 \prod_{j=0}^{r-1}\left(1-\frac{r-j}{2(L-d-j)}\right)
 \le \exp\left(-\frac{r(r+1)}{4(L-d)}\right).
\]
The last exponent has magnitude above 55.92. These estimates use the
ideal uniform-root model. The [shared sampler](crt_cost.md) changes
each event probability by less than \(2^{-160}\) when supplied uniform
seeds. The numerical margins cover this error.

The [replay](bin_queries.py) compares sums over literal erased-word
fibers to a Walsh transform of the full vector table. It checks 780
bounds across four primes, including affine shifts, leftover bits,
abstention-compatible centering and the padded endpoint. An independent
enumeration checked another 408 cases. The target inequalities use
integer and rational arithmetic.

    rtk proxy nice -n 19 python3 -B bin_queries.py
