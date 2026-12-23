# How much information would identify a prime on the screened grid?

For **4,235,304** of the 4,788,525 surviving positions, a signed
64-bit entry of the [polynomial norm table](grid_parallel_pellnormread.md)
would determine primality. The [replay](grid_parallel_pellnormsingle.py)
reproduced that set in about 0.8 CPU seconds after restoring the previous
mask. This measures selection only. **Zero prize-size entries were
computed.** Producing them by explicit polynomial multiplication is
prohibitively expensive.

The original reduced grids had 208 positions. The rule applied to 181
of them with 51 prime occurrences. These include repeated integers at
different grid widths. The 112 distinct integers included 32 primes.
On a fresh grid at \(m=13,\ A=256\), restricting to integers above
393,217 added 38 eligible cases and nine primes. All **150 distinct
decisions** agreed with FLINT, including **41 primes**. The longer rule
also passed on all 121 new integers, including 25 primes. The reduced
experiments check arithmetic. The large-grid error bounds below use
the target exponent.

## One entry and a candidate-specific threshold

Use \(m=332192807,\ Q=2^m,\ A=2^{28},\ U=2^{62},\ s=146812181\).
Let \(r=2+3t\) for \(0\le t<2^{26}\), and write \(I_r\) for the
primality indicator of \(1+rQ\). Use the signed entry at index
\(-sr\bmod 2A\), changing the sign when the index is at least A.
Set
\[
 D_r=\frac{4r^2 B_{-sr}}{3U}.
\]
The [norm identity](grid_parallel_pellnormread.md#reading-prime-powers-at-signed-indices)
expresses this, up to normalization and rounding, as the sum over
\(k=r+iA\) of
\[
 (-1)^i\left(
 \frac{r^2 b(|1+kQ|)}{(k+1/Q)^2}
 +{\bf1}_{3\mid k}\frac{3r^2 b(|1-kQ/3|)}{(k-3/Q)^2}
 \right).
\]
The second term comes from the substitution \(Y\mapsto Y^{-3}\),
setting the old index to \(-k/3\). Both terms have the same sign.
At \(i=0\) only the first term remains and b equals \(I_r\).
For \(0<|i|\le1024\), all the relevant integers exceed 97 and
the proper-power exclusion applies. Thus a known small divisor
eliminates the corresponding term completely.

Bound the positive aliases by E and the magnitudes of the negative
ones by O. First ignore the shifts \(1/Q, -3/Q\). Within bin j of
128 equal bins on t, take \(x=3(j+1)/(4\cdot128)\ge r/A\).
For each nonzero i the function \(x^2/(i+x)^2\) increases on
\(0<x\le3/4\). Multiply this bound by the coefficients below, round
up in units of \(2^{-24}\), and accumulate even i into E and odd i
into O.

| i modulo 3 | Coefficient | Reason |
|---|---:|---|
| 0 | 1 | The first term can contribute |
| 1 | 4 | Both terms can contribute |
| 2 | 0 | The first integer is divisible by three and the second term is absent |

At \(i=-2,1\), round the unit weight up first. Use coefficient 1
for the first term and 3 for the second only when the corresponding
integer survives all primes through 97. Two calculations verified
each filter on the entire screened grid. The first used inverse
residues of 2 to the power m with a separate test modulo three after
dividing k by three. The second used positive modular powers and
gcd tables for products of small primes.

An integral bound on both tails beyond 1,024 gives
\[
 \frac94\left(\frac4{4096-3}+\frac4{4096+3}\right)
 <0.004394534 .
\]
Rounding one entry adds at most \(2r^2/(3U)\le0.005859375\).
The nonlinear error is below \(40r^2/Q\). The denominator shifts
change each weight by a relative factor bounded in magnitude by
\((1-3/Q)^{-2}-1\). The total unshifted absolute mass including
the center is bounded by \(4r^2\sum_{k\ne0}k^{-2}\), so the combined
shift and nonlinear errors are below \(10^{-8}\). Therefore
\[
 -O-0.011\le D_r-I_r\le E+0.011 .
\]
For \(E+O<0.978\) the intervals are disjoint and the midpoint
\((1+E-O)/2\) separates the two outcomes. With \(H=2^{24}\),
\(E'=HE,\ O'=HO\), the exact comparison for a hit is
\[
 8 r^2 B_{-sr} H > 3U(H+E'-O').
\]
The other 553,221 surviving positions can use the longer decoder.
Failure of the one-entry condition gives no information on their
primality. A hit can be proved independently by base-three Proth
testing and a separate repeat.

## Reproducing the selection

The [screened mask](grid_radial_crowd_transfer.py) covers the original
[Proth grid](proth_eta.md) through at least \(X=2^{34}\) with some
additional divisors verified above X. Each mask is 8 MiB with bit t
at offset t modulo eight, low bit first. The replay rebuilds the
selection in memory and verifies its count and SHA-256 digest.

| Mask | Positions | SHA-256 |
|---|---:|---|
| Screened input | 4,788,525 | 346a2e4fd5b45c663e603dd1f5e0cfb751a995f23d972455bc4e5daaeb92aa1a |
| One entry suffices | 4,235,304 | ebe189d095964514709f70e58411152b86df773340e28427fe609ff011d3ce34 |

## How sensitive is the 50% estimate?

This is a model for whether the selected **list contains a prime**.
Primality of the fixed integers is deterministic. The sieve count
alone provides no lower bound on the presence of a prime.

* Assume **after all selection** that every marginal prime probability
  \(p_i\) lies in \([\ell,h]=[164,201]\cdot10^{-9}\). The
  rough-number reference \(e^\gamma 34/m\) is about \(182.293\cdot10^{-9}\).
  These limits are assumptions about the survivors.
* For any k distinct selected positions through \(k=12\), assume
  their joint probability lies between
  \((1-\binom{k}{2}/(X-k-1))\prod p_i\) and \(\prod p_i\).
  This uses the [shared-residue model](proth_eta.md#checking-the-whole-unmasked-interval).
  Above X the multipliers are distinct and smaller than every
  remaining trial prime. The model assigns each further prime p a
  common uniform nonzero residue with k distinct forbidden values.
  Its joint-to-product ratio is
  \((1-k/(p-1))/(1-1/(p-1))^k\). Summing upper bounds on the losses
  gives the stated allowance.

For \(S=4235304\) use the lower Bonferroni sum through degree 12.
In the independent sum the truncation error is bounded by the
degree-13 term. For the odd positive terms subtract the allowed
joint losses. The independent full union is minimized at \(\ell\).
The resulting conditional lower estimate is
\[
 1-(1-\ell)^S-\frac{(Sh)^{13}}{13!}
 -\sum_{k=3,5,\ldots,11}
 \frac{(Sh)^k\binom{k}{2}}{k!(X-k-1)}
 =0.50072084603917\ldots .
\]
The [interval replay](grid_parallel_pellnormsingle.py) checks this
at 180-bit precision. Lowering the assumed minimum from 164 to
163 per billion drops the bound to **49.8602%**. At 164 per billion
the first count near the crossing is 4,226,507, only 8,797 fewer
than the selection.

## Time budget

The selected outputs would occupy 33,882,432 bytes. A full year
allows **7.446 seconds per entry** including all shared work.
Reserving 1,000 seconds for setup and 2,256,001 seconds apiece for
two proof runs leaves **6.380 seconds per entry** under the
[earlier planning assumption](proth_divisor_order.md). These are
cost targets. There is no measured prize-size extraction rate.
The [fast raw correlation](grid_parallel_pellnormread.md#why-the-fast-overlap-calculation-loses-the-answer)
gives identical values on different prime patterns. Obtaining enough
precision in the oriented norm coefficients without expanding the
input remains open. The timing, independent proof, priority and
publication requirements all enter any assessment of a prize win.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pellnormsingle.py
~~~
