# Complete periods and the new-band discrepancy

## Protocol · December 20, 2026

The [new prime band](prime_norm_window_wheel_unitband.md)
removed fewer candidates than the conventional product
predicted. Try the exact coprime full-period probability
at each prime and compare products of the resulting
miss probabilities. This uses the discrepancy already
observed. Freeze predictions for a subsequent check
with additional strata before counting them.

1. For each odd prime \(p\ne5\) put \(D=\mathrm{ord}_p(2)\)
   and \(E=\mathrm{ord}(t^2)\), \(t^2=t+1\), in the
   field of degree at most two. Derive branch compatibility,
   overlap and the exact gcd correction. Independently
   validate the entire density by enumeration for every
   \(7\le p\le127\) with \(\mathrm{lcm}(48,D,E)\le768\).
   Include every permitted \(r\bmod4,\ m\bmod6\),
   both divisibilities by three of \(r\), and both
   values \(\lambda=(2/(mR))\) where \(R\) is the odd
   part of \(r\). Require every rational count to match
   and verify the character partition suggested by the
   prime-researcher agent. Include inert primes, overlaps
   and counterexamples to ignoring the gcd correction.
2. On all TF17 to TF18 primes compare the conventional
   product, the full-period product without coprimality
   and the exact one-prime coprime probabilities combined
   by the same product. Credit a local explanation
   if both parity errors are under 2% relative and both
   improve on the conventional error. Record the effect
   of removing content and the single-prime masses.
   No fitting. Distinguish exact marginal arithmetic
   from the independence approximation.
3. Forecast all eight strata by exponent parity,
   \(3\mid r\) and \(\lambda\) on the same band without
   seeing the stratum counts. Freeze the same eight
   predictions for TF18 to TF19. Include an estimate
   of the impact of the maximum modeled hazard
   difference on equal-size queues at the next depth.
   Do not equate a low small-prime hazard with high
   terminal prime yield. Leave the previous matched
   prices and leading projection in force.
4. One low-priority M4 thread with a goal of four CPU
   seconds for the first replay. Use small primes only.
   No production labels, GPU, cloud or training.

### Revision after the first run

The original grid covered 1,248 rational comparisons
but no coprime overlap or active eighth-root partition.
A small period scan identified \(p=241,449\) for the
character split and \(p=73\) for the inert overlap.
Add both split primes to the full grid. At \(73\)
enumerate the full \(5,328\)-period box by first
grouping exponents by their residue \(2^r\), with
exact denominators from the coprime population.
The first inert mass disagreed with the agent by
\(1.39\cdot10^{-10}\) for odd exponents. The trial
prime table through 730 suffices for each of \(D,E\),
but their product can leave two large primes that
the routine treats as one. Compute the two coprime
overlap denominator factors separately. Keep the
original thresholds and compare both bands after
correction.

## Local law

Set \(r=r_0+4i,\ m=m_0+6j\), with \(r_0=1,2,3\),
\(m_0=\pm1\). Write \(\sigma=\nu_2(r)\), \(R=r/2^\sigma\),
\(x=\nu_2(D),y=\nu_2(E),a=\nu_3(D),b=\nu_3(E)\).
Use \(D_0=D/2^x,E_0=E/2^y\) and
\[
 J=\mathrm{lcm}\big(D/\gcd(D,4),E/\gcd(E,6)\big),
 \qquad B(H)=H\prod_{\ell\mid H,\ \ell\ {\rm prime},\ \ell\ge5}
 (1+1/\ell).
\]
A full period here includes the prescribed residues
and the common prime factors of the two exponents.
In increasing boxes the additional condition
\(\gcd(r,m)=1\) produces the same marginal as
excluding common primes in that period. Indeed,
any fixed further set of primes cancels by CRT.
For comparably growing sides the remaining common
divisors have upper density tending to zero by the
sum of \(1/d^2\) over the omitted tail. This limit
differs from the actual 683-row window.

A split prime gives two equations
\(2^r(t^2)^{\pm m}=-1\). The image of either
homomorphism in the two free indices has size \(J\).
Compatibility is equivalent to
\[
 a\ge b,\qquad
 \max(x-\sigma,0)=
 \begin{cases}1-y&y=0,1,\\y&y\ge2.\end{cases}
\]
At three the exponent \(m\) is a unit and \(r\)
is free. At two multiplying a root of order \(2^y\)
by minus one changes its order as displayed.
For \(y\ge2\), varying the odd index \(m\) realizes
every odd power of that component and hence the
required element of matching order. The other
prime components have no residue restrictions.
Consequently the two branches have identical
compatibility indicators \(I\) and each has
unconditional mass \(I/J\).

For a prime \(\ell\ge5\) dividing \(J\) the local
equation on the exponent pair is homogeneous with
at least one unit coefficient after reduction to its
image. Among its solutions both exponents vanish
modulo \(\ell\) with probability \(1/\ell\).
In the unrestricted pair this probability is
\(1/\ell^2\). Conditioning on no such common factor
therefore multiplies the mass by \(\ell/(\ell+1)\).
CRT gives the branch mass \(I/B(J)\).

Both signs hold exactly when \(E\mid2m\) and
\(2^r=(-1)^{1+y}\) for \(y\le1\). This requires
the compatibility above, \(b=0,\ E_0\mid m,\ D_0\mid r\).
The last two divisibilities demand
\(\gcd(D_0,E_0)=1\) for coprime exponents.
Under all these conditions the overlap is
\(O=1/(B(D_0)B(E_0))\), zero otherwise. Each
forced odd prime-power divisibility has the same
coprime correction, with three exempt since
\(3\nmid m\). Without the gcd condition allow
noncoprime odd parts and use \(1/(D_0E_0)\).
In an inert field conjugation interchanges the
branches, so only the overlap can hit. Thus
\[
 h_p=\begin{cases}
 2I/B(J)-O &\text{split},\\
 O &\text{inert}.
 \end{cases}
\]
The intersection is exactly ideal content at \(p\).

## Two secondary tests

The prime-researcher agent suggested both partitions.
If \(a>b\), a hit forces \(3\mid r\), tripling
the conditional mass there and giving zero elsewhere.
For \(a=b>0\), a hit requires \(3\nmid r\) with
factor \(3/2\). When \(a=b=0\) there is no change.

For a compatible split prime with \(y\ge3\) put
\(w=\mathrm{oddpart}(p-1)2^{y-3}\),
\(A=2^{2^\sigma w}, B_1=(t^2)^w\). These are
primitive eighth roots. The equation requires
\(A^R B_1^{\pm m}=(-1)^{[y=3]}\).
For any primitive eighth root \(z\), its trace
after an odd power \(h\) is
\((2/h)(z+z^{-1})\) by reducing \(h\bmod8\).
It follows that
\[
 \lambda=(2/(mR))=(-1)^{[y=3]}
 (A+A^{-1})/(B_1+B_1^{-1})\in\{1,-1\}.
\]
Every hit is in that half, so its conditional mass
doubles. When \(y\le2\) the compatible equation
only restricts the odd parts modulo four at most.
Shifting the odd part by four toggles the symbol
while preserving the equation on the two component.
The other CRT components are independent of this
toggle. The divisibility-by-three and sign multipliers
therefore combine exactly **for each prime**.

## Checks and rejection

The [replay](prime_norm_window_wheel_unitlaw.py)
uses ordinary powers of two and Lucas trace doubling.
For \(t^2\) a trace of two is equivalent to the identity
since its conjugate is the inverse. Direct enumeration
with linear Lucas additions matched all 1,440 rational
comparisons on 15 grids. The eighth-root test was
active in 32 cells. Coprimality changed 76 cells.
For instance at \(p=11,\ r=1\bmod4,\ m=1\bmod6\),
\(3\nmid r,\lambda=1\), the fractions are \(288/800\)
and \(256/768\), with content dropping from 32 to
zero. The extra inert control at 73 matched all 48
cells including 20,736 coprime hits. The independently
computed TF18 sums and products agreed to the displayed
precision after correcting the overlap denominator.

| TF17 to TF18 | Odd | Even |
|---|---:|---:|
| Conventional product | .0554451801 | .0554451801 |
| Complete periods before gcd | .0609878343 | .0589433021 |
| Sum of coprime marginals | .0550424182 | .0531906761 |
| Coprime product | .0535572499 | .0518037509 |
| Product excluding content hits | .0535565710 | .0518002525 |
| Measured conditional fraction | .0528757527 | .0501842130 |
| Coprime product relative error | +1.289% | +3.227% |

There were 1,770 and 1,136 active primes, including
181 and 47 with the eighth-root split. The summed
inert masses were \(7.17357\cdot10^{-7}\) and
\(3.68948\cdot10^{-6}\), with zero split overlaps.
The model improves both conventional errors but fails
the required 2% test for even exponents. Dependence
across primes, selection by the preceding sieve and
the short multiplier window remain in question.

## Frozen conditional removal fractions

The next band has 20,390 primes, conventional removal
.0526426339 and coprime products .0500031242 odd
and .0508562145 even. Hold fixed the following
forecasts before examining the individual strata.

| Parity | \(3\mid r\) | \(\lambda\) | TF17 to TF18 | TF18 to TF19 |
|---|---|---:|---:|---:|
| Odd | No | +1 | .0542897816 | .0512545490 |
| Odd | No | −1 | .0533118468 | .0513192170 |
| Odd | Yes | +1 | .0523654492 | .0477003123 |
| Odd | Yes | −1 | .0537796262 | .0471631191 |
| Even | No | +1 | .0528031263 | .0500957180 |
| Even | No | −1 | .0520266603 | .0518593765 |
| Even | Yes | +1 | .0497646441 | .0513652787 |
| Even | Yes | −1 | .0514024505 | .0498651205 |

Equal input counts in the two extreme modeled strata
would give survivor ratios 1.004785 and 1.004953
respectively. Even the direction for an individual
sign split changes by band. This predicts small-factor
exposure only. The [matched TF18 projection](prime_norm_window_wheel_unitband.md)
remains 486,349 years for the Lucas method including
proof and independent replay. The [direct projection](prime_norm_window_queueprice.md)
remains near 138,000 years.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B -u prime_norm_window_wheel_unitlaw.py
~~~

One low-priority M4 thread used 1.40 CPU and 1.58
wall seconds over both runs and the control-period scan,
peak RSS 24,510,464 bytes. The independent calculation
used .14 CPU and .16 wall seconds, peak RSS 21,708,800
bytes. No target powers, GPU or cloud.
