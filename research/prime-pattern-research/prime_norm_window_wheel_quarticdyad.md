# Direct Gaussian endpoint classes and the limits of a periodic sieve

## Protocol · December 20, 2026

The [curve proof](prime_norm_window_wheel_quarticcurve.md)
is specific to a parametrization. Try the actual valuation
of the even coordinate in **every** representation
\(N=x^2+y^2,\ X=2^a,\ N=X^4+tX^3+vX^2+1\).
Sign the odd coordinate so \(x\equiv1\bmod4\).
For \(r=\nu_2(y)<a\) put \(b=a-r,\ T=2^b,\ Z=X/T\)
and \(x=1+jZ^2/2,\ y=Zk\). Combine all \(r\ge a\)
in one case \(b=0\). The target becomes
\[
 k^2=(4T^4-j^2)Z^2/4+tT^3 Z+vT^2-j .
\]
The prime-researcher agent independently found the same
equation and tested small odd prime square masks on four
branches at \(b=1\) and six selected larger branches.
Try this before generating large shared irrational constants.
The pilot suggests under two CPU seconds at \(b\le4\).

* Require full coverage for \(b=0,\ldots,4\), both signs,
  all 474 allowed multipliers **before** the mod-three
  gate, and all 106,496 exponents. Use all fresh odd
  primes under 65,536 with order of two dividing 60,
  180, 360 or 2,520 in sequence. Carry surviving masks
  to each finer period. Test remaining physical instances
  by the first 64 unused odd primes in the original norm
  coordinates. Charge all setup and cleanup. Any survivor
  is unresolved. Stop here even on success unless a much
  wider exclusion can plausibly yield a net time saving.
* Replay the agent's three actual solutions at
  \((a,b,j,v,t)=(13,1,-5,-237,1),(15,2,31,-219,1)\)
  and \((15,3,111,147,1)\). Include the normally removed
  \(v=2,t=1,j=2,b=0\) at an even exponent, where a
  representation is forced. Test all branch constraints
  against independent signed-coordinate enumeration at
  \(a=12,13\), both signs and all 474 multipliers.
  Compare periodic bit masks to direct modular arithmetic
  on every wheel prime and require explicit examples where
  the periodic stage alone leaves spurious solutions.
* Bound surviving branches for the complementary small
  \(r\) classes using local solubility and the Chinese
  remainder theorem. Include arbitrary powers of two,
  all odd primes through TF18 and the impact of enforcing
  coprimality. Check local counts by direct enumeration
  and at least one whole-period lift. Compare the actual
  fraction of remaining work with the [joint box](prime_norm_window_wheel_quarticjointbox.md)
  and the [priced search](prime_norm_window_wheel_quarticturn.md).
  Use no probabilistic exclusion or extrapolated speedup.

One low-priority M4 thread. No physical norm expansion,
GPU, cloud, target primality labels or larger sieve.

### Strengthening the negative control before running it

For each odd prime insist on a **nonzero** square, so a
single surviving \(j\) works simultaneously at arbitrary
prime-power depths by lifting. Count actual false branches
by subtracting a divisor bound for *all* representations
of a TF18 survivor. Include both \(r=2,3\) and extend to
every \(2\le r<a\) where the modulus fits an interior
interval of \(j\)'s. Use the same local prime list and
smaller complete-period controls in the replay.

## A finite all-row exclusion

For every physical exponent \(83,048,202\le a\le83,154,697\),
either \(t=\pm1\) and all integers \(v\) from −239 to
239 except −3, −2, −1, 0 and 2, **every** representation
of \(N\) by an odd square and a positive even square has
\[
                      2\le \nu_2(y)\le a-5 .
\]
This includes nonprimitive pairs and precedes any sieve on
the candidates. There is a [separate proof](prime_norm_window_wheel_quarticgaussian.md)
that the target integers are nonsquares.

Indeed \(N\equiv1\bmod16\) forces \(4\mid y\).
Let \(Z=2^{\min(a,r)}\), with \(r=\nu_2(y)\). Then
\(Z^2\mid(x-1)(x+1)\), and \(x\equiv1\bmod4\) puts
exactly one factor of two in \(x+1\). This proves the
parametrization above. As \(\sqrt N<X^2+X\) and
\(2(X+1)<Z^2\) for \(0\le b\le4\), we need
\(|j|\le2T^2\). At \(b=0\) there are five choices,
including both endpoints. Otherwise \(k\) is odd,
so \(j\equiv vT^2-1\bmod8\). This gives four choices
in the union over \(v\) when \(b=1\), and 8, 32 and
128 at \(b=2,3,4\). These bounds also hold at the
small control heights.

For an odd prime \(p\) divide by \(T^2\) and test the
square condition on
\[
             v+X^2(1-j^2/(4T^4))+tX-j/T^2 \pmod p.
\]
A repeated bit string of the squares **including zero**
gives the acceptable \(v\)'s by one shift and mask.
When \(2^P=1\bmod p\), all exponents in the same class
modulo \(P\) have the same mask. Each next period is a
multiple of its predecessor, so a zero mask excludes
every lift. The four stages add 11, 8, 5 and 17 primes.
Final cleanup uses the square status of \(N-x^2\)
directly, at actual exponents, with disjoint primes.

| \(b\) | Admissible tuples before odd primes | Cells at period 2,520 | Actual tuples after lifting | Max cleanup probes |
|---:|---:|---:|---:|---:|
| 0 | 504,791,040 | 1,428 | 60,000 | 17 |
| 1 | 201,916,416 | 421 | 17,683 | 16 |
| 2 | 807,665,664 | 520 | 21,840 | 19 |
| 3 | 3,230,662,656 | 726 | 30,492 | 17 |
| 4 | 12,922,650,624 | 703 | 29,526 | 16 |

The [replay](prime_norm_window_wheel_quarticdyad.py)
excluded all 17,667,686,400 tuples \((a,b,j,v,t)\).
The 3,798 surviving periodic cells yielded 159,541 actual
tuples. Every one failed by the 19th cleanup prime.
The agent independently obtained the same exclusion
at \(b=1\) and on the six selected larger branches.
All 58,917 direct Euler comparisons passed. The three
small actual examples and the planted \(v=2\) solution
passed every stage. Direct enumeration found 27 pairs
at heights 12 and 13, with counts 8, 1, 0, 5 and 13
by increasing \(b\). These examples also preclude
a proof using one fixed finite list of odd primes over
*all sufficiently large exponents* on the affected rows.
Each example recurs locally on an infinite progression
by taking a common multiple of the orders of two,
including a factor of two to preserve the cubic sign.

## Exponentially many simultaneous local false positives

Now take any of the physical \(N\)'s that pass TF18,
so no odd \(p\le L=2^{18}\) divides \(N\). Use
\(2\le r<a,\ b=a-r\ge2\) and the interior interval
\(-T^2<j<T^2\). Here \(|x|\le1+X^2/2<\sqrt N\).
For \(r=2\) take \(j\equiv-5\bmod8\), and otherwise
\(j\equiv-1\bmod8\). This gives exactly \(2^{2b-2}\)
choices and the required value of \(k^2\) is positive
and one modulo eight. Thus it has a unit square root
at every two-adic depth. At \(r=2\) the change comes
from \(-j^2Z^2/4\equiv4\bmod8\).

At each odd prime insist that \(N-x^2\) be a nonzero
square. As \(j\) runs modulo \(p\), the coordinate
\(x\) runs bijectively. With \(\chi\) the Legendre
symbol, the number of successes is
\[
             A_p=(p-\chi(-1)-1-\chi(N))/2 .
\]
The conic has \(p-\chi(-1)\) points, by the standard
quadratic sum obtained from \((x-z)(x+z)=N\).
Remove the \(1+\chi(N)\) points with zero second
coordinate, then divide by two. Thus \(A_3\ge1\)
and \(A_p\ge(p-3)/2\) for every \(p\ge5\). Every
success lifts to every power of \(p\) by the unit
derivative, with the **same integer** \(j\). Such
pairs are locally primitive since the norm is a unit.

Let \(m=22,999\) be the number of odd primes through
\(L\), and \(W\) their product. For \(2b-2\ge18m\)
the interval has length at least \(W\) in the chosen
progression, so whole periods cover at least half
its points. CRT gives a fraction \(\prod A_p/p\)
within a period. The product of \(1-3/p\) at the
primes at least five is bounded below by the product
over **all** integers from 5 through \(L\), namely
\(24/(L(L-1)(L-2))\). Conservatively there are at least
\[
                   2^{2b-2-1-m-54}
\]
distinct \(j\)'s passing simultaneously at all depths.
The [controls](prime_norm_window_wheel_quarticdyad.py)
verified 6,026 conic counts and 12 complete CRT periods.

There are at most \(\tau(N)\) actual signed pairs with
\(y>0,\ x\equiv1\bmod4\), by the two-square formula
and the four sign choices. Since every prime factor
exceeds \(2^{18}\),
\(\tau(N)\le2^{\Omega(N)}\le2^{\lfloor(4a+1)/18\rfloor}\).
At \(a=83,048,202,\ r=2\) the local lower bound is
\(2^{166073344}\), versus at most \(2^{18455156}\)
actual pairs over **all** depths. Even for every
\(2\le r\le\lfloor7a/8\rfloor\) the difference of
the two exponents exceeds one throughout the strip,
so at least half the lower bound counts false branches.
This rules out enumerating the surviving \(j\)'s using
only these local tests. It leaves simultaneous use of
the global size of the lifted root and aggregate parity open.

## Cost and next test

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u prime_norm_window_wheel_quarticdyad.py
~~~

One low-priority M4 run used 0.80 CPU and 0.94 wall
seconds, peak 60,325,888 bytes. The five panel loops
used 0.16347 CPU seconds combined. No GPU or cloud.
The agent's earlier ten-branch pilot used 0.36 CPU
seconds including its controls.

For an endpoint-only [joint walk](prime_norm_window_wheel_quarticjointbox.md)
the low prefix is \(y/4\bmod 2^d\), with \(d>a\).
This proof skips precisely the multiples of \(2^{a-6}\)
among those prefixes, a fraction \(2^{6-a}\).
At the first physical height this removes \(2^{27682742}\)
of \(2^{110730938}\) prefixes. The relative saving is
negligible. The priced T4 search uses no such prefix
walk. Retain 269,031.04 projected years at .500091001
including proof and independent replay. No new prime
verdict. Next test whether the fixed symbol and exponent
conditions can predict the first few bits of a Gaussian
prime representation by restricting the available prime
moduli in the [progression theorem](prime_norm_window_wheel_quarticprogression.md).

