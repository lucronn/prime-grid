# Modeled prime coverage for the common binary phase

For six million distinct labels the shared-residue model below gives
**at least 51.8311%** for both a prime and zero false block matches,
assuming the per-label prime rate is \(1.246\cdot10^{-7}\). Even
\(1.20\cdot10^{-7}\) gives **at least 50.5061%**. These bounds depend
on a prime-density assumption and a model of the unsieved residues.
The actual least CRT representative is fixed. Efficient evaluation
of the common binary digit remains open.

[Family and block bound](proth_binary_phase.md) · [Replay](proth_binary_density.py)

## Which events are shared

Let \(D=32045,\ N=10^7,\ A=u^2+4s^2\), with \(D\mid A,\ A\le DN\).
The 8,994,752 labels use positive coprime odd \(u,s\). For
\(W=1+2^{m-2}x,\ T=2W-1\), the integer \(n=1+2^m u^2xW/A\) satisfies
\[
                 An=u^2T^2+4s^2.
\]
The CRT forces \(n\equiv1\) modulo every prime through \(N\). For a
prime \(q>N\), \(u,s<q\) and \(q\nmid A\) since \(A/D\le N\).
For \(q\equiv3\bmod4\) the equation has no forbidden residues of \(T\).
For \(q\equiv1\bmod4\) it has exactly two, \(\pm2is/u\) where
\(i^2=-1\bmod q\).

For labels \((u,s),(v,t)\), the two forbidden sets are disjoint
or identical. Equality requires \(q\mid sv-tu\) or \(q\mid sv+tu\).
Both integers are nonzero for distinct reduced positive slopes.
Cauchy–Schwarz gives \(2|sv\pm tu|\le DN<N^2\).
Thus each pair can coincide at **at most two** unsieved primes.

Count each reduced slope just once. If scaled pairs \(g(u,s)\)
are admitted, their candidate equals that of \((u,s)\). Since \(D\)
is squarefree, the least eligible scale is \(d=D/\gcd(D,A)\)
when \(d^2 A\le DN\). A reduced slope missing from the primitive list
can enter this way. For example \((1,1)\) works with \(d=6409\).
The estimates here use only the original primitive list.

## Assumptions and coverage bound

Fix the labels in advance. Choose a finite set of primes \(q>N\),
\(q\equiv1\bmod4\), with \(\rho=\prod_q(1-2/q)\ge p\). Give each
prime its own independent uniform residue \(T_q\bmod q\), shared
across all labels. Reject labels hitting any forbidden residue.
Keep each remaining label independently with probability \(p/\rho\)
as a modeled prime. The bounds hold for any such finite set.

At a prime with \(c\) distinct forbidden pairs for \(j\) labels,
the joint pass rate is \(1-2c/q\). Dividing by \((1-2/q)^j\)
gives at most \((1-2/q)^{-(j-c)}\), since
\(1-2c/q\le(1-2/q)^c\). Each loss of a distinct pair costs at least
one pairwise coincidence. For \(b=\binom j2,\ 1\le j\le8\), this
gives the upper side of
\[
 1-\frac{5b}{N}\ \le\
 \frac{\Pr(\text{all }j\text{ are modeled primes})}{p^j}
 \ \le\ (1-2/N)^{-2b}.
\]
For the lower side use \(1-2c/q\ge1-2j/q\) and the two-term
union bound with pair correction
\((1-2/q)^j\le1-2j/q+4b/q^2\). The ratio is at least
\(1-5b/q^2\), since \(1-2j/q\ge4/5\). Multiply and use
\(\sum_{k>N}1/k^2\le1/N\). The independent thinning cancels.

For \(K\) labels take the first eight inclusion-exclusion terms.
In each positive term multiply \(\binom Kj p^j\) by the lower ratio
and in each negative term use the upper ratio. Bonferroni gives
a lower bound for at least one prime. For a fresh independent block
draw the existing expected false-match bound is uniform over the
actual composite labels. Charging \(0.008186K/6000000\) by the
union bound gives the final column under the same modeled coverage.
A prime would still need the individual proof and independent check.

| Labels | Assumed \(p\) | Independent, any prime | Shared lower, any prime | Shared lower, prime and zero false matches |
|---:|---:|---:|---:|---:|
| 6,000,000 | 1.246 × 10⁻⁷ | 52.64984% | 52.64979% | 51.83119% |
| 6,000,000 | 1.200 × 10⁻⁷ | 51.32478% | 51.32473% | 50.50613% |
| 8,994,752 | 1.246 × 10⁻⁷ | 67.39636% | 67.39558% | 66.16839% |
| 8,994,752 | 0.800 × 10⁻⁷ | 51.30434% | 51.30429% | 50.07711% |

## Calibration and the fixed CRT

The product \(P_N=\prod_{q\le N}(1-1/q)\) over 664,579 primes
is about 0.03483377453. Conditioning the ordinary \(1/\log n\)
heuristic on the small-prime sieve and using the upper size bound
gives \(1/(332192882\log(2)P_N)\approx1.24676235\cdot10^{-7}\).

The quadratic split changes the local heuristic only slightly.
With \(\chi\) the nonprincipal character modulo four, at each \(q>N\)
divide the local pass rate by \(1-1/q\) and factor out
\(1-\chi(q)/q\). The remaining factors are \(1-1/(q-1)^2\)
at split primes and \(1+1/(q^2-1)\) at inert primes.
Their product is between \(1-1/(N-1)\) and \(\exp(1/(N-1))\)
by summing the absolute errors. Using the ordinary prime-order Euler
product for \(L(1,\chi)=\pi/4\), the extracted tail is
\(4/(\pi\prod_{q\le N}(1-\chi(q)/q))\approx1.0000178\).
These calculations motivate \(p\). They leave the actual frequency
of primes at the chosen \(x\) uncertain.

A randomized variant gives an exact comparison for a finite window.
Instead of the least odd \(x\), draw uniformly among the allowed odd
representatives in \([2^k,2^{k+1})\). Their step \(2DL_N^2\)
is less than \(2^{40000016}\) by the family lcm bound.
Hence there are at least \(2^{1096424}\) consecutive indices.
Their map to \(T\) has invertible slope modulo the product of primes
in \((N,N+80000]\). That product is below \(2^{960000}\) since at
most 40,000 odd integers occur and each has at most 24 bits.
A consecutive interval is uniform modulo this product up to total
variation less than \(2^{-136424}\) by counting full periods and
one remainder. CRT turns the uniform law into independent residues.
The estimate concerns this window for randomized representatives.
It leaves the prime density and the thinning assumption open.

## Controls

At \(D=17,N=41,m=300\), eight primitive labels produced zero roots
at 43, six distinct forbidden pairs at 53 and eight at 61.
All 162 subsets of sizes one through four had exactly the predicted
joint survival counts over 3,233 consecutive CRT representatives.
At \(D=17,N=101\) the canonical scale rule gave 17 distinct slopes,
including one beyond the 16 primitive labels. The replay uses
rational arithmetic for the conditional lower bounds.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B proth_binary_density.py
~~~
