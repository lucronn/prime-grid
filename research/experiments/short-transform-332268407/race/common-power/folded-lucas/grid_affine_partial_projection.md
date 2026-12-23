# Can a degree-16 equation sample the projected roots?

The map \(x\mapsto x^8\) sends a solution of \(x^{128}=-1\bmod n\)
to a solution of \(t^{16}=-1\bmod n\). On the true image it gives
exactly the desired weight \(16^{\omega(n)-1}\) relative to a prime.
Solving the shorter equation also admits extra labels. **All three
degree-16 quotients require at least 726,813 uniform pair proposals**
to reach a 50% chance of seeing a prime, even granting free generation
and recognition, with screening through \(2^{22}\).

The [replay](grid_affine_partial_projection.py) recovered all 7,514
ranks of the true weighted image on 58,250 reduced labels. The exact
lift test in this implementation visits at least \(2^{166096400}\)
divisor indices on a prize-size line. A sampler that generates the
true image directly would bypass the proposal bound.

## Three projections

Use the [full affine population](grid_affine_root_mass.md#which-distribution-is-being-sampled)
with a fresh q, a fixed allowed h and all K labels \(n=1\bmod256\).
The original support requires every prime \(p\mid n\) to be one
modulo 256. At such a prime power, the units are cyclic and there are
128 primitive order-256 roots. Put \(z=x^4\) and write \(D(v)=v^2-2\).
Each row gives 16 images at a split prime, with eight preimages each.
The last column lists the residue classes modulo 256 in which the
projected equation is solvable.

| Image | Equation | Allowed classes H |
|---|---|---|
| \(x^8\) | \(t^{16}+1=0\) | 1, 33, 65, 97, 129, 161, 193, 225 |
| \(z-z^{-1}\) | \(D^{\circ3}(t^2+2)=0\) | 1, 31, 65, 95, 129, 159, 193, 223 |
| \(z+z^{-1}\) | \(D^{\circ3}(t^2-2)=0\) | 1, 63, 65, 127, 129, 191, 193, 255 |

In the first row the outputs are the primitive order-32 roots.
In the last two rows z runs over primitive order-64 roots in an
algebraic closure. The first quadratic operation gives \(z^2+z^{-2}\)
and the next three give \(z^{16}+z^{-16}=0\). Two inputs z give the
same output precisely when they coincide or are related by
\(z\mapsto-z^{-1}\) in the difference row and \(z\mapsto z^{-1}\)
in the sum row. Neither involution has fixed points on primitive
order-64 roots at odd primes. Thus each degree-16 polynomial has
16 simple roots there. Raising to p preserves an output exactly for
\(p=1\bmod32\), \(p\in\{1,31\}\bmod64\), or
\(p\in\{1,63\}\bmod64\), respectively. Every rational root lifts
uniquely through prime powers.

By CRT the projected equation therefore has \(16^{\omega(n)}\)
solutions when all prime divisors are in H and zero otherwise.
For the actual image, every local output must lift through a primitive
order-256 root. This happens for all outputs when every prime divisor
is one modulo 256 and for none otherwise. In particular solving the
short equation and keeping exactly its liftable pairs is a correct
rejection sampler for the desired law, given uniform proposals.

## Which other polynomial images are possible?

Let \(\zeta\) be a primitive complex order-256 root. Take any fixed
tuple F of integral polynomials for which \(F(\zeta^a)\), as a ranges
over odd residues, has exactly 16 distinct values. The stabilizer H
of \(F(\zeta)\) in \((\mathbb Z/256)^\times\) has order eight by
orbit-stabilizer. This group is abelian, so the stabilizer is identical
at all 16 values. The replay exhausts all eight-element subgroups
by closure among the solutions of \(a^8=1\bmod256\). The three in
the table are the entire list.

Consider a quotient described by polynomial equations over the
integers in these output coordinates, valid on all 16 complex
outputs. At every odd prime in H, reducing the tuple at a primitive
root in an algebraic closure gives values fixed by Frobenius, hence
defined over the prime field. They still obey every equation.
Distinct reductions give at least 16 solutions. The same conclusion
holds at a squarefree product of such primes by CRT, independently
at each prime. For the uniform-pair bound below require at most
16 outputs at prime labels, as for an exact quotient. The argument
permits extra outputs at composites. Extra conditions involving
an actual lift, or nonalgebraic restrictions on representatives,
would require separate analysis.

To allow finite collisions, reduce each coordinate modulo
\(X^{128}+1\) and assume coefficient magnitudes at most \(2^{N+2}\),
where \(N=332192810\). For each pair among the 16 distinct tuples
choose the first coordinate where they differ. Multiply the squares
of these 120 differences to form \(\Delta\). Galois permutations
preserve the choice of coordinate for each pair. Thus \(\Delta\)
is a nonzero rational algebraic integer, hence an integer. Each
difference has magnitude at most \(2\cdot128\cdot2^{N+2}\), giving

\[
 \log_2|\Delta|\le R=16\cdot15(N+10)=79\,726\,276\,800.
\]

Away from its prime divisors the 16 tuples remain distinct.
The three explicit equations in the table have distinct values at
all odd primes, so use \(R=0\) there.

## A bound on uniform proposals

Normalize the total pair count by 16 times the number of prime labels.
Use the [simultaneous shifted prime estimate](grid_affine_root_mass.md#controlling-the-main-prime-and-its-multiplicative-shifts)
for \(dP\) with \(P\) prime and \(d\le 2^J,\ J=76000000\).
Restrict d to squarefree products of primes in H, above \(2^v\)
and coprime to \(q\Delta\). Here \(v=\max(b,33)\) in the three
explicit cases and \(v=\max(b,40)\) with collisions, where b is
the trial cutoff in bits. Because \(n=1\bmod256\) and H is a
subgroup, \(P\bmod256\) belongs to H automatically. Also \(P>d\),
so the counted subfamilies are disjoint and squarefree.

With \(P_1\) the prime count, the relative number at d is at least
\((1-2^{-26})/d\) before dropping \(P\mid\Delta\). At most R such P
are lost per d. Since \(P_1>K2^{-30}\) and \(K>2^{221243915}\),
\(dR/P_1<2^{-26}\). Thus for \(R>0\) we may use
\((1-2^{-25})/d\). Every retained label contributes at least
\(16^{\omega(d)}\) normalized pairs before division by \(P_1\).

Put \(L=v\log2,\ T=J\log2\). In the
[weighted squarefree product bound](grid_affine_root_mass.md#a-lower-bound-on-the-excess-weight),
replace the single residue class and weight 128 by the eight classes
in H and weight 16. The prime logarithm sum still has leading term
\(t-L\), since \(8\cdot16/128=1\). The [BMOR error](https://arxiv.org/pdf/1802.00085#page=5)
coefficient is still \(8\cdot16/840=128/840\). The q exclusion costs
at most \(2^{-470}\), and excluding \(p\mid\Delta\) costs at most
\(16R(\log2)2^{-v}\) since the product of distinct excluded primes
divides \(|\Delta|\). With \(R>0\) put

\[
 C=L+\frac{128}{840}\left(\log(T/L)+2/L\right)+2^{-470}
       +16R(\log2)2^{-v}+16^2(L+1)2^{-v}.
\]

The last term pays for repeated primes in the squarefree expansion.
The same integral inequality at exponent one gives a normalized
pair count at least \(F=(1-2^{-25})(T+C)/(2C)\). For \(R=0\)
use the previous conservative \(128^2\) in the last term and
\(1-2^{-26}\) in F. A conditional uniform draw has prime probability
at most \(1/F\). The chance in k proposals is at most
\(1-(1-1/F)^k+2^{-74}\), including the bad-q probability.

| Trial bits | Quotient | F above | Chance in 14 below | Draws for 50%, at least |
|---:|---|---:|---:|---:|
| 22 | Three explicit equations | 1,048,569 | 0.001336% | 726,813 |
| 22 | With collisions | 856,737 | 0.001635% | 593,845 |
| 76 | Three explicit equations | 480,736 | 0.002913% | 333,221 |
| 76 | With collisions | 480,736 | 0.002913% | 333,221 |

These figures charge each uniform proposal before filtering for a lift.
The number of final certificates attempted can be lower.

## Exact image with a single restricted sweep

Given labels obeying the quotient, scan integers \(m\le\sqrt n\)
in the eight classes H. On an affine line one congruence per m
selects every affected position. Strike n if any such divisor is
outside class one modulo 256. Indeed, if every divisor through the
square root is one, its complement is also one. All divisors already
lie in H by the quotient condition.

In the same sweep count m with \(\gcd(m,n/m)=1\). Such a divisor
chooses each entire prime power or none of it. Complementation pairs
these choices without a fixed point for \(n>1\), giving exactly
\(2^{\omega(n)-1}\) on the smaller side even with repeated factors.
The fourth power of this count gives the desired weight. Prefix
sums and a uniform integer rank then select a weighted label.

For a line \(n_i=a+si\), put \(g=\gcd(s,m)\). A divisor m strikes
no positions if \(g\nmid a\). Otherwise solve the reduced congruence
\((s/g)i=-a/g\bmod (m/g)\), including period one. The replay checks
the shared factor 31 for \(a=31\cdot223,\ s=256\cdot31\). The
difference equation allows both primes, and lifting rejects the label.

The replay checked 735 prime and prime-power cases by direct root
enumeration and used the [39-bit progression](grid_affine_root_filter.md#direct-comparisons-on-small-grids)
with \(q=12289\) and no extra trial screen. FLINT certified 6,330
prime labels. The table divides pair counts by 16.

| Projection | Coarse labels | Coarse mass | Image labels | Image mass |
|---|---:|---:|---:|---:|
| Power | 7,001 | 21,866 | 6,404 | 7,514 |
| Difference | 7,212 | 37,962 | 6,404 | 7,514 |
| Sum | 7,007 | 25,562 | 6,404 | 7,514 |

All 7,514 ranks agreed in every row. The label 550131930113 passed
all three equations and failed the lift. At prize size the loop
through eight classes per block of 256 has at least
\(8\cdot 2^{N/2}/256=2^{166096400}\) iterations, even when shared
across one full line.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_affine_partial_projection.py
~~~
