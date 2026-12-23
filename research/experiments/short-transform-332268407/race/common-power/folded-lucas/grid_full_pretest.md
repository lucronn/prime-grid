# Can rounded quotients screen out composites during a Fermat test?

On the [full progression](grid_rough_budget.py), after screening through
150 million, a local approximation of base-two powering rejects **zero**
survivors when each residue keeps up to **83,046,640 combined high
and low bits** as defined below. This holds even with the corresponding
high and low digits of the division quotient, exact endpoints, and all
one-step transitions calculated exactly. The calculation uses the full
label n. It applies to a fixed base and each actual n individually.

The [replay](grid_full_pretest.py) on 18-bit inputs retained all eight
composites through 16 residue bits. The first tested precision to reject
them all was 17 bits. This approach lost the expected savings.
[Related random-seed observation bound](principal_trace_windows.md) ·
[Earlier terminal digit test](grid_affine_word_window.md)

## The test

Use \(2^N<n<2^{N+1}\), \(N=332192810\), with no prime divisor through
\(Y=150000000\). Start at one. For each binary digit of \(n-1\), from
most significant to least, set c to one for zero or two for one, then
take
\[
 q=\lfloor cx^2/n\rfloor,\qquad y=cx^2-nq .
\]
The endpoint must be one at every prime by Fermat's theorem.
The approximation models a state x by
\[
 \lfloor 2^h x/n\rfloor,\quad x\bmod 2^\ell,\quad
 \lfloor 2^h q/(cn)\rfloor,\quad h+\ell\le 83046640 .
\]
The quotient refers to the outgoing step. Its low \(\ell\) bits on an
edge are already fixed by the low bits of x and y because n is odd.

For each step allow a transition between cells when some unit x in
the first cell maps to an actual residue y in the second. At an
intermediate state require only that the arriving y and the next
input have identical recorded digits. Use the exact first value 2
and final target 1. An absence of paths proves compositeness. A true
prime always has a path. The test allows different representatives
of a cell in successive steps. Methods enforcing longer exact segments
or retaining more information between steps require separate analysis.

## Why there is always a path

Take a high residue bin and any low residue class. Their intersection
is an arithmetic progression of step \(2^\ell\) and size at least
\(n2^{-h-\ell}-1\). Within the bin the normalized quotient
\(q/(cn)\) differs from \((x/n)^2\) by less than \(1/(cn)\).
Consequently the high quotient digit takes at most four consecutive
values by monotonicity and the derivative bound two for the square
on the unit interval. Keep a largest subcell. It is again a progression,
of size at least \(n2^{-h-\ell-3}\). For the first high bin the quotient
digit is zero throughout, so the subcells containing 2 and 1 are
available. These subcells are used to witness paths. The test itself
allows all subcells.

For any two such progressions A and B, write \(A^*\) for the units in
A. The calculation below gives
\[
 \#\{x\in A^*:cx^2\bmod n\in B\}
   =\frac{|A^*|\,|B|}{n}(1+\delta),\qquad |\delta|<2^{-160}.
\]
In particular **all pairs of the selected cells are connected**.
After the first exact step use the cell containing 2. On the last
step c is one, so the cell containing 1 can reach the exact target
by taking x equal to 1. Every intervening connection exists, regardless
of the exponent digits. No randomness in the starting value is needed.

## Counting the unit transitions

Use Fourier coefficients normalized by \(1/n\) on the additive
residues modulo n. For any interval progression D of unit step
and any divisor d of n, geometric summation gives
\[
 \sum_{k\ne0,\ d\mid k}|\widehat{1_D}(k)|
 \le (1+\log n)/d .
\]
Here a unit step means a stride coprime to n. Multiplication of the
frequency by that stride permutes nonzero multiples of d. For a centered
nonzero frequency j after this permutation the bound is \(1/(2|j|)\).

For arbitrary integers t,k, put \(e_n(z)=\exp(2\pi i z/n)\).
The complete sum satisfies
\[
 \left|\sum_{x\bmod n,\ (x,n)=1} e_n(kcx^2+tx)\right|
 \le\sqrt{n\gcd(k,n)}\prod_{p\mid n}(1+p^{-1/2}).
\]
Indeed the sum separates over prime powers, with coefficients multiplied
by units. At \(p^a\) where k vanishes use the trivial bound. Otherwise
let \(s=v_p(k)<a\). Summing over lifts from \(p^{a-s}\) gives zero
unless \(p^s\mid t\). On divisibility reduce the modulus to \(p^{a-s}\)
and multiply by \(p^s\). Now the quadratic coefficient is a unit.
Over an odd modulus m a complete quadratic sum with unit leading
coefficient has magnitude \(\sqrt m\), by squaring its magnitude and
summing first at each difference of arguments. At exponent one,
omitting zero changes it by at most one. At exponent \(j\ge2\),
grouping the arguments by their values modulo \(p^{j-1}\) kills all
classes where the derivative is nonzero modulo p. The surviving classes
are either all units or all nonunits. Thus restricting to units gives
either the complete sum or zero. This proves the bound including
repeated prime factors.

Expand the indicators of A and B in the transition count. The zero
frequency of B contributes the asserted main term exactly. In all
other terms use
\(\sqrt{\gcd(k,n)}\le\sum_{d\mid n,\,d\mid k}\sqrt d\).
The Fourier bound for B and the full absolute sum for A give an
absolute error at most
\[
 \sqrt n (2+\log n)^2
 \prod_{p\mid n}\frac{1+p^{-1/2}}{1-p^{-1/2}} .
\]
At most \(\lfloor(N+1)/27\rfloor\) distinct primes occur since
\(Y>2^{27}\). Replacing each p by Y in the product bounds the entire
factor after \(\sqrt n\) by \(2^{2955}\). The same prime count gives
\(|A^*|\ge |A|-\lfloor(N+1)/27\rfloor(|A|/Y+1)>|A|/2\).
The binary logarithm of main term divided by error therefore exceeds
\[
 N/2-2(83046640+3)-1-2955=163.
\]
The replay checks these bounds with interval arithmetic.

## Reduced experiment

Take \(2^{17}<n\le2^{18},\ n=1\bmod(2\cdot29\cdot31)\), and keep
labels avoiding every prime through 31. FLINT and the
[order certificate](grid_circle_certified.py) with witnesses from
2 to 16 agreed on 14 primes among 22 labels. Direct base-two Fermat
powers happened to give the same decisions on these inputs.

| h | Low bits | Primes retained | Composites retained | CPU seconds for 22 labels |
|---:|---:|---:|---:|---:|
| 2 | 2 | 14 | 8 | 0.537 |
| 4 | 4 | 14 | 8 | 0.519 |
| 5 | 8 | 14 | 8 | 0.509 |
| 6 | 10 | 14 | 8 | 0.375 |
| 6 | 11 | 14 | 0 | 0.247 |
| 6 | 12 | 14 | 0 | 0.241 |

Each local test explicitly enumerated units and propagated all reachable
cells. The implementation checked the low quotient identity directly.
At 18 combined residue bits each cell contains at most one residue.
Ordinary integer powers took 9.11 microseconds per panel averaged over
2,000 repetitions. These timings measure this explicit enumerator. The
full-size failure of the coarse test holds even with free transitions.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B grid_full_pretest.py
~~~
