# Prime Grid as an exact trial-division filter

Two bright pixels give a distinct candidate with **100,000,001 to
100,000,009 digits** for each unordered pair, including a pixel paired
with itself. Every candidate so constructed passes trial division
through 41 million. The first prime beyond that cutoff divides
**9,687,126** of the pair candidates. One match between two strips
accounts for sixteen of them. Pair spacing gave no clear advantage
in a separate experiment with provable primes at a smaller scale.

[Picture](<../../../../../figures/Prime pairs with one shared factor.png>) ·
[Prime Grid](<../../../../../../Explore Prime Grid.html>) ·
[Full-size screen](grid_record_pixels.py) · [Factor matches](grid_record_reflection.py) ·
[Scaled control](grid_record_control.py) · [Plot source](grid_record_picture.py)

## How a pair of pixels selects a number

The viewer has width \(W=32767\), maximum label \(U=536838145\),
and \(L=\lfloor\sqrt U\rfloor=23169\). Use \(L<a,b\le U\).
Write \(v\#\) for the product of primes at most \(v\). Set
\[
 p=136279841,\quad P=2^p-1,\quad
 Z=41000000,\quad S=L\#,\quad M=(Z\#)/S .
\]
Take the least \(H=Mt\ge 2^{59633099}\) with \(HP^2=1\bmod S\).
Such a multiple exists since both \(M\) and \(P\) are units modulo \(S\).
Explicitly, set \(t_0=\lceil2^{59633099}/M\rceil\) and
\(t=t_0+((MP^2)^{-1}-t_0\bmod S)\), taking the least nonnegative
residue for the increment. Define
\[
       C=HP^2,\qquad N(a,b)=1+C(ab-1).
\]

* For primes \(q\le L\), \(N(a,b)=ab\bmod q\).
* For primes \(L<q\le Z\), \(N(a,b)=1\bmod q\).

Every composite label has a prime factor at most \(L\). Prime labels
in range exceed \(L\). Thus **both pixels are bright exactly when
\(N(a,b)\) passes trial division through \(Z\)**. This is a property
of the constructed family. It relies on the choice of \(C\).
Unique factorization gives distinct products for distinct unordered
pairs of prime labels. The replay checks the upper and lower viewer
coordinates of every label and counts the two mirrored copies once.

The bit lengths of \(S,M,t,H\) are 33,224, 59,110,095, 523,005 and
59,633,100. We have \(0\le H-2^{59633099}<MS<2^{59633099-400000}\).
For the digit bounds, replacing \(H\) and \(P\) by the corresponding
powers of two and omitting the added one has relative error below
\(2^{-100}\). Interval logarithms at \((L+1)^2-1\) and \(U^2-1\)
give the stated endpoints. The SHA-256 of the minimal unsigned
big-endian encoding of \(t\) is
**12a8e098a8662feb6eb63d8d2752bac7574e79345fd938dff97528a1e3100d05**.

## The first factor beyond the screen

At \(q=41000017\) we have \(C=35796378\bmod q\). Hence
\[
 q\mid N(a,b)\quad\Longleftrightarrow\quad
 ab=R\bmod q,\qquad R=1-C^{-1}=18965739\bmod q.
\]
Here \(R^{(q-1)/2}=-1\bmod q\). No single-pixel candidate \(N(a,a)\)
can be hit. For every nonzero residue \(u\), the partner \(R/u\)
is different, and applying the rule twice returns to \(u\).
The two strips in the figure start at 2,476,060 and 10,739,119.
Their starting values multiply to \(R\bmod q\). Moving either
by any multiple of \(q\) preserves this factor.

| Strip | Prime labels in the viewer |
|---|---|
| A | 43,476,077 · 125,476,111 · 289,476,179 · 535,476,281 |
| B | 10,739,119 · 256,739,221 · 420,739,289 · 502,739,323 |

All sixteen cross products have factor \(q\) after applying \(N\).
Among the twenty within-strip pairs, including repeats, \(N(125476111,125476111)\)
has factor 41,050,433. The other nineteen passed through 42 million.

For the full count let \(f(u)\) be the number of bright labels in
class \(u\bmod q\). The count of unordered pairs hit is
\(\frac12\sum_{u\ne0}f(u)f(R/u)\). The program sweeps \(u=5^i\)
and \(R/u=R(5^{-1})^i\) together, verifying that five is a primitive
root. Each step needs two modular multiplications. The largest
intermediate product fits exactly in JavaScript's 53-bit integer
precision. The residue histogram uses about 41 MB.

| Measurement | Count |
|---|---:|
| Distinct prime labels | 28,188,513 |
| Unordered pairs with repetitions | 397,296,146,669,841 |
| Occupied nonzero residues | 22,017,462 |
| Occupied residues with occupied partners | 11,821,802 |
| Unordered matched residue pairs | 5,910,901 |
| Distinct candidate products hit | 9,687,126 |
| Largest number hit by one matched pair of strips | 16 |

An independent segmented odd sieve with block inversions reproduced
the counts and found 13 ties for the maximum. The large rejection count
represents **0.000002438%** of the available pairs. The same rule is
a constant-time lookup per pair once the residues are known.

The matrix \([q\mid N(a,b)]\) on bright labels has rank **11,821,802**
over every field. Collapse identical residue rows and columns. The
nonzero part is a permutation matrix on the classes with partners.
Picking one representative of each such class recovers that submatrix
in the original. Thus an exact sum of separable masks \(f_i(a)g_i(b)\)
needs at least that many terms, including for binary XOR. The modular
partner calculation avoids that representation.

## Does a nearby prime identify better candidates?

For the single-pixel candidates \(N(a,a)\), 508,626,463 of 536,814,976
labels were composite in Prime Grid and supplied a small divisor.
Of the 28,188,513 remaining candidates, 38,650 had a factor in
\((41000000,42000000]\), leaving **28,149,863**.

For every one of the 56,864 primes \(q\) in the added range the
coefficient was nonzero. To screen products with fixed even
spacing \(b=a+d\), solve
\[
 (a+d/2)^2=1-C^{-1}+(d/2)^2\bmod q.
\]
Each square root gives a progression through the image. Intersect
with the viewer's bright pixels using its own row sieve. For
comparison, the replay checks the hit list independently with FLINT.

The table asks whether a prime neighbor selects a better
**single-pixel** candidate \(N(a,a)\). Each pair has the smaller
label \(a\) first, stays on the board and uses the upper copy.
The reference loss is the selected count times \(38650/28188513\).

| Neighbor | Spacing | Selected | Lost through 42 million | Reference |
|---|---:|---:|---:|---:|
| Two positions left | 2 | 1,960,409 | 2,675 | 2,688.0 |
| Two rows up | 65,534 | 2,451,887 | 3,314 | 3,361.8 |
| One up and left | 32,768 | 1,959,697 | 2,637 | 2,687.0 |
| One up and right | 32,766 | 4,050,671 | 5,593 | 5,554.0 |

All differences were within 1.01 standard deviations under uniform
sampling without replacement. The selections share pixels and
arithmetic constraints, so this is a descriptive comparison.

Using both values in \(N(a,a+32766)\) gives **5,557** losses from
4,050,671 pairs, leaving **4,045,114**. For a visible example, search
**47563**. The upper grid puts it at zero-based \((1588,16382)\)
and 80,329 at \((1589,16381)\). Both individual candidates passed
through 42 million. Their combined candidate has factor 41,636,263.

## Checking actual primality at smaller size

Use \(P=2^{89}-1\), \(L'=13,\ Z'=19,\ H=7980361\) for the scaled
coefficient, with the same viewer. Here \(H\) is a multiple of
\(17\cdot19\) and \(HP^2=1\bmod13\#\). The replay verifies the
Mersenne prime by Lucas–Lehmer. It takes every 128th upper row,
starting at row 127, and excludes the last column so the upper-right
neighbor is on the board. It checks the viewer flags with FLINT.

| Choice | Initial | Passed 997 | Proven prime | Prime rate after 997 |
|---|---:|---:|---:|---:|
| All single pixels | 218,285 | 113,393 | 8,095 | 7.139% |
| Without a bright upper-right neighbor | 187,143 | 97,309 | 6,977 | 7.170% |
| With a bright upper-right neighbor | 31,142 | 16,084 | 1,118 | 6.951% |
| Product of the two bright labels | 31,142 | 14,955 | 1,085 | 7.255% |

For the 16,084 selected single pixels, uniform placement of the
8,095 primes gives 1,148.2 expected hits. The observed 1,118 are
one reference standard deviation below that value. The product
construction also gave 43 cases where both the single and paired
candidates were prime. These results give no evidence of a large
gain from favoring the most frequent diagonal.

## Proof for an individual result

With either multiplier and two bright labels write \(B=H(ab-1)\).
Then \(N=1+BP^2\) is odd and \(0<B<P/16\). A nonunit proper
divisor equal to one modulo \(P\) would yield
\(N=(1+uP)(1+vP)\) with positive even \(u,v\). Then \(P\mid u+v\)
but \(u+v\le uv<B<P\), impossible. The more general
[divisor theorem](grid_record_divisors.md) excludes all signed
powers of two modulo \(P\).

Assume \(P\) prime. A residue \(w\ne1\bmod N\) with
\(w^P=1\bmod N\) proves primality. Some prime divisor of \(N\)
must see a nontrivial root, since a root reducing to one modulo
a prime divisor also equals one modulo the whole corresponding
prime power by the geometric sum and \(P\nmid N\). Its order is
then \(P\), forcing that prime divisor to be one modulo \(P\).
The preceding exclusion makes it \(N\) itself.
[GIMPS record used for the full-size construction](https://www.mersenne.org/primes/?press=M136279841)

Generate \(w=g^{HP(ab-1)}\bmod N\) from a unit \(g\). If the root
test fails, Fermat's theorem proves compositeness. On a prime a
uniform unit yields the trivial root with probability \(1/P\).
In the scaled runs base three is always a unit. The replay uses
FLINT powers and checks accepted witnesses with Python integer
powers, with an exact FLINT fallback for a trivial root.

## No perfect powers among the odd full-size candidates

If \(N=z^2\), then \(P^2\) divides one of \(z-1,z+1\) since \(P\)
is odd. Both are strictly between zero and \(P^2\), impossible.
For \(N=z^\ell\) with odd prime \(\ell\), we have \(1<z<P\),
so \(z-1\mid B\) by coprimality with \(P\). The bound \(B<2^{60000000}\)
makes \(\ell=3,5\) too small for the size of \(N\).
The order of \(z\bmod P\) is \(\ell\), so \(\ell\mid P-1\), ruling
out seven. Thus \(\ell\ge11\).

Each prime \(q\mid M\) with \(\ell\nmid q-1\) divides \(z-1\).
Exceptions have \(q=1+2\ell j\) with \(j\le1863636\). Removing
multiples of three and five leaves eight classes of \(j\bmod15\),
giving at most \(8\lceil1863636/15\rceil=993944\) exceptions.
Each has fewer than 26 bits in its logarithm to base two, so
\[
 \log_2(z-1)>59110094-26\cdot993944=33267550.
\]
This contradicts \(\ell\log_2 z=\log_2 N<332192840\).

In particular \(N(a,a)=1\bmod8\) for odd \(a\). For these inputs
the parity of the number of positive coprime representations
\(N=x^2+y^2\) with \(x\) odd is exactly the primality bit.
A prime \(3\bmod4\) dividing \(N\) rules out primitive representations.
Otherwise unique factorization in the Gaussian integers gives
\(2^{\omega(N)-1}\) such representations by assigning each whole
prime power to one conjugate or the other. Odd count forces a
prime power and the argument above excludes higher powers.
Efficient computation of this parity at prize size remains open.

## Cost at the original goal

For orientation, approximating the survivors by random integers
already free of primes through \(42\) million gives the heuristic
\[
 \rho\simeq e^\gamma\log(42000000)/(10^8\log10)
       \simeq 1.358\cdot10^{-7}.
\]
Under independent trials this gives about **5.1 million tests** for
a 50% chance. This model ignores the unscreened local biases of the
specific polynomials and dependence between candidates.

A direct common-power approach would compute \(g^{HP}\) modulo
the least common multiple of the candidates, then raise to the
individual exponents \(ab-1\). For \(k=5105094\) distinct products,
any two candidate values have gcd dividing the difference of
their products, since \(C\) is a unit modulo either value.
Each difference is below \(2^{58}\). The log base two of the lcm
is therefore larger than
\[
 k\cdot332192809-58\binom{k}{2}=940078106400528 .
\]
This follows by inserting one value at a time and bounding its gcd
with the previous lcm by the product of pairwise gcds.

For \(k\) distinct single-pixel survivors through 42 million, a shared
prime power must divide \(a-b\) or \(a+b\) for odd distinct labels.
It exceeds 42 million and is at most \(U\), since the difference
and sum are even and their odd parts are at most \(U\). Thus it is
a prime to the first power. The two possible residues have at most
seven odd labels each in range. Subtracting at most thirteen copies
of each prime gives the sharper lower bound
\(k\cdot332192809-13\cdot28191098\cdot29=1695864888025100\) bits.

Even one full-width write per squaring, for the first \(59633099+p-1\)
squarings alone, costs over **2,279 T4-years** for arbitrary pairs
or **4,112 T4-years** for single pixels at 320 GB/s. Splitting the
work into batches preserves the lower bound on total width because
the product of the batch moduli is divisible by the global lcm.
This estimate applies to materializing the residues at each step.
An efficient scalar extraction or stronger selector is still needed.
[T4 bandwidth](https://www.nvidia.com/en-us/data-center/tesla-t4/)

## Replay

Run in this directory with the viewer in its original Pictures folder.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_record_pixels.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_record_reflection.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_record_control.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with matplotlib==3.11.2 --with numpy==2.5.5 --python 3.12 python -B -u grid_record_picture.py
~~~
