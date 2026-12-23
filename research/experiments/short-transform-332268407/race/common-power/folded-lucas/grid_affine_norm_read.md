# One angular interval per norm on the affine grid

A shared scan can replace the [42-bit root sum](grid_affine_two_buckets.md)
with two binary-field sums of unrestricted two-square counts. On the same
36,700,160-position sampling plan the chance of certifying a prime
exceeds **53.5865% given the completed scan and up to eight proofs**.
The scan cancels representations directly in a 42-bit accumulator.

On 128 reduced labels, grouping directions with the same squared length
cut interval calculations from **642,944 to 453,888**. At prize size
the grouping saves a factor above **365** in the interval count per
label at fixed angular resolution. Building the table still visits
more than \(2^{110730938}/6\) directions. Even a single label requires
more than \(2^{110730910}\) distinct squared lengths in this scan.
The explicit [root sweep](grid_affine_projection_sum.md) visits
more than \(2^{166096404}\) odd indices. Both costs exceed the search
budget. The prize-size aggregate remains unevaluated.

[Single-threaded calculations and reduced controls](grid_affine_norm_read.py)

## The binary signal

Use the [two-group sampler](grid_affine_two_buckets.md#which-aggregate)
with a fresh certified q, \(N=332192810,\ X=2^N,\ S=1241560320q\),
\(K=\lceil X/S\rceil\), the same residue r, and independent lines
\(n_i=r+S(A+iB)\) conditional on q. Here A is uniform in
\([K,2K)\), B is uniform from 1 through
\(\lfloor K/(2^{18}L)\rfloor\), and \(0\le i<L\).
Strike multiples of primes through \(Y=2^{22}\). Every remaining label
is \(1\bmod256,\ 2\bmod3\), hence odd and nonsquare.

Count all integer pairs \(u>t>0\) with \(u^2+t^2=n\), using both
primitive and imprimitive points. By the [Gaussian count](grid_circle_cube.md#three-selections),
the parity is one at every prime. An inert prime of odd exponent
forces zero points. Otherwise the count is half the product of
\(e+1\) over split prime powers with exponent e. A composite odd
count thus requires one exponent congruent to one modulo four and
all other exponents even. The label has the form \(p s^2\) with
p prime and \(s>Y\).

Start a fresh group at the beginning of each line and after every
g survivors within that line. Assign consecutive nonzero group IDs
across all lines, aborting above \(2^{21}-1\). Interpret the 21 bits
as polynomial coefficients in \(\mathbf F_2[x]/(x^{21}+x^2+1)\).
The replay proves x has order \(2^{21}-1=7^2\cdot127\cdot337\), so
all nonzero elements are powers of x and this is a field. For every
accepted representation XOR the tag \((v,v^3)\) of its group into
a common accumulator. This computes both coordinates with no
per-label counts.

For one or two distinct marked groups, pad a missing group with zero.
Writing the two IDs as u,v, read \(s=u+v,\ t=u^3+v^3\). With
\(s\ne0\), put \(a=1+t/s^3=uv/s^2\). The [half trace](grid_reciprocal_binary.md#geometric-masks)
\(b=\sum_{j=0}^{10}a^{4^j}\) satisfies \(b^2+b=a\) when such a
pair exists. Check that equation and return the nonzero IDs in
\(\{sb,s+sb\}\). On a zero first coordinate or failed check return
no group. Two odd counts in the same group cancel. The success event
below uses at most one in each occupied line. Always verify the
occupants of the returned groups using the
[order and discriminant certificate](grid_radial_order_tree.md#certificate).

## A finite bound on spurious marks

Work on the good-q event from the [weighted estimate](grid_affine_weighted.md),
with failure probability below \(2^{-60}\). Put
\(a_0=(9699690/\varphi(9699690))/\log X\), \(\mu=La_0\) and
\(\mu_+=\mu(1+2^{-58})\). For fixed B and i, vary A over all K
consecutive starts. For \(Y<s\le2^{38000000}\), apply the
[simultaneous window estimate](grid_affine_root_mass.md#controlling-the-main-prime-and-its-multiplicative-shifts)
at \(d=s^2\). The number of labels \(s^2p\) divided by the prime
count is at most
\[
 \frac{(1+2^{-115})(N+2)}
 {(1-2^{-115})(N-76000000)s^2}<\frac{1.3}{s^2}.
\]
If s shares a divisor with S it contributes zero. For larger s,
divisibility by \(s^2\) selects at most \(K/s^2+1\) possible starts,
and \(s<2^{166096406}\). The probability of any extra mark over m
lines is at most
\[
 E=m\left(1.3\mu_+/Y+
 L(2^{-38000000}+2^{166096406}/K)\right).
\]
This uses a union bound with no independence assumption between
positions.

Let P be the prime count of one line. The [prime and marked moments](grid_affine_two_buckets.md#number-of-marks)
give \(E[P]\in[\mu(1-2^{-26}),\mu_+]\) and \(E[P(P-1)]<4\mu^2\),
using the earlier ordered-pair upper bound for all qualifying root
positions, which include every prime. The latter constant fits since
\(3.5\cdot1.13930(1+2^{-58})+L^2 2^{-2047}/\mu^2<4\).
Set \(u=\mu(1-2^{-26})-4\mu^2,\ v=1-\mu_+\). These lower-bound the
probabilities of exactly one prime and of zero primes, respectively.
Independence between lines gives probability at least
\(mu v^{m-2}(v+(m-1)u/2)\) of exactly one or two singleton prime
lines with the others empty. Even repeated labels on different lines
have different group IDs.

Use the same [Bernstein bound on survivor counts](grid_affine_two_buckets.md#overflow-and-verification-costs)
with capacity \(2^{21}-1-m\) groups, reserving one extra group per
line for rounding. Subtract E, overflow, bad-q risk and
\(2g\cdot216697/2^{511}\) for missed certificates.

| Lines | Length | g | Extra mark risk below | Overflow below | Success above |
|---:|---:|---:|---:|---:|---:|
| 1,120 | 32,768 | 4 | 0.000000289 | 0.00000000236 | 53.5865% |
| 320 | 131,072 | 5 | 0.000000331 | 0.000000117 | 55.3488% |
| 384 | 131,072 | 6 | 0.000000397 | 0.00000000481 | 57.3651% |

## Sharing a projection across directions

Take the [Farey cells](grid_circle_farey.md#neighboring-slopes-for-thin-windows)
of order h, with mediant boundaries and left-inclusive ties.
A point in the cell of \(v/d\) has
\[
 D=d^2+v^2,\quad M=du+vt,\quad J=dt-vu,\qquad
 M^2+J^2=Dn,\quad |J|\le u/(h+1).
\]
The cross-product bound follows because the denominators of adjacent
Farey fractions sum to more than h. Store cells together by D, keyed
within that group by \(\rho=-v/d\bmod D\). Each d is invertible
modulo D since \((d,v)=1\). Equal keys force the determinant of the
two directions to be divisible by D. Its absolute value is less
than D because both vectors have length \(\sqrt D\) and lie in the
first octant. Thus each key identifies at most one direction.

For each D and each survivor n, compute one interval of positive M
\[
 Dn-\lfloor n/(h+1)^2\rfloor\le M^2\le Dn.
\]
Only if \(Dn-M^2\) is a square use its signed square roots J, counting
zero once. If M is a unit modulo D there is just one key to look up,
\(J/M\bmod D\). In general the condition is \(J=\rho M\bmod D\).
It ensures integrality of both
\[
                u=(dM-vJ)/D,\qquad t=(vM+dJ)/D .
\]
Check the octant and the cell boundaries by cross multiplication.
Each surviving point then contributes its tag once. This works across
the widely separated labels of arbitrary affine lines.

For a nonunit M, any prime dividing both M and D divides J. If it
does not divide n, the map from \((d,v)\) to \((M,J)\) with fixed
\((u,t)\) is invertible modulo that prime, contradicting primitivity
of \((d,v)\). Therefore skip the case \((D,n)=1\). In the remaining
nonunit cases the replay checks every direction at that D against
the congruence and cell boundaries.

## Counting the intervals at prize size

Set \(h=2^{55365469},\ z=2^{55365400}\), so \(h^6=16X\).
Every primitive D avoids primes three modulo four. Write H(t) for
the number of distinct such direction norms through t. Applying the
[Selberg square](proth_diffusion_fareythin.md#selberg-upper-bound-in-both-boxes)
to integers avoiding these primes gives
\[
 H(t)\le t/G+z^2,\qquad G=\sum_{d\le z}1/\varphi(d)
\]
where d runs over squarefree products of these primes, including one.
Each lcm congruence has rounding error at most one and each weight
has magnitude at most one.

Here \(G\ge\sqrt{\tfrac12\log z}>4380\). To prove it, let
\(\chi_4\) be the nonprincipal character modulo four. The identity
\[
 \sum_{n\ {\rm odd}} n^{-s}
 = L(s,\chi_4)\prod_{p=3\bmod4}\frac{1+p^{-s}}{1-p^{-s}}
\]
holds coefficientwise. Sum coefficients divided by n through z.
Every partial sum of \(\chi_4(j)/j\) is at most one by alternation.
Thus, with m and r supported on primes three modulo four,
\[
 \tfrac12\log z\le\sum_{n\le z,\ n\ {\rm odd}}1/n
 \le\sum_{m\le z}2^{\omega(m)}/m
 \le\sum_{m\le z}\tau(m)/m
 \le\left(\sum_{r\le z}1/r\right)^2\le G^2.
\]
The last bound groups integers by radical and sums all powers.

Consequently \(H(2h^2)<0.000456576h^2\). The ungrouped traversal
uses more than \(h^2/6\) directions by the elementary coprime-pair
bound, giving the factor above 365. Since \(\sqrt n<h^3/2\), the
interval for M contains at most \(1+h/(2\sqrt D)\) integers.
Partial summation using \(H(t)\le t\) through \(z^2\) and the sieve
bound thereafter gives
\[
 \sum_D D^{-1/2}\le 2\sqrt2 h/G+3z.
\]
The number of M tested per survivor is below \(0.000780 h^2\).

The expected fallback cost is below \(10^{-6}h^2\) direction visits
per original position. For fixed B and i, a shared prime \(p>Y\)
has probability at most \(1/p+1/K\) of dividing n. For each d
there are at most \(2(d/p+1)\) possible v with \(p\mid d^2+v^2\),
since \(p\mid d\) is impossible. Including both signs for each M
costs at most \(2+h/d\) per direction. Summing over d gives
\[
 \sum_{Y<p\le2h^2}(1/p+1/K)
 \left((4h^2+2h)/p+(6+2\log h)h\right).
\]
The replay bounds this using sums over all integers.

Finally every prime through \(h^2\) congruent to one modulo four
is the norm of a primitive direction in the list. The [theta estimate](https://arxiv.org/pdf/1802.00085#page=5)
at modulus four gives
\[
 H(2h^2)\ge \frac{h^2}{2\log h}
 \left(\frac12-\frac1{1680\log h}\right)>2^{110730910}.
\]
The grouping reduces interval counts. The table still stores one
entry per direction, so this explicit construction has prohibitive
setup and memory costs.

## Reduced checks

At order 24 all 512 individual counts agreed with direct enumeration.
The labels contained 97 primes and eight extra odd counts. At orders
8, 24 and 32 the shared accumulator received the same 557 points
and returned 95,185,535,139. Repeating each of four singleton lines
twice recovered both of its group IDs. The decoder also passed 512
independent singleton and distinct-pair trials.

On 16 further lines with eight positions each, order 128 gave the
following one-thread measurements including direction setup.

| Sweep | Intervals | M values | Points | 42-bit word | CPU seconds |
|---|---:|---:|---:|---:|---:|
| Per direction | 642,944 | 87,821 | 140 | 2,703,228,931 | 0.1228 |
| Grouped by D | 453,888 | 63,817 | 140 | 2,703,228,931 | 0.0884 |

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_affine_norm_read.py
~~~
