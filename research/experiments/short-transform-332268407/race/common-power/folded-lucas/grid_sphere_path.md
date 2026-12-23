# Following paths from Prime Grid into a larger sphere

Starting at **1,447 prime pixels**, the paths took 2,253 steps
through proven composites and reached 1,447 distinct endpoints with more than
100 million digits each. Of these, **1,194** passed trial division
through 251, compared with **343** at the first step alone. The
gain of 3.48 times counts survivors per starting pixel. We could
also generate extra positions from other starting points.
The experiment gives no evidence of a comparable increase in
primality per survivor.

On six smaller extension lengths, 1,015 of 11,010 survivors were
prime, compared with 817 of 9,129 screened random incidences. The
walk has an exact symmetry that preserves a uniform distribution
on its open incidences. The prime-pixel starting points give a
specific subset of these. [Replay](grid_sphere_path.py) ·
[Prime Grid](<../../../../../../Explore Prime Grid.html>) ·
[Graph and representation counts](grid_sphere_formprobe.md)

## One path from the viewer

Search for **425716063** at zero-based position **(9185, 3391)** in
the upper half. Here
\[
  425716063=2^{29}-10543^2=8293^2+6\cdot7713^2.
\]
Use the extension below with \(d=27\), \(k=12303439\),
\(e=dk+2=332192855\). The first 14 positions have these respective
prime divisors, each dividing exactly once.

~~~text
7  7  7  7  31  7  7  73  7  31  7  7  7  7
~~~

The fifteenth position passes the screen. Its value divided by
\(2^e\) is between 0.30139730 and 0.30139731 and its residue modulo
\(2^{61}-1\) is 668923284754883558. The code reconstructs it from
the three small coordinates and k. Its primality remains open.

## The path matching

An incidence at z is a positive triple \((x,y,z)\) satisfying
\[
 x^2+6y^2+z^2=2^e,\qquad n_z=2^e-z^2,\qquad e\ge5\text{ odd}.
\]
Use odd coordinates. Identify independent changes of sign, keeping
signed representatives during arithmetic. Crossing the edge swaps
x and z. A loop \(x=z\) would require \(x^2+3y^2=2^{e-1}\),
which fails modulo eight for odd x and y.

At z, take the smallest prime \(p\le251\) of valuation exactly one
in \(n_z\). Necessarily \(p=1,7\bmod24\). Indeed three divides
neither x nor z by the norm equation. For every prime divisor of
\(n_z\), two is a square because \(z^2=2^e\bmod p\).
At valuation one the coordinates x and y are both units at p, and
\(-6\) is also a square. Hence \(-3\) is a square and \(p=1\bmod3\).
For all 12 possible p the replay finds \(p=a^2+6b^2\) directly.
Put \(c=a^2-6b^2,\ s=\pm2ab\). Choose the sign making
\(s x+c y=0\bmod p\), then rotate by
\[
 (x',y')=\frac1p(c x-6s y,\quad s x+c y).
\]
There is exactly one such sign since \(c^2+6s^2=p^2\),
\(x^2=-6y^2\bmod p\), and both c and s are units. The first
numerator also vanishes modulo p. This preserves \(n_z\).
On keeping the output signs, reversing s gives the inverse, which
the same rule chooses at the new pair. Changing either input sign
only changes the output signs. This defines an involution.

Leave an incidence open if there is no pivot p or if the involution
fixes the pair up to signs. The edge crossings form a perfect
matching, and the nonfixed rotations a partial matching. Thus the
components with an open incidence are finite paths with two open
ends. Starting at one end and crossing first pairs it uniquely
with the other end. This is a permutation on the open incidences.
A uniform draw there remains uniform after any such traversal. The
multiplicity per label is important because a composite can have
many incidences. The small replay checked both directions on all
6,774 open incidences among 16,382 total at odd exponents 5 through 29.

## How the prime pixels provide starting points

At exponent \(d+2\), take a visible prime
\(P=2^{d+2}-t^2=a^2+6b^2>251\). For odd k define V and U by
\[
 V+U\sqrt{-P}=2\left(\frac{t+\sqrt{-P}}2\right)^k .
\]
These are odd integers by the Lucas recurrence with trace t and norm
\(2^d\). The lifted incidence \((aU,bU,V)\) satisfies the norm
equation at \(e=dk+2\). Its label \(P U^2\) has no small factor
of valuation one, so it is open. The first crossing gives
\((V,bU,aU)\). Continue with the matching and retain the endpoint
only if its label is coprime to every prime through 251. The final
screen rejects square multiples too.

The replay reads both copies of every source label in the viewer,
checks prime flags with FLINT and uses the [edge tree](grid_sphere_formprobe.md)
to recover the unique representation at each prime. The 803 sources
at d=25 and 1,447 at d=27 serve the reduced tests. At each of k=3 and
7 the exact integer and compressed paths agreed on every step and
final residue for all 2,250 inputs.

## Compressing the path at 100 million digits

Let W be the product of primes through 251 at which two is a square,
and \(M=W^2(2^{61}-1)\). This has 373 bits. Let H be the product
of all pivot primes used so far, including repeats. Power the Lucas
recurrence modulo HM and replay the rotations by exact division.
Each division consumes its pivot in the precision, retaining at least
M at the endpoint. Resuming with a further pivot simply reevaluates
the starting pair at the increased precision. The largest H used had
47 bits. Distinct residues of the squared coordinates modulo
\(2^{61}-1\) certified every rotation to be nonfixed.

An independent calculation powered \(t+\sqrt{-P}\) in a quadratic
ring, multiplied by \(2^{1-k}\), and carried all rotations with a
single final denominator. It verified that each pivot was the least
eligible prime and checked the endpoint residues. These residues
distinguish all 1,447 output integers. For size, raise the complex
unit \((t+i\sqrt P)/2^{(d+2)/2}\) to k with 160-bit ball arithmetic.
Its real and imaginary parts give V and \(U\sqrt P\) scaled by
\(2^{-e/2}\). Propagate the rotations to the final z. Every label
exceeded \(2^{e-32}>10^{100000000}\).

An additional calculation modulo \(2^{32}\) gave \(3\le v_2(n+1)\le11\)
on all 1,194 survivors. They cannot use the [large two-power
certificate](grid_sphere_shortorder.md) of the original signed
strip. The two candidate counts belong to different families.
The overall replay including small checks used 0.45 CPU seconds
in one run, excluding the viewer JavaScript.

## Testing for selection advantage

For each k use both source degrees above. The controls draw two
uniform random binary words per starting point at the destination
degree, with one bit choosing the end of the edge. All control and
walk candidates receive the same trial cutoff. FLINT determines the
primality of each survivor. All walk outputs passing the screen were
distinct within each k.

| k | Walk survivors | Primes | Random survivors | Primes |
|---:|---:|---:|---:|---:|
| 3 | 1,857 | 376 | 1,527 | 269 |
| 5 | 1,809 | 196 | 1,518 | 179 |
| 7 | 1,823 | 131 | 1,514 | 126 |
| 9 | 1,887 | 123 | 1,475 | 91 |
| 11 | 1,831 | 106 | 1,521 | 70 |
| 13 | 1,803 | 83 | 1,574 | 82 |
| Total | 11,010 | 1,015 | 9,129 | 817 |

Using the random rate separately for each k gives 986.78 expected
primes among the walk survivors. The observed ratio to that reference
is 1.029, and the difference changes sign across extension lengths.
Of the 6,909 survivors reached after at least one rotation, 609 were
prime against 597.75 by the same reference. This offers little reason
to spend full primality tests on the lifted endpoints.

Run the command below for the compact prize-size and reduced arithmetic
checks. Append --scaled for the longer prime-rate comparison.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_sphere_path.py
~~~
