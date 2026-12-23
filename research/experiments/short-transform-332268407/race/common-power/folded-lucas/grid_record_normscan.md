# Two diagonal pixels rule out two 100-million-digit candidates

In the [two-way viewer](<../../../../../../Explore Prime Grid.html>), search for **522987967** on the upper half. Move 16 pixels right and 16 down to **522463679**. Both numbers are prime. Each divides a different candidate that passed the [previous screen](grid_cube_cross.md). The [magnified overlay](<../../../../../figures/Sixteen steps in Prime Grid.png>) shows the only match between the two 17-by-17 windows.

Across the viewer's full range this calculation rejected **2,721,213 of 15,797,000 candidates** in the [power-of-two family](grid_translate_family.md). That leaves **13,075,787** for further testing. A separate verifier checked every new witness, including those for 190,914 already known composites whose contribution to a parity sum was unresolved.

[Updated mask](grid_record_normscan.bits) · [Factor records](grid_record_normhits.u32le) · [Scan](grid_record_normscan.py) · [Independent checker](grid_record_normcheck.cpp) · [Plot](grid_record_normview.py)

The [second-point construction](grid_record_normblocks.md) recovers every recorded rejection from two shifted blocks per coordinate. Extending that formula to 17 arbitrary positions gives zero additional rejections. The [phase calculation](grid_record_phasepair.md) bounds coincidences between different points and the [signed trace calculation](grid_record_level7_order.md) gives group parities for two broader classes containing 5,230,653 survivors.

## What the spacing tells us

The width is 32,767 so one step down and right in the upper half subtracts 32,768. Write
\[
 P_\pm = 2(16384\pm h)^2-x^2.
\]
For fixed odd \(x\) the gap \(P_+-P_-=4h\cdot32768\) always gives a diagonal displacement of \(4h\) if the row boundary permits it. The example uses \(x=3761,\ h=4\).

| Upper (column, row), from zero | Grid prime \(p\) | \(y\) in \(2y^2-x^2\) | Rejected index \(j\) | \(N_j\bmod p^2\), divided by \(p\) |
|---|---:|---:|---:|---:|
| (22504, 422) | 522,987,967 | 16,388 | 6,226,743 | 205,373,456 |
| (22520, 438) | 522,463,679 | 16,380 | −99,300,415 | 285,864,191 |

The lower half mirrors both coordinates. Each \(N_j\) here has 100,000,010 digits. To verify the factors with small integers, use \(m=p^2\) and compute
\[
 (2^{332192841}\bmod m)-(1+j(2^{166096393}\bmod m))^2\pmod m.
\]
Both remainders are nonzero multiples of \(p\).

The [placement replay](grid_record_normpair.py) calls the viewer's numberAt and smallFactor functions and checks the flags against FLINT. Use positive odd \(x<16384-h\) and discard out-of-range or wrapped pairs. The control multiplies the prime counts of the two sides and divides by the number of placements, within each row of this table. The last two columns use only placements where both values survive trial division through 47.

| Diagonal displacement | Placements | Both prime | Control | Both clear 47 | Control after screen |
|---|---:|---:|---:|---:|---:|
| 4 | 8,031 | 117 | 138.58 | 786 | 112.37 |
| 8 | 7,985 | 157 | 181.87 | 1,033 | 151.74 |
| 12 | 7,947 | 290 | 326.89 | 2,057 | 294.62 |
| 16 | 7,909 | 154 | 176.49 | 1,079 | 150.14 |
| Total | 31,872 | 718 | 823.83 | 4,955 | 708.87 |

Both-prime counts survive the screen by construction. Another reflection uses \(2^{29}-(16384\pm d)^2\) for odd \(1\le d\le2730\), a gap of \(2d\) steps. It produced 27 matches in 1,256 placements. Its screened control predicted 30.42 in 243 placements. The overlap rates provide little evidence for predicting primality. The factor calculation uses every eligible prime, including singletons.

## Reading a divisor directly from the pattern

Put \(r=166096393,\ b=27,\ J=189812531\). The signed index \(j\) ranges from \(-J\) to \(J\) with \(j=3,5,9,11\bmod12\). The candidate is
\[
 N_j=2^{2r+2b+1}-(1+2^r j)^2 .
\]
An odd prime \(p\) dividing this expression must have a square root of two, hence \(p=1,7\bmod8\). A pixel \(p=2y^2-x^2\) with \(0<x<y\) immediately gives \(w=x/y\bmod p\) and both strike classes
\[
                   j=-2^{-r}\pm 2^b w \pmod p .
\]
These two progressions give exactly the indices whose candidates are divisible by that prime.

There is exactly one such pair \(x,y\) at each eligible prime. By the [reduced norm argument](grid_record_pellstrip.md), the two prime ideals in the Euclidean ring \(\mathbb Z[\sqrt2]\) give opposite signs of \(x\) after reduction. The boundary \(x=y\) would give a square and \(x=0\) would give an even prime. A common divisor of \(x,y\) would have its square dividing \(p\).

## Generating the roots by addition

In the Stern–Brocot tree start with the fractions \(a/b'=0/1,\ c/d=1/1\). For their mediant \(x/y=(a+c)/(b'+d)\) track
\[
 L=2b'^2-a^2,\qquad R=2d^2-c^2,\qquad C=2b'd-ac .
\]
Neighbors satisfy \(b'c-ad=1\), so \(C^2-LR=2\). Begin at \((L,R,C)=(2,1,2)\). At each step form
\[
 w=L+C,\quad v=R+C,\quad p=w+v,\qquad
 \text{children }(L,p,w),\ (p,R,v).
\]
Then \(p=2y^2-x^2\) and **\(w^2=Lp+2\)**. Also \(yw=b'p+x\). These relations supply the modular root through three additions. For example the first node gives \(p=7,w=4\). Every reduced fraction between zero and one occurs once. All three entries are positive, so both children increase the pixel value. Prune once \(p>536838145\).

The [tree implementation](grid_record_normtree.h) follows the smaller child in a loop. The larger child is at least twice the current value, since the two children sum to \(4p\). This bounds call depth by the bit length of the viewer limit. A first implementation enumerated \(x,y\) directly and used \(w=(x+p(x^{-1}\bmod y))/y\). Its set of rejected indices agreed exactly with the tree.

## Measurements and verification

The JavaScript row sieve read every label above 16,777,215 through 536,838,145. Among these labels 13,556,203 primes were eligible. The tree checked its root identity at each one and cleared its bit. The final zero bitset verified coverage. The two progressions generated 23,943,881 raw matches before removing repeated and previously resolved labels.

On the same packed pixels and initial candidate masks, one low-priority CPU thread gave the following times. The [baseline](grid_record_normbenchmark.h) uses the prior [modular square root](grid_record_horizon.cpp). Both paths reproduced the same final masks.

| Timed work | Modular method | Addition tree | Ratio |
|---|---:|---:|---:|
| Generate roots and accumulate checksums | 2.4552 s | 0.4808 s | 5.11× |
| Scan including roots, strikes and new witness checks | 5.975 s | 4.165 s | 1.43× |

These times exclude reconstructing the viewer and previous masks, compilation, writing outputs and independent verification. The tree improves one part of trial division. The [final Lucas test](grid_sphere_lucas.md) for a surviving candidate still requires roughly 332 million modular squarings. In the usual independent rough-integer estimate, \(\log(2)e^{-\gamma}\log(10^{100000000})/\log(536838145)\) gives about 4.46 million tests for a 50% chance. The [screening limits](grid_strip_limit.md) explain why extending the same strategy has diminishing returns.

| \(j\bmod12\) | Possible primes | Known square part, parity pending | Parity zero |
|---|---:|---:|---:|
| 3 | 3,267,910 | 228,769 | 28,138,743 |
| 5 | 3,270,365 | 227,874 | 28,137,183 |
| 9 | 3,267,691 | 228,361 | 28,139,370 |
| 11 | 3,269,821 | 228,534 | 28,137,067 |
| Total | 13,075,787 | 913,538 | 112,552,363 |

The 2,912,127 distinct new records contain 2,407,049 distinct prime divisors. For each \(j\) the file holds the first qualifying factor encountered in tree order. The [independent checker](grid_record_normcheck.cpp) sieved primality from scratch and recomputed both powers modulo each \(p^2\). All 2,912,127 recorded factors occur to the first power, settling those parity terms by the [class-order bound](grid_sphere_order.md). In total 13,989,325 terms remain unresolved.

## Using the files

For the [extension through 29 bits](grid_sphere_bucket.md#actual-rational-cells)
use grid_sphere_rational.remaining_labels(). It applies 42 more
verified exclusions to the mask described here.
The [difference scan](grid_sphere_cross.md) extends coverage through
759,250,124 and adds larger divisors with short differences.
Use grid_sphere_cross.remaining_labels() for that list.

The factor records contain a signed 32-bit index followed by an unsigned 32-bit prime, both little-endian. The mask holds four rows in order 3, 5, 9, 11. Each row has 31,635,422 bits packed least-significant bit first with two padding bits at the end. Use the checked reader to obtain the signed indices.

~~~python
from grid_record_normscan import remaining_labels

for residue, labels in remaining_labels():
    print(residue, len(labels))
~~~

The replay verifies the saved digests. The benchmark option also checks the complete scan against the modular baseline. The independent binary checker takes the factor file as its only argument.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_record_normscan.py --benchmark
rtk proxy c++ -O3 -std=c++17 grid_record_normcheck.cpp -o /tmp/grid_record_normcheck
rtk proxy nice -n 19 /tmp/grid_record_normcheck grid_record_normhits.u32le
~~~
