# What the Prime Grid can locate

I used the 28,191,098 distinct prime pixels as addresses for a new
set of large candidates. A single exact greatest common divisor
would give their prime count and, for up to 17 hits, every location.
Computing that gcd from two small residues fails even on a 5×3 grid.
The dense batch needs at least **1.17 PB for one residue**.
[Replay](grid_sphere_bandgrid.py) · [Prime Grid](<../../../../../../Explore Prime Grid.html>)

## Four checked exclusions at prize size

Each pixel below is prime. Each corresponding large candidate is
composite. The last two share the same divisor. The replay solves a
linear congruence in the row coordinate for each column and each
of the first 27 primes \(p>220000000\) with \((p-1)/2\) also prime.
It checks the viewer's number and primality functions in both halves,
then builds each of these four full integers and verifies zero remainder.

| Pixel value | Upper (x, y) | Lower (x, y) | Signed label j | Candidate bits | Divisor |
|---:|---:|---:|---:|---:|---:|
| 382,611,511 | (25132, 4706) | (7634, 28060) | −186689397 | 332,192,837 | 220,004,507 |
| 9,662,329 | (20320, 16088) | (12446, 16678) | −187286613 | 332,192,836 | 220,004,579 |
| 221,323,211 | (1491, 9629) | (31275, 23137) | −189621561 | 332,192,833 | 220,012,427 |
| 532,889,209 | (16896, 120) | (15870, 32646) | −187713669 | 332,192,836 | 220,012,427 |

These exclusions apply to the new assignment below. The original
[screened strip](grid_sphere_orbitsigns.md) uses different integers.

## Mapping the picture

Set \(W=32767,\ a_{\max}=536838145\). In upper coordinates let
\(a=a_{\max}-x-Wy\), with \(0\le x<W,\ 0\le y<16384\).
The valid half ends at the center pixel with value 1. Its reflection
repeats the same values. The rectangle uses 16,383 extra entries
with \(a\le0\) as padding for the product. Take the
first W negative labels \(j_x\) in ascending order from the saved
class 3 modulo 12. Use the [rotated family](grid_sphere_bandrotate.md)
with \(r=166096393,\ b=27,\ s=2b+6,\ Q=2^{2b+1}\).
\[
 N(j,C)=1+2^{r+1}h,\qquad h=2^{r-1}(Q-j^2)-j+2^{s-1}C.
\]
Write \(C=C_0+L(k_x+vy)\) with the original rotation's \(C_0\)
and primorial L through 110 million. Define
\(q=110000017,\ f=2^{521}-1,\ M=q^2 f,\ D=2^{r+s}L\).
For each top-row value choose the least \(k_x\ge0\) solving
\[
 N(j_x,C_0)+D k_x\equiv
 \begin{cases}1+q\bmod q^2,\\a_{\max}-x\bmod f.\end{cases}
\]
Choose the least positive v making \(Dv=0\bmod q^2\) and
\(Dv=-W\bmod f\). Both follow from the Chinese remainder theorem
since \(D\) is a unit modulo M. At every position the integer is
therefore \(1+q\bmod q^2\) and \(a\bmod f\).
The largest index has 588 bits, within the available 7,406,706.
The low bits of h determine j, and positive v makes the rows
distinct at a fixed j.

## What the exact gcd would reveal

Let P be the product of N over the **prime addresses** only. Form
\(A=\prod_{x,y}(1+3^{2^rh_{xy}})\) over the entire rectangle,
including every unused position. Then
\[
 G=\gcd(P,A)=\prod_{a\ \mathrm{prime},\ N_a\ \mathrm{prime}} N_a.
\]
For a prime candidate its own factor vanishes by Euler's criterion
since \(N=5\bmod12\). Any odd prime dividing any factor of A has
\(2^{r+1}\) dividing its predecessor by the order of 3. The
[proper-divisor exclusion](grid_sphere_bandrotate.md#why-the-scalar-test-is-exact)
rules this out at every composite N. It also prevents prime
candidates dividing other positions. Repeated factors among composites
are harmless.

The count is \(((G\bmod q^2)-1)/q\), since it is below q. For up
to 17 hits their pixel labels multiply to an integer less than
\(2^{493}<f\). Hence \(G\bmod f\) gives this product exactly.
Its distinct prime factors are the pixel values. At 18 or more
the replay returns just the count. It checked synthetic readouts
for every count from zero to 18.

### Why reducing first fails

For a small control take \(r=85,\ b=4,\ C_0=271,\ L=2310,\)
\(j=(-21,-15,-13,-9,-7),\ a_{\max}=13,\ q=13,\ f=65537\)
with three rows. After solving for the starting indices, add
\(m M\,\mathrm{lcm}(q(q-1), f-1)\) to every index. This preserves
every N modulo M and every power of 3 modulo M, by Euler's theorem.
The raw integer inputs always satisfy
\[
 (P\bmod M,A\bmod M)=(5797286,950286),\qquad M=11075753.
\]

| m | Prime positions | \(G\bmod M\) |
|---:|---|---:|
| 0 | none | 1 |
| 11 | 7 | 8,847,502 |
| 100 | 3, 7 | 10,748,089 |

Across \(0\le m\le100\), 88 grids had zero hits, 12 had one and
one had two. Composite positions shared divisors in 12 grids.
In every case the full gcd recovered the right prime product.
FLINT checked the primality decisions on all 1,515 positions.
The two raw input residues alone cannot determine the answer.

## Shared work and its cost

With the following four common powers modulo P,
\[
 X=3^{2^r},\quad Y=3^{2^{2r-1}},\quad
 U=3^{2^{r+s-1}C_0},\quad Z=3^{2^{r+s-1}L},
\]
the terms are \(1+B_x V^y\), where
\(B_x=Y^{Q-j_x^2}X^{-j_x}UZ^{k_x}\) and \(V=Z^v\).
Build \(F(t)=\prod_x(1+B_x t)\) by a balanced tree. A
[rectangular convolution](grid_radial_chirp.py) then evaluates all
\(F(V^y)\) up to invertible scaling, using the same
[triangular exponent identity](grid_radial_chirp.md#evaluation-by-blocks).
This shares the last product across 536,854,528 positions.

At the verified divisor \(p=220012427\), reducing the exponents
modulo \(p-1\) gives \(V=2601870\) of order 110,006,213 and
\(A\bmod p=82489071\). FLINT's general multipoint evaluation agreed
on all 16,384 rows. Direct powering checked the first, middle and
last rows. Building the polynomial, convolving and checking all rows
took 0.157 CPU seconds at this small p. This checks one known divisor
of P. The corresponding calculation modulo P remains unevaluated.

For the actual batch the [eight-bit bucket schedule](grid_radial_order_tree.py)
would use 332,192,784 squarings plus 39,516,907 products for the four
common powers. This counts the nonzero bytes plus the largest byte
minus two for each exponent, with one shared chain of squares.
Binary powers for the columns and v cost at most another 43,122,522
products before polynomial work, since the three column exponents
have at most 55, 28 and 575 bits and v has at most 575 bits.

Every selected N exceeds \(2^{2r+26}\). Thus a fixed-width residue
modulo P needs at least 1,170,610,014,748,447 bytes. A dense array
of W+1 coefficients exceeds 38 exabytes. Writing just one full
residue per shared squaring at 320 GB/s takes over **38,507 T4-years**
for the entire grid, excluding reads, arithmetic and the gcd. The
estimate assumes dense writes after each square. It prices this
implementation and this batch only. [T4 bandwidth](https://www.nvidia.com/en-us/data-center/tesla-t4/)

The [overlap replication](grid_twin_rectangles.md#fourth-test-and-pooled-sanity-check)
found 967,758 hits versus 968,233.69 expected after small-factor
screening. The [uniform sampling bound](grid_sphere_rotateodds.md)
concerns a random band. The deterministic assignment here has no
measured advantage in prime selection.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_sphere_bandgrid.py
~~~
