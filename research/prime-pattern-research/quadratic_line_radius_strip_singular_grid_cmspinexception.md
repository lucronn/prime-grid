# Listing only the exceptional short trace pairs

## Protocol · 2026-12-19

The [one-line solver](quadratic_line_radius_strip_singular_grid_cmspinline.md)
guarantees two or fewer intersections except at high
cross valuation. In every such exception the product
of the short traces agrees with the requested signed
address on \(2r\) low bits, where the production
choice is \(r=55496857\). Replace the full first-side
loop by \(2^{r-2}\) low seeds and a linear lattice
in each. Test whether their exact rectangle scans,
including all empty lines and all hit multiplicities,
can be bounded by \(2^{K/3+O(\log K)}\) bit operations
at fixed lag. Use a divisor **bound** on each progression
with the [prefix argument](quadratic_line_radius_strip_singular_grid_cmgramsum.md)
and a separate bound on line visits. Include a direct
endpoint test of the signed residue, the two label
ranges and all high-cross hits. Price what the method
contributes to a complete query.

Use \(K=6,8,10,12\) first, then 14 and 16.
Check every address through \(r=4\) wherever
\(2\le r\le K/2\), with further distributed addresses
through \(r=K/2\). Compare pair sets to a direct
rectangle scan. Also compare the high-cross word
subset through \(K=12\) with the product criterion
at every such width by generating all palindromes.
Test that dropping the linear carry fails and that
a maximum of one point per line fails where dense.
Record truly empty lines and any excess candidates
from retaining only the product congruence. Require
one discrepancy to reject any proposed identity.
No target powers, model training, GPU or cloud.

### Sharper bound after the first replay

Divide every homogeneous lattice by \(2^r\) and let
\(\lambda\) denote its shortest length. For every
fixed \(w\) the slopes are \(-w/t_0^2\bmod2^r\).
Predict that the number of seeds with \(\lambda\le L\)
is at most \(32L^2\), by summing the common dyadic
valuation of both coordinates of a prospective short
vector. This should bound the total inverse shortest
length by \(O(2^{r/2})\), and give a uniform
area estimate with an absolute error of order
\(2^{(K-r)/2}+2^r\) for the full product rectangle,
even without an average over \(w\). Prove explicit
constants, compare integer counts with the exact area
and check the short-vector distribution on every
\(w=1\bmod4\) through seed precision eight, then at
fresh precisions nine through twelve using one sign
class representative for each slope multiset.
Check at least one case where a single anomalously
short vector defeats a per-seed square-root estimate.

## One lifted product lattice per low seed

Write \(Q=2^r,\ r\ge2,\ w=1\bmod4\) and keep
the raw short signed ranges
\[
 t,v=1\bmod4,\qquad |t|<2^{K/2+1},\quad |v|<2^{(K+3)/2}.
\]
For \(2r\le K\) and an actual pair with long signed
trace \(z=w\bmod Q^2\), the [cross identity](quadratic_line_radius_strip_singular_grid_cmspinline.md)
implies
\[
                   tv=w\bmod Q^2
                 \quad\Longleftrightarrow\quad 2^{r+1}\mid u .
\]
Indeed in equation (5) there the term \(5u^2/4\)
is the only one possibly below order \(2r\).
The product congruence alone allows many false matches
before the long trace is checked. It suffices to
enumerate these pairs to capture every high-valuation
exception.

Choose \(0\le t_0<Q,\ t_0=1\bmod4\), then
\(v_0=wt_0^{-1}\bmod Q\) in the same range.
Writing \(t=t_0+Qx,\ v=v_0+Qy\) leaves the exact
affine condition
\[
     y=t_0^{-1}(w-t_0v_0)/Q -v_0t_0^{-1}x\bmod Q.              \tag{1}
\]
In the first term divide the integer difference by
\(Q\) before multiplying by the inverse. The
homogeneous lattice in \(x,y\) has determinant \(Q\)
and slope \(-w/t_0^2\bmod Q\). In original
coordinates the determinant is \(Q^3\). The
[replay](quadratic_line_radius_strip_singular_grid_cmspinexception.py)
uses the [Gauss reduction](quadratic_line_radius_strip_annulus.py)
and advances through parallel lines in the enclosing
disk. Two linear intervals per line give all integer
points of the rectangle. One can stream these
points to the remaining checks. The small replay
keeps a set for comparison with the direct list.

### First bound via divisors

Put \(Z=2^{K+4-2r},\ \alpha=(K+3)/\log_2 Z\).
There are fewer than \(Z\) possible signed products
\(T=tv\) at the production parameters, by the interval
\(|T|<2^{K+5/2}\) and the step \(Q^2\).
For each fixed product the positive divisor \(|t|\)
fixes its sign by the residue modulo four, so there
are at most \(\tau(|T|)\) possible pairs.
Apply the [fractional prefix argument](quadratic_line_radius_strip_singular_grid_cmgramsum.md)
when \(\alpha\ge1,\ 2^\alpha\le9\).
Each odd divisor \(d\le Z\) now has just one
root along the linear progression of products and
hence at most \(2Z/d\) representatives.
The inequality \(\tau(d)^\alpha\le\tau_9(d)\)
follows from the same convexity proof at each prime.
The total number of pairs is at most
\[
                     2^{\alpha+1} Z(1+\log Z)^9 .
\]
For the present use this estimate is superseded by
the two-sided geometric count below.

## A uniform area estimate for every start

Use scaled \(x,y\) coordinates in (1). Let
\(\lambda\) be the shortest nonzero lattice length
at a given seed. The number of seeds with
\(\lambda\le L\) satisfies
\[
                N(L)\le\min(Q/4,\,8L^2).                     \tag{2}
\]
For \(L<Q\), both coordinates \(a,b\) of a short
nonzero vector must be nonzero and their two-adic
valuations must be the same \(j<r\), since the
slope is a unit. Orient \(a>0\). There are at
most \(2(L/2^j)^2\) candidate vectors for each \(j\).
After division by \(2^j\) the relation
\(t_0^2 b=-w a\bmod Q\) specifies an odd square
modulo \(2^{r-j}\). At most two roots in the
class one modulo four occur before lifting back
to the full \(r\) bits. The same upper bound
works for one or two bits. Thus at most \(2\cdot2^j\)
seeds per vector work. Summing gives (2).
For \(L\ge Q\) the seed count suffices.
Integrating \(N(L)/L^2\) over the positive reals
at the crossover of the two bounds gives
\[
                       \sum_{t_0}\lambda^{-1}\le 2\sqrt{2Q}.
\]

The translated rectangle has enclosing radius
\(R=\sqrt{12}\,2^{K/2}/Q\) and area
\(4\sqrt{32}\,2^K/Q^2\) in scaled coordinates.
Each line parallel to the shortest vector has
point spacing \(\lambda\), and consecutive lines
are spaced \(Q/\lambda\) apart. The point count
on each chord differs from its length divided
by \(\lambda\) by at most one. At most
\(1+2R\lambda/Q\) lines meet the disk. The
length of the parallel chord is unimodal as its
offset varies. For example convexity of the
rectangle gives concavity of these lengths between
the supporting lines. Each positive superlevel
set is therefore an interval. Its grid count differs
from length divided by \(Q/\lambda\) by at most
one. Integrating this bound from zero to the maximum
chord length, at most \(2R\), gives a further
\(2R/\lambda\) error after rescaling to a point
count. Since \(\lambda^2\le2Q/\sqrt3\), total
error per seed is at most \(1+5R/\lambda\).

Summing (2) and the area divided by determinant
over the \(Q/4\) seeds gives the bound for the
number \(C_w\) of raw product pairs
\[
 \boxed{\left|C_w-\sqrt{32}\,2^{K-2r}\right|
               \le 2^{r-2}+10\sqrt{24}\,2^{(K-r)/2}.}          \tag{3}
\]
This holds separately at every prescribed \(w\).
The same error bound covers all disk line visits
alone, including empty ones. A uniform per-seed
estimate with a constant error would fail. For
\(K=3r,\ r\ge6\) even and \(w=t_0=v_0=1\),
just \(y=-x\) supplies \(4\sqrt Q\) points in
that seed versus a full area term of \(4\sqrt{32}\).

## Size, replay and cost

At [lag 22](quadratic_line_radius_strip_singular_grid_cmlength.md)
take \(K=166490646,\ r=55496857\). The first
exceptional cross valuation is \(r+1\). The
production scan uses \(2^{55496855}\) seeds,
fewer than \(2^{55496896}\) parallel lines and
\[
          C_w=2^{55496934.5}(1+\varepsilon_w),\qquad
                     |\varepsilon_w|<4.5\cdot 10^{-11}.
\]
The divisor upper bound alone is below \(2^{55497167}\).
At fixed lag this gives \(2^{K/3+O(\log K)}\)
bit operations to list and check just the exceptional
pairs, allowing a polynomial bit cost per seed,
line, point and each of the boundedly many direct
lifts. It can use polynomial working memory by
streaming. The former scan visited \(2^{K/2}\)
first-side labels. Even this sharper raw count
exceeds the traffic allowance by a large margin.
The set still needs the full norm and multiplicity
checks, and the regular lower valuations need a
separate computation. Equation (3) measures raw
pairs, with no primality or independence hypothesis.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_grid_cmspinexception.py
~~~

All 480 address scans matched independent rectangles
including the fresh 196 at heights fourteen and
sixteen. There were 2,328 seeds and 14,882 lines,
1,253 of them empty. The 373,149 emitted pairs
included 359,520 beyond the first on a line.
Discarding the carry lost 318,818. On 25,472
actual word-pair and precision checks all 5,200
high-cross cases agreed with the product test at
the correct address. Omitting the test on the long
trace would admit 11,578 mismatches in the tested
address lists.

Every one of 1,973 short-vector thresholds in 135
distributions obeyed (2), as did all inverse-length
bounds. Through precision eight all starts were used.
At nine through twelve the two representative classes
modulo eight suffice for the slope multisets, since
the ratio of two starts in the same class is a square
of a unit one modulo four. The four constructed
dense lines gave the predicted excess. The two runs
used .58 and .65 M4 CPU seconds, .59 and .67 wall.
Total **1.23 M4 CPU seconds**, 1.26 summed wall,
peak RSS 84,721,664 bytes. No production search
powers or accelerator.
