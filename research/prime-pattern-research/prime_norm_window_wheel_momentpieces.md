# Splitting the vertical power curve into affine pieces

## Protocol · December 20, 2026

Start with the [index-32 result](prime_norm_window_wheel_moments8.md).
Can unions of dyadic affine hulls buy a further exponent
change? Work with the full unrestricted four-power curve
at a fixed target modulo \(2^j\) and keep the real box and
wheel separate. Compare with the single affine hull and
charge the number of separate bases as well as the number
of translates.

1. For \(M=2^d\) pieces fixing the vertical coordinate
   modulo \(M\), compute the exact homogeneous index of
   each using factorials and a binomial change of basis.
   Check whether different pieces can use identical
   homogeneous rows with different constants. Compare
   the physical count \(2^{10b-n}\) per word, the factor
   \(2^{-b}\) in word count and the changed preparation
   count. Charge full work on every piece at fixed
   work risk, rank law and proof budget.
2. For arbitrary subsets use five distinct dyadic residues
   and a Vandermonde determinant to upper-bound each index
   in terms of the density. For a shared homogeneous
   kernel use one character of maximal order on the
   four-power curve. A primitive polynomial of degree at
   most four should have a derivative of valuation at
   most three somewhere, forcing many distinct values.
   Check if one common basis serving \(M\) affine pieces
   can grow its index like \(M^{10}\). Distinguish a
   limit of this accounting argument from a lower bound
   on any search.
3. Test all vertical classes at \(d=0,\ldots,5\) on
   an exact dyadic quotient using Hermite form. Check
   equality at sufficient precision and failure below it,
   repeated kernels, and all nonempty subsets modulo eight.
   Exhaust primitive degree-at-most-four coefficient vectors
   modulo eight, then test their derivative branch at a
   larger precision using complete images on the branch.
   Use a low-priority offline M4 thread, target below one
   CPU second. No large arithmetic, production labels,
   GPU, cloud or training.

## Result

At the same density and work assumptions, prescribing
\(d\) more low bits of the vertical coordinate gives a
factor \(2^{10d}\) per piece, exactly offset by the new
piece count and the cost of coarsening the original word
by \(d\) bits. The number of separate preparations and
the coefficient in the aggregate translate bound both
stay the same. Saving one more bit of preparations raises
the latter coefficient **512-fold**. This comparison
rules out a leading-exponent gain from this use of the
volume bound.

### Individual residue classes

Use the [vertical coordinate proof](prime_norm_window_wheel_moments8.md)
at fixed energy modulo \(2^j\), where \(j\le2b\).
The four remaining entries form
\((L,L^2,L^3,L^4)\). Write \(M=2^d\) here for the
piece count. In a class \(L=c+Mz\) use the unit
triangular coordinate change given by the polynomials
\[
 G_i(L)=\prod_{r=0}^{i-1}(L-c-rM)
       =M^i i!\binom zi,\qquad i=1,2,3,4 .
\]
The affine offset is zero at \(z=0\), and \(z=1,2,3,4\)
give the whole diagonal module by the binomial triangle.
Consequently the index in four dimensions is
\[
 I=\prod_{i=1}^4 2^{\min(j,id+\nu_2(i!))}
       =32 M^{10}\quad\text{if }j\ge4d+3 .
\]
This uses one fixed-energy class. To share it across
panels require \(2^j\) to divide the panel digit step
after division by \(U^2\). Grant free conditioning on
the additional energy bits and ideal translation costs
for the comparison below.

The kernels of different classes are distinct. The
second-coordinate difference in class \(c\) must obey
\(\Delta L^2-(2c+M)\Delta L=0\bmod 2M^2\), where
\(\Delta L^2\) denotes the difference of the squared
entries. Moving from \(c'\) to \(c'+M\) instead gives
\(2(c'-c)M\), nonzero modulo \(2M^2\) for distinct
representatives. Thus the full gain cannot be achieved
by reusing the identical basis with changed constants.
Geometrically, \(z_{\rm spatial}=o_z+UL\), so the
pieces recover the finer low vertical words.

### The work comparison

Increase \(b\) by \(e\). The number of low words
changes by \(2^{-e}\). A separate reduction per piece
changes the number of preparations by \(M2^{-e}\).
The coefficient in the [inverse translate bound](prime_norm_window_wheel_rowinverse.md)
before dividing by the local index grows by \(2^{9e}\)
in aggregate. Relative to index 32, summing the new
coefficients gives
\[
 2^{9e} M\frac{32}{32M^{10}}=2^{9(e-d)}.
\]
At \(e=d\) both ratios are one. At \(e=d+1\) the
preparation ratio is \(1/2\) and this work coefficient
ratio is 512. The scan does not earn credit for
unmeasured differences in the cost of each reduction.
This concerns the resulting sufficient work estimate.
It does not imply a lower bound on actual hits or time.

### Arbitrary affine pieces

Suppose a nonempty subset of the \(2^j\) vertical
residues has density \(\alpha\) and fits an affine
piece of index \(I\). With at least five elements, put
\(k=\lceil\log_2(5/\alpha)\rceil\le j\). The subset
meets at least five residue classes modulo \(2^k\).
Choose a representative from each. The determinant of
the four differences from the first power vector is
the Vandermonde product of the ten pairwise differences.
Each difference has valuation at most \(k-1\), so
\[
 I\le2^{10(k-1)}\le(5/\alpha)^{10}.
\]
Indeed the full integer preimage of the homogeneous
kernel contains all four difference vectors. With fewer
than five elements the bound follows from \(I\le2^{4j}\).

For a cover by \(M\) pieces assign overlaps to any one
piece and omit unused pieces. Convexity gives
\(\sum 1/I_i\ge 5^{-10}\sum\alpha_i^{10}
\ge 5^{-10} M^{-9}\). Even with free basis conditioning,
holding the previous aggregate volume coefficient fixed
requires
\[
 2^e/M\le(5^{10}/32)^{1/9}<4.069 .
\]
The quotient on the left is the saving in the number of
separately prepared pieces. This estimate allows a
constant improvement for general covers. The exclusion
is for an asymptotic gain from the specified index
accounting, not for improved volume estimates.

### One common homogeneous kernel

If all pieces are cosets of one subgroup \(K\) in
\((\mathbb Z/2^j)^4\), let the quotient have exponent
\(2^s\). By the finite abelian group decomposition it
has a cyclic quotient of that order. The induced map
on the curve is
\(f(L)=aL+bL^2+cL^3+d'L^4\bmod 2^s\) with a primitive
coefficient vector when \(s>0\). If the curve is covered
by \(M\) cosets, this polynomial takes at most \(M\)
distinct values.

Some derivative coefficient has valuation at most two.
If \(f'(0),\ldots,f'(3)\) all vanished modulo 16,
the forward-difference expansion in the first four
binomial polynomials would make every ordinary
coefficient divisible by eight, since \(\nu_2(3!)=1\).
Choose an origin \(t\) with \(r=\nu_2(f'(t))\le3\).
On \(L=t+2^{r+1}z\), subtract \(f(t)\) and divide
by \(2^{2r+1}\). This gives a polynomial with odd
linear coefficient and even higher coefficients,
a bijection modulo every power of two by unique bit
lifting. Therefore \(M\ge 2^{s-7}\), including the
trivial small cases. The quotient has at most four
generators, so
\[
                 I\le 2^{4s}\le 2^{28}M^4 .
\]
For \(M\ge16\) this already precludes the full
\(32M^{10}\) index. This bound allows partially reused
bases or further structure in the right-hand sides
outside the stated common-kernel hypothesis.

### Replay and decision

The [finite checks](prime_norm_window_wheel_momentpieces.py)
verified all 63 classes through \(d=5\) using integer
Hermite forms from five and twelve points. At precision
\(4d+2\) each index halved. Every class at each depth
had a different kernel. Over all 255 nonempty subsets
modulo eight the largest indices by cardinality were
4096, 2048, 1024, 1024, 128, 64, 32 and 32.
The 3,840 primitive vectors modulo eight attained
minimum derivative valuations zero through three with
counts 3,072, 576, 176 and 16. The branch images
modulo 512 all had the required sizes and offsets.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B prime_norm_window_wheel_momentpieces.py
~~~

One local M4 run took .15 CPU and .19 wall seconds,
peak RSS 27,344,896 bytes. No cloud, accelerator,
training or production tests. Retain the 20-panel
conditional calculation and the direct calendar.
A different direction is to test whether the exact
real energy interval can restrict the inverse tuples
jointly, before listing individual translated points.
Include the cost of constructing that restriction.
