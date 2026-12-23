# Changing the slope mask with the period

## Protocol · 2026-12-19

Use the [ordinary slope polynomials](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelterminaltrace.md)
at dyadic period \(P\) and \(n=P/4\). The common maximum
degree is \((n^2-1)/3\). On previous small data the two
children sum to the parent, and the leading branch multiplies
by \(Y^{n^2/4}\). Test whether the degrees of **all** nonzero
binary combinations are precisely the numbers
\(B(k)=\sum_i k_i4^i,\ 0\le k<n\), with \(k_i\) the bits
of \(k\). For the basis test first the mask \(\binom{j}{k}\)
modulo two using the slope \(\pm(1+4j)\), then the labels
\(\pm 5^j\), then the coordinate ratio given by the power
\((1+\sqrt{-6})^{2j+1}\). Check that each indexing is
bijective. A possible outcome is that only the common flag
of nested subspaces agrees across coordinates. Check binary
rank by direct elimination from the highest coefficients
down, and independently by enumerating every mask through
\(P=64\). For a mask that is unequal on some siblings,
test the predicted least degree \(n^2/4\) and whether the
extremal mask can be read from the current norm.

Derive exact polynomial rows from positive pairs, using
the previously proved degree bound. Use periods 4 through
128 for discovery and reserve 256 for testing a formula.
Measure both the number of monomials after cancellation
and the number of selected paired slopes. Compare the
weights against direct pairs in the clipped signed rows
and query halves. Vary the masks with the sampled height
and address, including a deliberately incorrect high bit.
Require an exact identity on every slot or an explicit
bound for missed primes. Compare false marks to the
unweighted parity at identical inputs. A low-degree
identity alone earns no speed credit. Charge evaluation
of the actual scalar and any retained parent contribution.

## Discovery and checks fixed before the larger period

The first direct sweep found the predicted degree list at every
period through 128. The linear and power-of-five labelings
worked on every row. The attempted exponent \(1+2j\) ordering
is a bijection at each period but does not respect reduction
between periods. At \(P=16\) it orders the slopes \(1,5,3,7\)
and the bit-one mask has degree four in place of one. Use
\(1+4j\) for the compatible intrinsic coordinate. The
[degree argument](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarydegree.md) predicts all its
pivots and a stronger block identity. Before the \(P=256\)
check, require every individual polynomial's upper block to
equal its permuted parent. Verify all mask support minima
through 64. By ascending coefficient reduction measure the
dimension of the kernel of the complementary lower block.
The exploratory sweep through 128 found just slope three in
this kernel whenever \(P\ge8\). The reduced space through
128 contained only the pure monomials \(1,Y\). Treat those
two statements as conjectures unless proved.

For the signed comparison take the complete grids at
\(D=8,16,32\), \(T'=12D\), two-slot width, wheel one
and the same miniature clip as the [pullback test](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelterminalpull.md).
Retain a full strip when all its clipped norms are at most
49,135, the coefficient prefix in the slope replay. Use
the paired slope period \(P=D\), \(n=P/4,\ J=n/2\).
On a retained position take
\[
     f=\binom{(z^2-1)/8+(t-1)/4}{J}\bmod2
\]
for signed address \(t\), taking the upper argument modulo
\(n\). Its slope mask can be constructed without the pair
by the known norm class. Check it against direct pairs,
the polynomial sum, the exact common high monomial and its
residual, and all three clipped subintervals. Compare to
inverting the top bit or omitting the residual. Record
missed primes and false positives by direct trial division.
These miniature rows validate identities and give a finite
control for claims of exact prediction. The grade of a prime
at real size needs a separate supply calculation.

The \(D=8\) grid is an empty control. The prescribed height
and address force \(N=15\bmod16\) instead of seven. Add
\(D=64\) under the identical prefix rule for a third
nonempty grid. This choice precedes running the row test.

## Exact separation and its consequences

The [degree and kernel proof](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarydegree.md) establishes
the digit-spread prediction for every binary mask and any
labeling that preserves all the dyadic reductions. At
\(P=2m\ge8\), write \(S=P^2/64\). For a single slope \(c\)
the normalized polynomial has the exact decomposition
\[
 R_{c,P}=Y^S R_{c/(1+m/2),m}+L_c,\qquad \deg L_c<S.
\]
For a mask, sum the lower blocks and XOR the two weights
at each parent in the upper block. A newly distinguished
period requires degree at least \(S\). Equality holds
precisely when every pair of children contributes one.
The whole upper block is then just \(Y^S\).

The lower block has rank \(n-1\), with the **single**
nonzero kernel vector choosing the slope \(\pm3\).
For even-weight masks, let \(k\) be the highest active
binomial index, \(l=n-1-k>0,\ e=\lfloor\log_2 l\rfloor\).
The lower degree is
\[
                 B(k\bmod 2^e)+2((n/2)^2-4^e)/3 .
\]
For odd-weight masks first toggle the singleton at slope
three. The two formulas were found by reducing the full
and residual series independently. The proof uses the
pole filtration of the binary differences, then checks
the physical selector at three. Its low-degree induction
resolves ties in the product of adjacent levels.

It follows that the **only pure monomials** obtainable
at any level are \(1\) and \(Y\). First drop any period
where no siblings are distinguished. At the remaining
period \(P\ge8\) a monomial must have zero lower block,
forcing the singleton three. Its [Fibonacci weight](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelterminalfib.md)
exceeds one for \(P\ge16\). At eight it gives \(Y\),
and at four the full set gives one. In particular, at
\(P\ge16\) any one-child choice has a residual of exact
degree \(S/2\) in addition to its common leading term.
There is no freedom to zero that residual by using the
current row.

### Turning the address mask into an actual coefficient

For any odd \(r,z\) let \(c=\pm r/z\bmod P\). On
\(N=r^2+6z^2=D-1\bmod2D\), \(P\mid D\), one has
\[
                z^2=N/(c^2+6)\bmod 2P .
\]
The positive unit \(c\) is odd and the denominator is
invertible. On \(c=1+4j\), two different values have
\(v_2(c^2-c'^2)=3+v_2(j-j')\). Multiplication by the
common odd \(N\) followed by division by the two odd
denominators preserves this valuation. Hence
\(j\mapsto (z^2-1)/8\bmod n\) preserves the entire flag.
Adding the known \((t-1)/4\) preserves it too. For a supplied
slot the mask in the protocol is therefore a one-child
choice computable from the address and slope class alone.
Enumerating its \(n\) entries costs \(n\) low-precision
evaluations. An implicit representation can use just the
formula, with the cost of summing its selected terms still
to pay.

By Jacobi's cube, \(Y=X^{24}=\sum_{s>0\ {\rm odd}}q^{24s^2}\).
Thus the upper block's terminal bit is the sum of the
ordinary parities at \(N-24S s^2\) over positive odd \(s\),
using zero outside positive energy. We checked this
description separately against the Euler polynomial.
The lower term and the upper term both matter.

## Finite results

The [main replay](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarymoment.py) checked 381
compatible binomial rows, 126 individual upper blocks,
and all 65,809 nonzero masks at periods through 64.
The incompatible chart disagreed on 99 degrees. Every
compatible degree and every minimal slope support
\(n/2^{\operatorname{popcount}(k)}\) agreed with the
theorem. At the reserved period 256 there were 64
independent rows, lower-block rank 63 and largest initial
zero run 1,092 after elimination. At periods 8 through
128 the corresponding longest runs were 1, 4, 17,
68 and 273. The [second replay](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarycheck.py)
verified all 126 residual moment degrees and the
65,808 nonzero masks from periods 8 through 64,
including exactly four nonzero kernel cases.

| \(D\) | Strips | Empty | Slot visits | Positive pairs | Prime visits | Prime visits missed | False masked marks | False ordinary marks |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 8 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| 16 | 192 | 79 | 140 | 156 | 57 | 25 | 22 | 15 |
| 32 | 278 | 159 | 152 | 181 | 50 | 28 | 31 | 15 |
| 64 | 335 | 315 | 20 | 33 | 8 | 1 | 4 | 3 |

Direct pairs, the changed mask and the two polynomial blocks
agreed on all 2,415 queries. The same slots can occur in
more than one query. Inverting the top bit changed 148
slot responses. Dropping the lower block changed 127 and
dropping the upper changed 131. The prime count uses trial
division at every retained toy position. These are a census
of the specified finite controls, with overlapping search
histories and a prefix cut. They give no independent-label
confidence interval or claimed target enrichment. The
[geometric bound](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarygeometry.md) addresses prediction
at production sizes under additional assumptions, and the
[scale tests](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryscale.md) recover all prime marks
and the original composite parity on different inputs.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarymoment.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarycheck.py
~~~

The initial degree, sparse-basis and ascending-pivot probes
through 128 used .19, .38 and .11 M4 CPU seconds, with .23,
.52 and .13 wall seconds. The main program incorporates those
checks with the test at 256. It used .23 CPU seconds, .27 wall
seconds and 37,453,824 bytes peak RSS on Python 3.14.6.
The two second-replay runs are charged in the scale note.
