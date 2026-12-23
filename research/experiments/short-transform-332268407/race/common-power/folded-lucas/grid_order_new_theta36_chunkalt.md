# What the sixfold overlap pattern detects

On the [thin grid](grid_order_new_theta36_chunks.md), the first
**74,976,135 sites** of an expanding triangular patch have exactly
the same marks for every candidate at fixed weight. In the unshifted
picture, expanding a disk until its first mark detects exactly the
first trial prime that rules a position out. The complete picture
gives the prime bit and weighted sums, but has more than
\(10^{99999999}\) sites even for one label. [Replay](grid_order_new_theta36_chunkalt.py)

One [boundary row](grid_order_new_theta36_orbitcancel.md) gives the
complete answer. Its length still grows as the square root of the
candidate. The tested [distant patches](grid_order_new_theta36_sparseprobe.md)
contain only previously known screening information. The [best shift](grid_order_new_theta36_annulus.md)
gave 165 matches against 166.74 expected on two further intervals.

## A weighted overlap test

Write \(n=n_b=1+3k^2,\ k=2Qb,\ Q=3^{36539381}R\), using the
split-prime wheel through \(Y=150000000\). Every prime divisor p
exceeds Y and is one modulo three. A proper power \(n=z^\ell\) with
prime exponent is impossible. A square fails modulo eight. For odd
\(\ell\), lifting gives \(v_3(z-1)=2e+1-v_3(\ell)\ge2e\), where
\(e=36539381\), since \(z=1\bmod3\). Thus \(n>F^3/27\) for
\(F=3^{2e+1}\), contradicting \(n=1+AFb^2<2^{-79}F^3\) from
the [checked inequality](grid_order_new_theta36_chunks.md#prime-certificate-when-f-is-below-the-square-root)
\(A/F^2<2^{-136}\).

Put \(\zeta=(1+3k)/2\bmod n\). It satisfies
\(\zeta^2-\zeta+1=0\) and has order six at every p. Choose any
weight \(w_b\in\{0,1,2\}\). Form the offsets
\[
 D_b=\{0\}\cup\{j\zeta^i:1\le j\le w_b,\ 0\le i<6\}.
\]
Mark x if at least one of the shifted sites \(x+d,\ d\in D_b\),
is a nonunit modulo n. The offsets are distinct at every p, since
a coincidence between the two rings would give \(p\mid 2^6-1=63\).

The total over one period is
\[
 n-\prod_{p^a\parallel n}p^{a-1}(p-1-6w_b).
\]
This follows by counting unmarked sites locally, then using CRT.
At a prime the total is \(1+6w_b\). At a composite it is one
modulo nine, since at least two factors in the product are multiples
of three. The origin always marks. All other sites have free orbits
of size six under rotation by \(\zeta\), preserving the mark.
Counting just one site per nonzero orbit gives a number \(S_b\)
with
\[
 \sum_b S_b=\sum_b w_b[n_b\text{ prime}]\pmod3.
\]
This sum does not require mutually coprime labels.

## An explicit common grid

Use \(\xi=(1+\sqrt{-3})/2\) over the complex numbers. Map
\(a+c\xi\) to \(a+c\zeta\bmod n\). The kernel is the ideal generated
by \(u=1+k\sqrt{-3}\) since it vanishes and has norm n. Take
\[
 a\ge1,\qquad c\ge0,\qquad
 a+c<k\quad\text{or}\quad (a+c=k,\ a\le k/2),
\]
with both sign restrictions applied in both cases.

Each site lies strictly closer to zero than to any other kernel
point. For the six nearest neighbors this says the absolute values
of the following doubled inner products against \(u,\xi u,(1-\xi)u\)
are below n, directly from the bounds on a and c.
\[
 2a+(1+3k)c,\qquad(1-3k)a+2c,\qquad(1+3k)a+(3k-1)c .
\]
All further kernel points have length at least \(\sqrt{3n}>2k\).
Thus the sites and their rotations represent different residues,
since the sector contains just one of its two bounding rays.
Their sixfold count is \(6k^2/2=n-1\), giving full coverage.

Pair the rows \(a+c=s\) and \(a+c=k-s\) for \(1\le s<k/2\).
Pair the remaining rows \(k/2\) and k. Each pair has k sites.
This gives a \(Qb\) by \(2Qb\) rectangle, or one common Q by
\(2Q\) grid with \(b^2\) sites per cell in layer b.

## How far out is the first new mark?

For \(a+c\le12245\) the norm of any shifted point is at most
\((12245+2)^2\le Y\). A nonzero point with such a norm is a unit
on every layer. Only cancellation to zero can mark, at \(c=0\)
and \(1\le a\le w_b\). This applies even to all the
[known composites](grid_order_new_theta36_chunkextend.md).

At weight zero, an unshifted mark implies that some prime divisor
of n divides \(a^2+ac+c^2\). Conversely let p be the smallest prime
dividing a composite n. The kernel of reduction to p is an ideal
of index p in the Euclidean Eisenstein ring, hence has a generator
of norm p. Since \(p\le\sqrt n\), its length is below
\(\sqrt n/2\), so it lies strictly inside the same nearest-point
region. Its rotation in the sector must occur in the rectangle by
full coverage and uniqueness. Thus the first squared radius marked
is exactly p. A prime has no unshifted marks in the rectangle.

## Reduced check

For \(Q=3,9\), take \(b\) coprime to 30, \(n\le300000\) and
\(7\nmid n\). GMP excluded proper powers. Across 14 labels the
replay enumerated all 1,683,720 nonzero residues once under rotation,
checked the count at all three weights against unfurled periods,
and compared each first radius to trial division. All **177,174**
assignments of weights within the two grids agreed with independent
FLINT primality, including all three possible answers. The run used
0.221 CPU seconds.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_order_new_theta36_chunkalt.py
~~~
