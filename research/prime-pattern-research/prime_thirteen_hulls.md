# How large can the all-prime shape grow?

## Protocol · December 24, 2026

The volume-two box in the [junction](prime_thirteen_junction.py)
admits at least one extension by a mirror pair, giving eleven
prime sites. Fix the existing 13 × 14 × 13 grid and consider convex
hulls of grid points with three-dimensional interior that are
centrally symmetric about a prime grid point. Include every lattice
point inside and on the boundary. Require every included site
to be prime. Maximize the number of sites over all centers, count
all ties as distinct sets of sites, and separately test extensions
of the published box. A single enclosed composite disqualifies a hull.

Use exact determinants on independent triples of opposite pairs.
Check the resulting maxima independently using supporting faces,
recounting sites in their bounding boxes. Verify the displayed
integers with a separate primality test. This is an exploratory
question about a fixed finite grid. No prediction, holdout,
or discovery-cost credit.

## Two ways to reach fifteen

[Try the two tips](https://lucronn.github.io/prime-grid/junction/#fifteen)
or [replay the enumeration](prime_thirteen_hulls.py).

Use zero-based coordinates $(x,a,b)$ with $0\le x,b\le12$ and
$0\le a\le13$. Each site has value

$$
14\,933\,623 + 30\,030x + 363\,836\,195\,652\,930a + 445\,167\,407\,594\,910b.
$$

Among all **convex grid sets containing the original nine-site box**,
exactly two reach 15 primes with every site prime. Their intersection
has 14 primes. One contains the entire five-prime diagonal.

| Site | Grid coordinates | Value |
| --- | --- | ---: |
| Tip 1 | (3, 6, 9) | 6,189,523,857,295,483 |
| Midpoint | (7, 9, 6) | 5,945,530,221,589,663 |
| Tip 2 | (11, 12, 3) | 5,701,536,585,883,843 |

Each step down the table subtracts 243,993,635,705,820. The
midpoint equals $73 \times 81\,445\,619\,473\,831$. The convex hull of
both winning sets contains exactly the 16 primes of their union and
this one composite.

### The 64 shapes

Take the box centered at $(6,6,6)$ with edge vectors $(1,3,0)$,
$(3,-1,-3)$ and $(6,2,-5)$. Their determinant is two. The viewer uses
twice the coordinates of displacement from the center in this edge
basis, sending the corners to $(\pm1,\pm1,\pm1)$. The transformation
preserves lines, midpoints and enclosure.

For each of the 376 primes outside the nine-site box, add just that
point. Test every grid point against the closed supporting half-spaces
of the enlarged box. A facet contains three noncollinear vertices.
Enumerating all such triples and keeping each plane that leaves all
vertices on one side therefore gives an exact containment test. If one
addition encloses a composite, every larger set with that addition
does too.

Exactly seven additions pass. In addition to both tips, these are
$(3,3,8)$, $(4,6,8)$, $(9,5,3)$, $(9,9,4)$ and $(10,8,3)$.
Scan all $2^7$ subsets. Of the 128 generating subsets, 96 give
all-prime hulls. Different subsets can enclose the same sites.

* Tip 1 forces $(4,6,8)$, halfway to box corner $(5,6,7)$.
* Tip 2 forces $(9,9,4)$, halfway to box corner $(7,6,5)$.
* The two tips together force the composite midpoint.

The exhaustive scan checks these implications suffice to construct
every all-prime set. Each tip and its forced site have three states,
from neither to the forced site alone to both. Exclude the case with
both tips. The remaining three extras can be chosen freely, giving
$2^3(3^2-1)=64$ distinct sets. By size 9 through 15, their counts
are **1, 5, 12, 18, 17, 9, 2**. The last two are the only maximal sets
under inclusion. This count requires the original box.

### Independent check of individual additions

In straightened coordinates the hull of the cube and one point $p$
is the cube plus pyramids over its visible faces. For each coordinate
$i$ with $M=|p_i|>1$, set $m=\operatorname{sgn}(p_i)x_i$.
A point $x$ lies in this pyramid precisely when $1\le m\le M$ and

$$
|(M-1)x_j-(m-1)p_j|\le M-m
$$

for both remaining coordinates $j$. This follows by interpolating
between the square face at $m=1$ and the tip at $m=M$. A second
implementation tested the composites this way and recovered the
same seven possible additions.

## The symmetric maximum over the entire grid

Allow any of the 385 primes to be the center. Require a
three-dimensional convex shape invariant under reflection through
that center. Count all its grid points, including the boundary, and
require them all to be prime. The unique largest set has **11 sites**.
It extends the nine-site box with mirror pair 3, the primes
4,652,847,862,741,783 and 5,055,195,406,459,903. Its full list
of mirror pairs in increasing gap order is 3, 8, 13, 16, 21 in the
[35-pair viewer](https://lucronn.github.io/prime-grid/junction/#star).

### Search proof

The lattice sites in any qualifying convex shape have a convex hull
with the same sites. Its sites consist of the prime center and
opposite pairs. Write signed pair displacements as $\pm u_i$.
For a full-dimensional hull, every point belongs to the hull
of **three independent pairs**. Extend the ray from the center to
the boundary and choose a triangular piece of the face containing the
boundary point, triangulating with face vertices. The face plane
misses the interior center, so the three vertex displacements are
independent. The tetrahedron made of the center and the triangle
lies in their six-vertex hull. The center itself belongs to every
such hull.

For three independent displacements $u,v,w$ a displacement $d$ is
in their six-vertex hull exactly when the sum of its absolute basis
coordinates is at most one. Clearing the denominator gives

$$
|\det(d,v,w)| + |\det(u,d,w)| + |\det(u,v,d)| \le |\det(u,v,w)|.
$$

Thus a set of pairs spanning three dimensions works exactly when
every independent triple passes the composite exclusion test.
Every composite inside a symmetric hull has its reflection in the
grid, so only those with in-grid reflections need checking. All
coordinates are small integers and the determinants fit in 32 bits.

We counted 1,370 pairs across all prime centers and 25,931 independent
triples, of which 240 passed. Extend sorted pair lists, retaining
a next pair only if it makes no failed triple with earlier pairs.
Prune only when the remaining pairs cannot even tie the current best.
A maximum includes every enclosed prime pair because adding it leaves
the hull unchanged. The unique best set has five pairs.

### Independent maximum check

A separate enumeration checked radial segments and planar diamonds
first. For independent displacements $u,v$, the diamond with vertices
$\pm u,\pm v$ has area $2\gcd(u\times v)$ measured in fundamental
cells of its plane. Here the gcd uses all three components. Pick's
theorem and the boundary lattice lengths give its site count.
Requiring all its sites to be prime gives a necessary pairwise
compatibility test. The independent search retained 4,282 compatible
sets of five pairs, 1,435 of six and 186 of seven, with none larger.
It checked supporting planes and integer scanlines for full-dimensional
sets, looking for exactly the stated sites. It found the same unique
winner, with ten vertices, twelve triangular faces and two quadrilateral
faces.

### Reproduction and scope

From the directory containing the script, run

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 \
  uv run --no-project --python 3.12 --with gmpy2==2.3.2 --with python-flint==0.9.0 \
  --with numpy==2.5.5 python -B -W error prime_thirteen_hulls.py
```

The run took 0.80 CPU seconds and 1.10
elapsed on an M4, with peak resident memory 65,961,984 bytes. The
independent maximum search took 0.39 CPU seconds. The browser checks
in [check_examples.py](https://github.com/lucronn/prime-grid/blob/main/tests/check_examples.py) independently
check all 2,366 values by deterministic Miller–Rabin below $2^{64}$
and inspect every point in the 65 viewer states. These finite-grid
counts give no measured change to the cost of finding a 100-million-digit
prime.
