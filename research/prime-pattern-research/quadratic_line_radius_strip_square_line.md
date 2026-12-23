# An entire progression in a Gaussian annulus

## Protocol · 2026-12-18

Keep the deterministic cubic test at seven. Take
\(D=3^{104795164}, P=\prod_{5\le p\le 2^{24}}p\),
\(W=3^bP\) with \(b\) least such that \(W^3\ge D^2\).
Take one class \(C\bmod 8W^2\) with
\(C=5\bmod8,\ C=1\bmod W^2/49,\ C=2\bmod49\).
Use only the labels \(C+8W^2 j\in[D^2/2,D^2)\).
Test whether the square in the step permits an
exact whole-interval count by *one line per
low solution*, without sectors, high tables,
or scanning the labels. Include all seeds,
endpoint rounding, empty lines, placement of
the first label, both signs, setup and pricing.
The target of this experiment is a count of
positive representations before parity.
Require agreement at every tested prefix.

* At heights \(a=5,\ldots,10\) use \(D=3^a\)
  and toy products \(1,5,7,35\). Require
  \(b\ge\lceil a/2\rceil\) as well and use
  \(C=1\bmod W^2\) if seven is absent. Include
  empty populations. Enumerate all low solutions
  by matching two independent square residue
  lists. Check their number against the local
  norm formula. Independently enumerate positive
  odd first coordinates with a square test for
  the second. Check every prefix including empty,
  every prime and every odd composite mark on
  these small ranges. Include seeds for which
  neither coefficient is invertible. Compare
  with the erroneous restrictions to a unit
  first coordinate and to a single point per
  line, using a planted line if necessary.
* Require finite upper bounds on composite
  marks per uniform slot, and enough candidate
  supply for contiguous blocks. Derive the
  seed exponent and reject enumeration for
  production if it exceeds even a one-bit
  bandwidth allowance. No transfer of measured
  density between populations. One low-priority
  M4 thread and miniature arithmetic only.

## Population and false marks

The [dyadic census](quadratic_line_radius_strip_dense.md)
bounds \(\log_2P\) between 23,600,394 and 24,678,263.
In particular \(P^6<D\). Thus \(2b\ge104795164\)
and \(D^{2/3}\le W<3D^{2/3}\). Put \(m=8W^2\).
The number \(H\) of eligible labels differs from
\(D^2/(2m)\) by less than one, so
\[
    D^{2/3}/145 < H < D^{2/3}/15,\qquad
    H>2^{110730920}.
\]
All labels are prime to the primes through
\(B=2^{24}\), each is at least 100 million digits,
and \(N=1\bmod D,\ N=2\bmod7,\ N=5\bmod8\).
The [single trace criterion](quadratic_line_radius_strip_cubic_proof.md)
applies with \(K=(N-1)/(4D)\). Its proof requires
only these congruences and the size bounds.

The [Gaussian marker](quadratic_line_radius_strip_ternary_line.md)
is the number of positive odd solutions of
\(x^2+4z^2=N\) modulo two. Every prime is marked.
A marked composite is \(pf^2\), with \(p\) prime
and \(f>B\) a unit modulo \(m\). The following
bounds hold for **any** unit offset with these
congruences. Write \(\epsilon=2^{-120}\).

* For \(f\le2^{60}\), \(p\) belongs to one
  reduced progression modulo \(m\) in a real
  interval of length \(D^2/(2f^2)\). The ratio
  of length to modulus exceeds
  \(2^{110730920-120}\), using the supply bound
  before rounding. Interval Brun–Titchmarsh
  and \(m/\varphi(m)<31\) give a contribution
  to the marked fraction at most
  \(62(1+\epsilon)/(f^2(110730920-120)\log 2)\).
  Only 48 classes of \(f\bmod210\) occur. Their
  combined reciprocal-square tail above \(B\)
  is at most \(48(B^{-2}+1/(210B))\), by
  bounding the first term and integrating.
* For \(2^{60}<f\le H/2^{60}\), indices satisfy
  one class modulo \(f^2\). Summing \(H/f^2+1\)
  costs at most \(2^{-59}H\).
* For \(f>H/2^{60}\) we have \(p<2^{120}D^2/H^2\).
  Let \(Q\) be the product of 256 distinct primes
  from 5 through 4,096. At each of these primes
  \(p\) must lie in a prescribed nonzero square
  class or its coset because \(pf^2=C\bmod Q\).
  This leaves at most \(2^{-256}Q\) classes modulo
  \(Q\). Each \(p\) allows at most two \(0<f<D\)
  since \(pf^2=1\bmod D\) and \(D\) is an odd
  prime power. The relative tail is at most
  \(2^{-255}(2^{120}145^3+Q/H)<2^{-112}\).

For any given offset in a uniformly placed
4,096-wide window, multiply the density bound
by at most \(H/(H-4095)<1+\epsilon\). The
[finite calculation](quadratic_line_radius_strip_dense.py)
gives a union debit below \(9.3\cdot10^{-8}\)
for \(2^{23}\) planned slots, without any
independence between composite marks.

## Exactly one candidate line per low solution at most

Choose the signs of \(x,z\) independently so both
are one modulo four. Given \(x_0^2+4z_0^2=C\bmod W\),
use those signs as CRT constraints, taking
\(x_0,z_0\in[0,4W)\). They already give the
correct norm modulo eight. For
\(x=x_0+4Wu,\ z=z_0+4Wv\), the remaining
condition is exactly
\[
 x_0u+4z_0v=r\bmod W,\qquad
 r=(C-x_0^2-4z_0^2)/(8W).
\]
Set \(g=\gcd(x_0,W), h=W/g\). No prime of \(g\)
divides \(4z_0\). Choose \(v_0=r/(4z_0)\bmod g\),
then \(u_0=((r-4z_0v_0)/g)/(x_0/g)\bmod h\).
A residue modulo one is zero. The homogeneous
basis in \(u,v\) is
\[
 (h,0),\quad (s,g),\quad
 s=-4z_0/(x_0/g)\bmod h .
\]
Indeed any change in \(v\) must be divisible
by \(g\), and subtracting the corresponding
second vector leaves a multiple of the first.
In physical coordinates \((x,2z)\) the determinant
is \(J=32W^3\ge32D^2\).

Apply the [same Gauss reduction](quadratic_line_radius_strip_annulus.md)
in the original metric. For shortest direction
\(e\) the spacing \(J/\|e\|\ge\sqrt{J\sqrt3/2}>2D\).
Thus even the whole disk of radius \(D\) meets
at most one line, including all angular directions.
For affine base \(o\) the line invariant
\(\det(e,o)\) advances by \(J\) per parallel line.
Intersect this progression with
\([-\lfloor\|e\|\sqrt{D^2-1}\rfloor,
   \lfloor\|e\|\sqrt{D^2-1}\rfloor]\).
On the surviving line use the physical dot product
and the two exact integer roots from the annulus
calculation. Subtract the count below the lower
endpoint from the count through the upper endpoint.
This handles any interval length without visiting
the intermediate labels. Setup can be reused for
all positions on the same progression.

The number of low pairs is exactly
\[
     S=W\prod_{p\mid W}(1-\chi_{-1}(p)/p).
\]
For a unit right side, a split Gaussian norm over
the field at \(p\) has \(p-1\) preimages by direct
multiplication, an inert norm has \(p+1\) by the
cyclic norm map. At least one partial derivative is
a unit so each extra prime-power digit has \(p\)
lifts. Multiply by CRT. The toy square table can
be replaced by local enumeration, lifting at three,
and CRT combinations. Even granting free setup
of all local lists,
\(W/31<S<31W\) by the same Euler product bound.
Each fresh pass therefore exceeds \(2^{110730931}\)
seeds. A streamed bit per seed at 320 GB/s alone
would exceed \(2^{110730864}\) years.

## Small integer checks

The [replay](quadratic_line_radius_strip_square_line.py)
matched all 282 prefixes across 24 populations,
seven empty. It used 49,176 seeds, including
23,760 with neither coefficient a unit, 96,818
reduction steps and 2,484 candidate lines.
Across 258 labels it counted 263 representations.
All 37 prime occurrences were marked. The ten
marked composite occurrences had the required
square part. Suppressing seeds with nonunit
first coordinate changed 128 prefix parities.
Capping a line at one point changed eight.

At \(a=10,P=7\) the 75-label population had
2,592 seeds and 544 candidate lines. Setup and
the lower endpoint took 10.704 CPU ms, the
upper endpoint .243 ms and the direct positive
square control 161.077 ms. With \(P=35\) only
three labels remained, costing 40.097 plus .062
ms against 6.621 ms directly. These compare
representation counters on small integers. The
direct proof and search estimates receive no
speedup. The full M4 run took 1.03 CPU, 1.12
wall seconds and 60,227,584 bytes peak RSS.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_square_line.py
~~~

The [conditional window plan](quadratic_line_radius_strip_dense.md)
requires its own density floor on this progression.
For .87 primes per \(2^{23}\) labels, 23 binary
replies and up to 2,059 window visits suffice
for a floor above .51000. At the fused trace
rates the two proof paths, slot debit and 75
reserve days leave about 6,883–8,644 seconds
per visited interval. Retire direct low-pair
enumeration at production size.
