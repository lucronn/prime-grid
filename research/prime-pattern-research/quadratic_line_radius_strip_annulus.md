# Exact row intervals by thin angular sectors

## Protocol · 2026-12-18

Take the [signed Gaussian section](quadratic_line_radius_strip_stream.md)
and split its quadratic address at the central
bit. Fix any high word and sum over a consecutive
interval of its low digits. Count actual positive
odd representations, before taking parity, with
an explicit charge for both radial endpoints
and all outer limits. Try reducing each cap of
the resulting annulus to at most one lattice
line. Count that line by integer square roots,
without visiting its individual points.

* Put \(W^2=X/32,\ R=2W,\ n\) the least power
  of two with \(n^3\ge2W\). Test all \(W\) low
  residues against \(8n\) angular sectors per
  interval. Require at most one line for every
  sector, including the innermost and outermost
  rows, singleton and whole-row queries. Compare
  all intervals on all rows at \(a=7,9\), and
  full, inner, outer and middle intervals on
  the first, last and central rows at odd heights
  11 to 17. Include \(a=19,21,23\) on one row
  each. Compare with independent positive residue
  tables at the smaller heights and the earlier
  two-lift sweep at every height. Count both
  signs, orientations, ties, clipping, empty
  sectors and line multiplicity. Test for errors
  when ignoring the inner bound or keeping just
  one point per line. Measure complete setup and
  query CPU. Retire any literal implementation
  whose target-sized enumeration is unaffordable.
* Test whether the reduction data for an entire
  row can be shared when counting arbitrary
  subintervals and signed addresses in the same
  row. Compare a full product of low seeds and
  sectors with direct enumeration, counting
  precomputation. No fitting or new prime labels.
  One local low-priority thread, small integers
  only, no cloud, GPU or production powers.

### Wider intervals after the row replay

Try counting a whole disk with the same sector
bound at its circular boundary. Inside each sector
count a rational triangle by signed floor sums.
The remaining cap should still need at most one
line. Take differences of disk counts to get
arbitrary spans, including whole prefixes and
the entire shared Gaussian section. Charge
triangle setup, inactive sectors and endpoints.
Test every prefix at \(a=7,9\) and the two
extremes, quarters and a central pair of neighbors
at \(a=11,13,15,17\). Check oriented point counts
before parity against the full sweep. Require a
real difference from dropping the circular cap
or deleting a triangle interior. Use the exact
[existing floor sum](pell.py) including negative
coefficients and compare its application to signed
lattice enumeration on small sectors.

## One line in a thin sector

Let \(a\ge7\) be odd, \(X=2^a=32W^2,\ R=2W\).
For \(0\le T<R^2\) the squared radius is
\(N(T)=(X-1)^2-X(1+8T)\). Every positive odd
representation has exactly one signed orientation
\(x,z=1\bmod4\). The norm forces \(x=25\bmod64\).
Use the [low congruence](quadratic_line_radius_strip_stream.md)
with \(x=25+64d,\ z=1+4t\) and
\[
 F=(x^2+16z^2-1)/128=5+25d+32d^2+t+2t^2
       =5X/128\bmod 2W^2 .
\]
Each \(d_0\bmod W\) has a unique \(t_0\bmod W\)
since the difference quotient of \(t+2t^2\) is
odd. A low inverse table serves for the replay,
or lift one bit at a time. Writing \(d=d_0+Wh\)
and \(t=t_0+Wk\) gives
\[
 (25+64d_0)h+(1+4t_0)k
       =-(F(d_0,t_0)-5X/128)/W\bmod 2W .
\]
For the physical vector \(C=(x,4z)\) this gives
\(W\) disjoint affine lattices, each of determinant
\(\delta=64W\cdot16W\cdot2W=2048W^3\).
Within the full positive range every point on
these lattices belongs to exactly one address.

An interval in one row gives
\(N_0\le\|C\|^2\le N_1\) with
\(N_1-N_0\le8XR=512W^3\).
Choose \(n\) as in the protocol. In each of
four quarter turns, call the coordinates \(x,y\)
and take \(i=-n,\ldots,n-1\) with
\[
 0\le v=ny-ix<x,\quad u=nx+iy,\quad D=n^2+i^2.
\]
The half-open sectors partition all nonzero
vectors, with \(u>0,\ u^2+v^2=D\|C\|^2\).
Every relevant point lies in the integer box
\[
 0\le v\le V=\lfloor\sqrt{N_1}\rfloor,\quad
 L=\lceil\sqrt{\max(0,DN_0-N_1)}\rceil
 \le u\le U=\lfloor\sqrt{DN_1}\rfloor .
\]
Skip empty boxes. For \(B=\max(1,U-L)\), the
difference of squares and \(N_1<X^2\) give
\[
 \frac{BV}{D\delta}
 \le \frac{N_1-N_0}{\sqrt D\,\delta}
          +\frac{N_1}{D^{3/2}\delta}
 \le\frac1{4n}+\frac W{2n^3}\le\frac38
\]
when \(U>L\). For \(U=L\), use \(V<X\) directly.

Scale \((u,v)\) by \((V,B)\). The box has side
at most \(BV\) and the lattice determinant is
\(J=BVD\delta\). Gauss reduction yields a basis
whose first vector \(g\) has \(\|g\|^2\le2J/\sqrt3\)
by the angle and length conditions. The parallel
lines through lattice points in that direction are
\(J/\|g\|>\sqrt2 BV\) apart. Hence the box meets
at most one line. Compute the extrema of the
determinant against \(g\) at box corners to obtain
its index, then use the original physical direction
\(e\) and origin \(o\). The identity
\[
 \|e\|^2\|o+te\|^2=(\|e\|^2t+o\cdot e)^2+
                    \det(e,o)^2
\]
gives an integer interval by one square root per
radial endpoint. Intersect with the two linear
sector inequalities. Subtract the count through
\(N_0-1\) from that through \(N_1\). The reduction
and line index work for all subintervals of the row.

## Complete disks

For a prefix in increasing norm order through
\(N_1\), use the entire triangle in each cone
cut by \(u\le m=\lfloor\sqrt{(D-1)N_1}\rfloor\).
It lies inside the disk since \(v<x\le\|C\|\)
forces \(u^2>(D-1)\|C\|^2\). The remaining cap,
\(u\ge m+1\), lies in the box above with **both**
radii set to \(N_1\). Reuse its line calculation
with that additional linear constraint.

Pull the three triangle inequalities back to
integer basis parameters. The first parameter
\(h\) lies in \([-W/2,W/2)\) since the original
signed first coordinate has magnitude below \(X\).
Each inequality either clips \(h\) or bounds the
second parameter above or below. For each pair of
active upper and lower bounds \(U(h),L(h)\),
resolve ties by first index and require \(U\ge L\).
The remaining \(h\)'s form an integer interval.
Sum \(1+\lfloor U(h)\rfloor+\lfloor-L(h)\rfloor\)
with two signed Euclidean floor sums. This includes
all interior points without enumerating them.
Two such disks count any flattened interval.

## Results and cost

The [row replay](quadratic_line_radius_strip_annulus.py)
matched all 388 integer counts on 108,416 sectors,
with 15,599 candidate lines, 303,596 reduction
steps and 137,732 radial endpoints. Omitting the
inner edge changed 160 parities. Limiting every
line to a single point changed one. At \(a=23\)
the four intervals sharing a single row took
461.771 CPU ms against 158.615 ms for the old
sweep of the entire square. The complete M4 run
used 1.51 CPU and 1.72 wall seconds with 74,268,672
bytes peak RSS.

The [disk replay](quadratic_line_radius_strip_disk.py)
matched all 104 prefixes, with 4,608 independent
triangle counts on the two smallest heights.
Across 39,936 sectors it used 112,654 signed
floor sums and 4,410 candidate cap lines. Omitting
the 608 cap contributions changed 48 parities.
Omitting the 25,813 interior contributions changed
39. The six prefixes at \(a=17\) took 212.083 CPU
ms. Total .75 CPU, .82 wall seconds and 59,326,464
bytes peak RSS on the same M4. Commands for replay:

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_annulus.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_disk.py
~~~

At \(a=166096417\), \(W=2^{83048206}\) and
\(n=2^{27682736}\), so one row or disk uses
\(8nW=2^{110730945}\) sector visits. The old
sweep uses \(2^{166096412}\) rows. Even streaming
one bit per sector at 320 decimal GB/s would
exceed \(2^{110730878}\) years. The
[endpoint bound](quadratic_line_radius_strip_endpoints.md)
also prevents pooling isolated requested taps
by these intervals with short periodic weights.
Retire literal sector enumeration for the search.
