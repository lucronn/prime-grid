# A whole Gaussian column interval by one congruence per line

## Protocol · 2026-12-18

For \(X=2^a=8R^2,\ A=X-1,\ 0\le T=\ell+Rj<X/8\), fix \(\ell\)
and sum the positive odd representations of
\(N_j=A^2-X(1+8T)\) by \(x^2+16z^2\) for \(u\le j<v\).
Test a [midpoint lattice](quadratic_line_radius_midpoint.md)
on the [Gaussian section](quadratic_line_radius_strip_stream.md).
Predict at most one line per seed for
\(h=2^{\lceil(2a-5)/3\rceil}\) when \(h^2\mid XR/16\).
Replace a square test for every label by at most two progressions
of a dot product, clipped at two exact square-root endpoints.
Require equality of **integer** point counts before parity.

* At \(a=13\) use every column, at \(a=17,19\) the first, middle
  and last columns. Check all prefixes against independent positive
  square residues. Run a second, smaller split to force multiple
  lines. Require errors on retaining just the first line or just
  one root class. Check all dyadic square congruences through 10 bits.
* Time the whole interval and a singleton with fresh setup. Compare
  with the full [orbit](quadratic_line_radius_strip_norms.md).
  Include the address conversion, all empty seeds, endpoint work
  and the number of intervals needed by the [crosses](quadratic_line_radius_strip_crosses.md).
  One local low-priority thread, no production powers or new labels.

## One line per seed

Let \(0\le\ell<R,\ 0\le u\le v\le R\). Write
\[
 N_0=A^2-X(1+8\ell),\quad N_j=N_0-128Pj,\quad
 P=XR/16,\quad C=(N_0-1)/128 .
\]
The minimum label on the full square is \(1+5X>0\). The desired
coefficient of \(\Delta^{17}\) is the parity of positive odd
\(x,z\) with \(x^2+16z^2=N_j\). This holds also at crossed entries,
where the [replacement of the first form](quadratic_line_radius_euler_sources.md)
may fail. Choose the two signs independently to make \(x,z=1\bmod4\).
As \(N_j=1\bmod128\), this forces \(x=25\bmod64\). Thus
\[
 x=25+64d,\quad z=1+4t,\qquad
 \frac{x^2+16z^2-1}{128}=5+25d+32d^2+t+2t^2=C-Pj .
\]

Take \(d=d_0+hD,\ t=t_0+hT'\), with low residues in \([0,h)\).
Each \(d_0\) gives one \(t_0\) modulo \(h\), since the difference
quotient of \(t+2t^2\) is odd. With \(x_0=25+64d_0,\ z_0=1+4t_0\),
lifting through \(h^2\mid P\) gives the affine lattice
\[
 x_0D+z_0T'=\frac{N_0-x_0^2-16z_0^2}{128h}\pmod h .
\]
Let \(s=-z_0/x_0\bmod h\). The [Euclidean basis](quadratic_line_radius_midpoint.md)
gives a primitive direction \((p,q)\) of \(D=sT'\bmod h\)
with \(0<p\le\sqrt h,\ 0<|q|\le\sqrt h\). It is primitive in this
lattice even when its two coordinates have a common factor. With
\(w=(p-sq)/h\), the basis property gives \((w,q)=1\).
Choose \(T_1=w^{-1}\bmod |q|\), using zero at modulus one, and
\(D_1=(pT_1-h)/q\). This completes the direction to determinant \(h\).

In physical coordinates set
\[
 E=16pz-qx,\quad G=4px+4qz,\quad F=16p^2+q^2 .
\]
The first basis vector preserves \(E\) and advances \(G\) by \(16hF\).
The second advances \(E\) by \(64h^2\). Start with \(T'=0\) and
the least nonnegative solution for \(D\). Enumerate the resulting
\(E\) in \([-\lfloor\sqrt{FN_0}\rfloor,\lfloor\sqrt{FN_0}\rfloor]\).
This is exhaustive by \(E^2+G^2=F(x^2+16z^2)\).
Since \(F\le17h\) and \(17X^2<1024h^3\) at the chosen split,
the interval has length strictly less than the spacing.

## Summing the interval on that line

Put \(D_*=FN_0-E^2\). Intersect the progression of \(G\) with
\[
 G^2=D_*\pmod{128P\,2^{v_2(F)}} .
\]
The odd part of \(F\) already divides \(G^2-D_*\) on the entire
progression. Therefore the congruence is equivalent to integrality
of \(j=(D_*-G^2)/(128PF)\).

There are at most two **progressions** of square roots modulo \(2^e\).
A zero residue requires \(2^{\lceil e/2\rceil}\mid G\).
Otherwise the valuation must be \(2b<e\). Divide by \(2^{2b}\)
to obtain an odd target modulo \(2^k,\ k=e-2b\).
At \(k\le2\) require that target to equal one, and take all odd roots.
At \(k\ge3\) require one modulo eight and solve
\(t+2t^2=(\mathrm{target}-1)/8\bmod2^{k-3}\).
The roots are \(\pm(1+4t)\bmod2^{k-1}\). Multiply both roots and
periods by \(2^b\) and intersect with the original progression by CRT,
checking the gcd before dividing.

For each resulting \(G=r\bmod M\), let \(H(j)\) count its members in
\([ -B_j,B_j]\) with \(B_j=\lfloor\sqrt{D_*-128PFj}\rfloor\).
Use zero for a negative radicand and otherwise
\[
 H(j)=1+\lfloor(B_j-r)/M\rfloor+\lfloor(B_j+r)/M\rfloor .
\]
Sum \(H(u)-H(v)\) over the progressions. This counts integer points
including both boundaries with exactly the prescribed half-open convention.
The calculation uses at most two endpoint square roots per progression
independent of \(v-u\). It never scans the high labels.

## Checks and scale

The [replay](quadratic_line_radius_strip_column.py) checked 2,046
square targets through ten bits. For the designated columns at
\(h,h/4\) it checked 4,428 prefix counts before reduction modulo two.
Across 16,640 seeds it found 13,185 lines and 10,988 intersected
progressions before clipping. Keeping just the first line at the smaller
split changed 16 whole-column parities. Keeping just the first root
class before CRT changed 38.

At \(\ell=0\), each timing includes fresh setup. The first two columns
of times use the chosen split on \([0,1)\) and \([0,R)\). The orbit
filters all rows by address, and the table computes every column at once.
The inputs are exact column indices. For a sampled label one also
forms \(T=((Ly)^2-1)/8\) and extracts its bottom bits and quotient.

| \(a\) | \(R\) | Singleton ms | Full column ms | Orbit ms | Positive square table ms |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 13 | 32 | .402 | .384 | .261 | .417 |
| 17 | 128 | 2.795 | 2.496 | 2.916 | 9.154 |
| 19 | 256 | 8.403 | 7.797 | 13.874 | 51.191 |

These are single M4 CPU observations. The complete run used .82 user,
.11 system, 1.27 wall seconds and 97,337,344 bytes peak RSS.

At production \(P=2^{249144620}\), \(h=2^{110730943}\), and
\(P/h^2=2^{27682734}\). The orbit visits \(2^{166096412}\) rows.
This method uses \(2^{55365469}\) times fewer seed visits for one
entire column, with inversions, Euclidean reduction, modular roots
and endpoint arithmetic per surviving line. The normalized residues
and basis can be shared across columns since \(h\mid X/128\).
The affine offset and target still depend on \(\ell\).
At 320 decimal GB/s even one streamed bit per seed exceeds
\(2^{110730876}\) years.

On the [distinct-low event](quadratic_line_radius_strip_single.md)
the \(M\) requested entries occupy \(M\) different columns. Every
[3,11 completion](quadratic_line_radius_strip_crosses.md) keeps a
diagonal in each. Any sum of single-column intervals reproducing
that mask needs at least \(M\) intervals. The original singleton
intervals attain this count for the requested entries. Inserting
extra high indices requires proving their contributions cancel or
vanish. The existing
conditional .502071896893 plan leaves 799,158–895,782 seconds per
answer including the 75-day reserve, slots, proof and independent
replay. Explicit prefix enumeration exceeds this allowance even for
one interval.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_column.py
~~~
