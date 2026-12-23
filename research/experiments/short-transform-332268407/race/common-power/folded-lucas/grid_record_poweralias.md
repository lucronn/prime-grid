# When a whole row of odd counts comes from smaller degrees

At degree **339,775,489**, all five [Prime Grid rows](grid_record_level7_sphere.md)
have even parity in all 1,024 columns after removing smaller ideal
orders. Doubling the width gives **1,948 odd cells**, all in rows
3 and 4. Their positions follow from just 1,024 columns at degree
**18,433**. The same pattern holds at every higher power of 18,433.

A second progression gives another 2,596 odd cells. Together these
force **4,544 distinct primes over \(2^{53}\)** in numbers of the
form \(p s^2\). Their positions within the cells and the size of
\(s\) remain unknown. In each of these cells more than
\(2^{169887695}\) numbers of prize size survive the full
[visualizer](<../../../../../../Explore Prime Grid.html>)
trial range and the ideal-order restriction. [Replay](grid_record_poweralias.py)

## Two examples

At odd degree \(D=2m+1\) use signed \(t=1\bmod4,\ 3\nmid t\),
\(N=2^{D+2}-t^2>0\). Record row \(c=2^{-m}t\bmod7\) and column
\(i=(t-1)/4\bmod Q\) at width \(Q\). A mark means that the number
of positive divisor pairs of \(N\) is odd. It requires
\(N=p s^2\) for a prime \(p\) with \(\nu_p(s)\) even.

Keep marks for which a prime above two in \(\mathbf Q(\sqrt{-p})\)
has ideal class of order exactly \(D\). Write \(A_{D,Q}\) for
all mark parities and \(B_{D,Q}\) for the parities with this
restriction. The table shows counts of ones in \(B\).

| Degree \(D\) | Width \(Q\) | Row 0 | Row 2 | Row 5 | Row 3 | Row 4 |
|---:|---:|---:|---:|---:|---:|---:|
| \(18433^2\) | 1,024 | 0 | 0 | 0 | 0 | 0 |
| \(18433^2\) | 2,048 | 0 | 0 | 0 | 978 | 970 |
| \(19457^2\) | 512 | 0 | 0 | 0 | 0 | 0 |
| \(19457^2\) | 1,024 | 0 | 0 | 0 | 494 | 530 |
| \(19457^2\) | 2,048 | 526 | 544 | 502 | | |

For example, row 4 at degree \(18433^2\) is odd in both columns
\(0,1024\) at width 2,048. These are the two classes
\(t=1,4097\bmod8192\). They cancel in column zero at width 1,024.
The count of distinct primes uses disjoint rows at the two widths
of the second example. Each prime gives at most one signed trace
at a fixed degree, and its exact order distinguishes the two
degrees. The [class-number bound](grid_record_level7_order.md)
is smaller than both degrees for \(p\le2^{53}\).

## Why the first patterns repeat

Take a prime \(r\), let \(P=2^{\nu_2(r-1)}\), and assume
\(P\ge8,\ r\ge4P+5\). Put \(D=r^a,\ a\ge2,\ d=D/r\).
There are three rules.

* At width \(P/2\) and every smaller power of two, all five rows
  of \(B_D\) vanish.
* At width \(P\), rows 0, 2, 5 still vanish. For rows 3 and 4,
  start with the corresponding rows of \(A_{r,P/2}\). In row 4
  toggle the one column where \(t^2+t+2=0\bmod 2P\).
  Repeat each row twice to obtain \(B_{D,P}\).
* At width \(2P\), take rows 0, 2, 5 of \(A_{r,P}\), clear columns
  with odd index and repeat each row twice to obtain those rows
  of \(B_{D,2P}\).

For fixed \(P\) the outputs above are identical for **every**
qualifying prime \(r\) and power \(a\). Each of rows 3 and 4
at width \(P\) has weight two modulo four.

### Passing from degree \(d\) to \(D\)

Every proper divisor of \(D\) divides \(d\), so the
[order subtraction](grid_record_level7_sphere.md#the-two-prize-scale-powers)
uses just the degree-\(d\) table raised by \(r\). A hit prime is
7 modulo 24 and differs from \(r=1\bmod8\). Hence the valuation
condition on \(s\) is preserved. The trace after powering is
\(t^r\bmod4Q\) at all widths used here since \(2^d=0\bmod4Q\).

The rows are preserved. In rows \(0,2,5\) the normalized roots
of \(X^2-cX+2\) are conjugate over \(\mathbf F_7\) with \(X^8=2\).
Each becomes \(X^r2^{-(r-1)/2}=X\), using \(r=1\bmod8\) and
\(2^3=1\bmod7\). In rows 3 and 4 the original roots before
normalization are \(\{1,2^d\}\) and \(\{-1,-2^d\}\) respectively,
with the same signs after powering. In fact \(d,D\) are coprime
to six, and the signed rows \(t=\pm(2^d+1)\bmod7\) then normalize
to \(c=3,4\).

At width \(P\) raising any \(t=1\bmod4\) to \(r\) preserves
its column. At width \(2P\) it interchanges the two halves just
for \(t=5\bmod8\), by
\(\nu_2(t^{r-1}-1)=\nu_2(t-1)+\nu_2(r-1)\) for \(t\ne1\).

### Rows 0, 2 and 5

The change in depth is \(b=(D-d)/2\), an odd multiple of \(P/2\).
The [rotation identity](grid_record_level7_rotation.md) applies at
width \(2P\), since the lower depth is at least \(2P+2\) and
\(4\mid b\). It moves the raw rows by multiplying \(t\) by
\(\gamma^b\). As \(\nu_2(\gamma-1)=3\), this multiplier is
\(1+4P\bmod8P\). Thus it interchanges the halves in **every**
column. Subtract the powered lower table. At odd indices the two
motions agree and cancel. At even indices both halves receive
the sum of the two lower halves, exactly \(A_{d,P}\). Folding to
width \(P\) now gives zero.

At width \(P\) the raw rotation is trivial whenever the depths
differ by a multiple of \(P/2\). This replaces \(d\) by \(r\)
and shows independence of the prime for fixed \(P\).

### Rows 3 and 4

Use the [three unit eigenvalues](grid_record_level7_lift.md) at
precision \(W^P\). Write the two raw distributions at degree \(d\),
depth \(n=(d-1)/2\), as
\[
                 U^n(C+V),\qquad e^d+U^n V,
\]
where \(U=1+W+\cdots\), \(C(0)=0,\ V(0)=e(0)=1\).
Both degrees satisfy the required bound \(d\ge4P+5\).
Since \(P\mid D-d\) and \(b\) is an odd multiple of \(P/2\),
\[
       e^D=e^d,\qquad U^b=1+W^{P/2}\pmod {W^P}.
\]
Column powering at width \(P\) is trivial. XOR therefore gives
\[
                 W^{P/2}U^n(C+V),\qquad W^{P/2}U^n V.
\]
The two factors after \(W^{P/2}\) are needed only modulo
\(W^{P/2}\), where \(U^n=1,\ e^d=e\). This also holds at
degree \(r\). To remove \(e\) from row 4 toggle the column for
the unique odd root of \(t^2+t+2=0\bmod2P\), the fixed character
in the eigenvalue calculation.

For the binary Artin–Hasse exponential \(\mathcal E=1+W+\cdots\),
multiplying a character by \(W^{P/2}\) adds its translate by
\(\mathcal E^{P/2}\) modulo \(W^P\). In the coordinate
\(-\log(t)/4\bmod P\) this translate changes \(t\) by \(2P\bmod4P\).
Thus multiplication repeats the input twice. Both inputs have
constant term one, which equals the parity of their weights
because every character has constant term one. This proves the
claimed weight and the vanishing on projection.

## How many labels remain indistinguishable?

In either example use just \(0<t<2^m\), also fixing \(t=1\bmod3\).
Then \(N>7\cdot2^{2m}>10^{100000000}\). Each cell contains a
progression of step \(84Q<2^{19}\) with at least \(2^{m-19}\)
positions for the stated widths.

Any prime divisor through \(Z=536838145\) must be \(1,7\bmod8\)
and coprime to 21. There are at most \(4\lceil Z/24\rceil\)
possible primes, counting every integer in four classes modulo 24.
For each prime at most two progression residues are forbidden.
Inclusion-exclusion counts the survivors with main fraction
at least
\[
     \prod_{\substack{3\le j\le Z\\j\ \mathrm{odd}}}
               (1-2/j)=1/Z>2^{-29}.
\]
Indeed expanding the exclusions and using CRT gives at most
\(3^{4\lceil Z/24\rceil}<2^{142000000}\) unit rounding errors.

For any remaining label write \(N=n f^2\) with \(n\) squarefree.
The same [ideal descent](grid_record_level7_mask.md#a-progression-on-which-the-exact-order-is-constant)
applies even for composite \(n=7\bmod24\). Each proper order
divides \(d\), so its trace comes by powering some lower trace
of magnitude below \(2\sqrt{2^d}\). There are fewer than
\(2^{\lfloor d/2\rfloor+3}\) such integers, including both signs.
Subtracting these and the sieve error leaves more than \(2^{m-49}\)
positions per cell. This bound counts possible labels, with the
actual weights still unknown.

## Verification

The replay compared the rules with the full sphere transfer
and general order subtraction through width 1,024 at 54 degrees.
It used two primes at each valuation from 3 through 11 and powers
two through four. The width-2,048 figures use the formulas above
with source tables of width at most 1,024. One low-priority CPU
thread took about 0.91 seconds excluding compilation.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_record_poweralias.py
~~~
