# How far can a degree period move a level-seven answer?

At \(D=332192839\) any nonzero answer in either
[level-seven row](grid_record_level7.md) on the
[trial strip](grid_translate_family.md) must resist reduction to a
smaller degree by a period of the full table. At the precision
that separates individual traces, two explicit entries prevent
**every** smaller degree from reproducing the table, even by
combining smaller tables at the same coordinates.
[Replay](grid_record_level7_degree.py)

Use odd \(d\) coprime to three, \(q=2^d\), signed \(z=1\bmod4\)
with \(|z|<2\sqrt q,\ 3\nmid z,\ z=\pm(q+1)\bmod7\), and
\(N=4q-z^2\). Each table sums \(\tau(N)/2\bmod2\) by sign and
by a residue modulo \(2^r\). The residue can be either the trace
\(z\) or the odd root \(\alpha\) of \(X^2-zX+q\). They coincide
for \(d\ge r\) since \(z=\alpha+q/\alpha\). At \(d=1\), the
only possible odd traces are \(\pm1\), outside both rows.

A hit requires \(N=p s^2\) for \(p=7\bmod24\) prime and
\(\nu_p(s)\) even. The order of a prime ideal above two in
\(\mathbf Q(\sqrt{-p})\) divides both \(d\) and \(h(-p)\).
For \(p>8\) this order exceeds one, since a generator of norm two
would require \(x^2+p y^2=8\).
[Order argument](grid_sphere_order.md)

## The strip at its actual precision

Put \(R=166096393\). A candidate on the strip has \(z=1\bmod 2^R\).
For \(d<R\), the condition \(\alpha=1\bmod2^R\) forces \(2^R\) to
divide \((1-\alpha)(1-q/\alpha)=q+1-z\), a positive number less
than \(2^R\) by Hasse. For \(d\le2R-3\), the trace condition allows
only \(z=1\), excluded by both signs modulo seven. Consequently
in either coordinate the first possible odd degree is
\(2R-1=D-54\).

Any eventual period of a full table at \(r\ge R\) projects to an
eventual period of its table modulo 32 by summing columns. For
both coordinates the latter has minimum period 48 on the stated
degree domain. Indeed the [matrix calculation](grid_record_level7.md#why-the-period-is-short)
gives period 48 from degree 49. A period preserving the domain
is a multiple of six. A period outside the multiples of 48 would,
by taking the gcd with 48, imply period 24. The rows at degrees
55 and 79 differ on both signs, and this repeats every 48 degrees.

Thus a period could carry a nonzero strip answer to just one
smaller degree, \(d=D-48=332192791\). Here \(z=1+2^Rj\)
requires \(|j|\le11\). The surviving congruences give exactly
four traces, including the two even offsets outside the search.

| \(j\) | \(z\bmod7\) | Prime divisor \(p\) | \((N\bmod p^2)/p\) |
|---:|---:|---:|---:|
| −9 | 4 | 47 | 29 |
| −6 | 3 | 17 | 6 |
| 5 | 4 | 17 | 6 |
| 8 | 3 | 41 | 20 |

The last column forces the displayed prime to be the sole
odd-valuation prime in any hit. Neither 17 nor 41 is 7 modulo 24.
For 47 the class number is five, so the order is five, whereas
\(d=1\bmod5\). Every entry vanishes. This also covers any finer
selection inside the strip. If a valid period did reduce the
degree here, it would prove a zero parity. The actual strip
parities remain open.

## Two cells that separate the full degree

Take \(H=\lfloor D/2\rfloor=166096419,\ U=2^H\). At precision
\(H\), a fixed row and column contain at most one trace since
\(7U>4\sqrt{2^D}\). Start from degree 11 with
\[
    p=8192-a^2,\qquad \beta=(a+\sqrt{-p})/2,\qquad
    x=\beta^{D/11}+\bar\beta^{D/11}.
\]
The two primes below give hits at degree \(D\). Indeed
\(2^{D+2}-x^2=p s^2\), where \(s\) is the quotient of the
difference of powers by \(\beta-\bar\beta\). Modulo the prime
above \(p\), it reduces to \((D/11)(a/2)^{D/11-1}\ne0\).

| \(a\) | \(p\) | \(x\bmod7\) | \(x\bmod3\) | \(\lfloor100 x/U\rfloor\) | \(x\bmod2^{100}\) |
|---:|---:|---:|---:|---:|---:|
| −79 | 1,951 | 3 | 1 | −157 | 570797848393918180520050186609 |
| 37 | 6,823 | 4 | 2 | −275 | 967053926699365324210156773653 |

Both traces are \(1\bmod4\). The replay computed the full integers
by doubling the index of the trace recurrence with determinant
\(2^{11}\). Each cell is zero at every smaller allowed degree,
even permitting either row there.

* For \(d<100\) center \(x\) or \(x+2^d/x\) modulo \(2^{100}\)
  for the trace or unit-root coordinate respectively. The replay
  checks that both representatives exceed the Hasse range in
  magnitude.
* For \(100\le d<H\), either match requires \(z_d=x\bmod2^d\).
  If bits \(i,i+1\) of \(|x|\) differ then the distance of \(x\)
  to a multiple of \(2^{i+2}\) is at least \(2^i\). This excludes
  \(i+2\le d\le2i-2\) by Hasse. Starting at the first uncovered
  degree, the replay takes the highest such pair below that degree.
  It covers the entire interval with 21 pairs per trace.
* For \(H\le d\le D-2\) a match requires \(z_d=x+jU\) with
  \(|z_d|<\sqrt2 U\). In the second row \(j=2,3,4\) give residues
  \(6,0,1\bmod7\), all excluded. In the first row \(j=1\) gives
  a multiple of three, and \(j=2\) requires \(d=D-2\) by size
  and the degree domain. At this last position 10,903 divides
  \(N\) exactly once with \((N\bmod10903^2)/10903=3191\).
  Its class number is 41, coprime to \(D-2\), excluding a hit.

The obstruction persists at higher precision by projection.
It applies to sums of smaller tables with columns kept at the
same residues. [Removing lower orders](grid_record_level7_order.md)
moves the columns by powering the unit roots and removes both
witnesses, whose ideal orders are exactly 11. Thus the second
obstruction concerns the raw table. On the actual strip every
hit already has order \(D\), and no proper divisor degree can
supply a removed term there, since odd powering preserves
\(\nu_2(\alpha-1)\). The period argument uses the raw table's
period, leaving a separate recurrence for the exact-order answers
or a calculation confined to one cell open.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_record_level7_degree.py
~~~
