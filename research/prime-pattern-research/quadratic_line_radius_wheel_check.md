# Independent replay of the two Jacobi sign matrices

## Protocol · 2026-12-18

Validate the [wheel character](quadratic_line_radius_wheel_trace.md)
at the production exponents \(a=166096417,\ b=209590343\).
Use an independent sieve, normalized consecutive Legendre
arguments, and elimination of **rows** with Python integer
bitsets. Import no project routines. Use FLINT for the
local Jacobi symbols and for every composite-conductor
check. Only reduced powers and logarithms are needed.

* Recompute both offset intervals by ball arithmetic,
  then take the first 28 and 1,782 admissible split primes
  in ascending order at drops three and seven. Require
  respective ranks 27 and 1,778 and loss of a pivot
  when the last column is removed.
* Solve for the all-ones right side by leftmost pivots
  and zero free variables. Require the reported selections
  of 15 and 889 primes, largest primes 409 and 42,337,
  bit lengths 117 and 12,645, and reduced denominator
  degrees 1,880 and 10,106,756. Check the sign at every
  offset including zero. Deleting one selected prime
  must give a wrong sign.
* Search separately for the first single or complementary
  pair through 347,951 on the short interval. Require
  the claimed pair 264,391 and 347,951, their 37-bit
  product, the reduced degree 306,170 and all 28 signs.
  Check that offset equal to the conductor passes again.
  Use a single low-priority CPU thread and no target
  labels, accelerator, cloud or fresh prediction sets.

## Independent construction

Put \(X=2^a,\ A=X-1,\ h=3^{b-1-j}\) at drop \(j\).
The [standalone program](quadratic_line_radius_wheel_check.py)
checks \(3^{b-1}<X^2<3^b\) using 128-bit Arb logarithms.
Bounding \(X^2/(8h)\) and \(BX^2/(8h)\) strictly between
successive integers gives offsets \([-9,18]\) at \(j=3\),
\(B=2\), and \([-729,1049]\) at \(j=7,\ B=23/16\).

Sieve the primes through \(2^{20}\) and keep the 41,003
in the classes \(1,7\bmod8\). For each such prime \(p\)
set \(c=A^2/(8h)\bmod p\). Reject the column if the
consecutive integers \(c+k\) meet zero modulo \(p\),
including at \(k=0\). On every other column
\[
 \left(\frac{A^2+8hk}{p}\right)
   =\left(\frac{c+k}{p}\right)\left(\frac{c}{p}\right).
\]
Indeed the two factors \(c\) and \(8h\) have the same
Legendre symbol since their product is a nonzero
square. The program tests each admitted prime with
FLINT and records where its Jacobi symbol differs
from the center's. NumPy packs these bits by row.

Process the offset rows in increasing order, with the
right side one appended as an extra bit. XOR earlier
pivots at the least nonzero column until the row gives
a new pivot. Every nonzero offset produced one.
The final prime column is a pivot in each matrix,
so deleting it lowers the rank by one. Back substitution
with the free variables zero recovers the solution on
the earliest independent columns. The last pivot can
have coefficient zero for this particular right side.

## Results

| Drop | Rank / columns | Last pivot | Chosen primes | Largest chosen | Conductor bits | Reduced degree |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 3 | 27 / 28 | 431 | 15 | 409 | 117 | 1,880 |
| 7 | 1,778 / 1,782 | 42,409 | 889 | 42,337 | 12,645 | 10,106,756 |

The first complementary pair in ascending prime order
was **264,391 and 347,951**. Their product has 37 bits
and reduced degree 306,170. Degrees use the
[wheel denominator formula](quadratic_line_radius_wheel_trace.md).
The replay prints SHA-256 fingerprints of the ascending
prime lists as comma-separated ASCII integers.

For each product \(P\), independently reduce
\(4^a-2^{a+1}+1\) and \(8\cdot3^b/3^{j+1}\) modulo
\(P\). All 1,835 Jacobi signs on the three intervals
were positive at zero and negative elsewhere. At
\(k=P\) the sign was positive in every case.
Deleting the smallest selected prime changes the
sign at precisely the positions of its negative
local symbol. The counts were 16 for each short
solution and 887 for the large one.

Use the [one-thread command](quadratic_line_supply.md)
with this script. The M4 pass used 1.12 CPU seconds,
1.17 wall seconds and 56,705,024 bytes peak RSS.
This verifies the finite sign masks and their ranks.
Computing the weighted trace within the
[batch budget](quadratic_line_radius.md) remains open.
