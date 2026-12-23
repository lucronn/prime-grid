# One unrestricted quarter-grid sum

For a [packed label](grid_axis_packed.md) write \(n=1+Y^2\).
Take one quarter of the centered grid, with the endpoint convention
\[
  x=a+bY,\qquad 1\le a\le Y/2,\quad 0\le b<Y/2.
\]
For each x use \(y_x=x^4\bmod n\) in the range \(0,\ldots,n-1\).
Then
\[
  S(n)=\sum_{a,b}\left\lfloor\frac{81y_x+1}{n}\right\rfloor
       \equiv {\bf1}_{n\ {\rm prime}}\pmod4 .
\]
This uses a single pass and accepts nonunits. Summing over labels
gives the number of primes modulo four. The [earlier isolation
rule](grid_axis_periods.md#isolation) applies to any nonzero result.

## The grid

Multiplication by Y rotates residues by a quarter turn since
\(Y^2=-1\bmod n\). Every nonzero orbit has four members since
negation fixes only zero. The grid has \((n-1)/4\) distinct points
strictly between zero and \(n/2\), so no two are negatives.
If \(a+bY=Y(c+dY)\bmod n\), then
\(a+d+(b-c)Y=0\bmod n\). This integer has magnitude below n and
is nonzero since \(1\le a+d\le Y-1\). Reversing the two points
also rules out the opposite rotation. Thus every nonzero orbit
appears exactly once, and its fourth power is constant.

## Counting the boundary

Multiplication by 3 permutes the orbits because \(3\nmid 1+Y^2\).
Its action on fourth powers is multiplication by 81 modulo n.
Consequently the same sum without the added one satisfies
\[
 n S_0=80\sum_{a,b} y_x .
\]
As n is odd, \(16\mid S_0\). Adding one to the numerator changes
the floor precisely when \((3x)^4=-1\bmod n\). Hence
\[
 S(n)-S_0=\tfrac14\#\{u\bmod n:u^4=-1\bmod n\}.
\]
For an odd prime power \(p^e\) there are four such roots if
\(p=1\bmod8\) and zero otherwise, by cyclicity of the unit group.
The prime labels are one modulo eight. Each composite label has
at least two distinct prime factors by the
[proper-divisor argument](grid_axis_periods.md#five-tuple-totals).
Its root count is zero or a multiple of 16 by the Chinese remainder
theorem. This proves the congruence.

## Sanity checks and cost

The [replay](grid_axis_project.py) uses every label
\(1+2^k b^2\le68000\) for even k from 4 through 16, with b positive,
odd and coprime to three, passing the proper-divisor check.
It verified every orbit partition, compared each boundary count
with an independent enumeration of all residues and checked each
prime decision against FLINT.

| Full root count | Labels | Quarter sum modulo four |
|---:|---:|---:|
| 0 | 24 | 0 |
| 4 | 14 | 1 |
| 16 | 3 | 0 |

Directly dropping the unit condition in the earlier
[four-shift formula](grid_axis_periods.md#four-shifts-and-an-integer-projection)
fails. Including zero, both 17 and \(1937=13\cdot149\) have the same
three class counts divided by four modulo four, \((2,2,1)\).
The new sum gives 1 and 0 respectively.

The 237,692 quarter-grid terms took 0.021 single-thread CPU seconds
on reduced inputs. The full replay took 0.127 CPU seconds after
imports. The smallest packed label already has 332,192,811 bits,
so a direct sweep takes at least \(2^{332192808}\) terms on that
one label. The entire signal comes from a single boundary residue.
The rotation saves a factor of four over a full sweep. Computing
the sum cheaply remains unresolved.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B -u grid_axis_project.py
~~~
