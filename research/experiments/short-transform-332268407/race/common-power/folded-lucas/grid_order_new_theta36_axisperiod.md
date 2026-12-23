# Reusing all 26 decisions on a reduced prime grid

The same search for a prime in a 22.5-million-position progression
took **23.027 ms** using one table of prefix answers. Recomputing
the 26 answers individually took 188.211 ms. Direct testing found
a prime in **0.349 ms**. Reuse made this grid search 8.17 times faster.
It still cost 66 times as much as the direct search.

| Search | Prime proved | Position (zero-based) | Proof attempts | Median CPU ms |
|---|---:|---:|---:|---:|
| [Individual prefix reads](grid_order_new_theta36_axisprefix.md) | 226,582,736,017,597 | 10,289,894 | 1 | 188.211 |
| [One period of each coordinate](grid_order_new_theta36_axisperiod.cpp) | 226,582,736,017,597 | 10,289,894 | 1 | 23.027 |
| Direct, beginning at position zero | 737,667,589 | 33 | 34 | 0.349 |

Both searches used the same base-two order proof. FLINT confirmed both
primes independently. Times include building the table, searching and
proving the result as applicable. The [replay](grid_order_new_theta36_axisperiod.py)
uses five runs of each grid search and 21 of the direct search, on one
low-priority CPU thread. Compilation and cross-checks are outside the timer.

## Why reuse works here

Write \(a=(x^2-1)/24,\ b=(y^2-1)/2\). A pair marks slot j when
\(a+b=c+jd\), for \(0\le c<d,\ 0\le j<w\). Use the parity of the
number of representations with x coprime to six and y odd, initially
both positive. In the benchmark \(c=458748,\ d=917497,\ w=22500000\).
The primality candidates are \(24(c+jd)+13\).

Let \(D=d\) for odd d and \(D=2d\) for even d. Use the unique sign
of x with \(x\equiv1\bmod6\). Enumerate one signed representative
\(x_0\) per class modulo \(6D\) in \((-3D,3D)\). For y use positive
odd \(y_0\le d\), representing both signs modulo \(2d\).
Store these by \(b_0\bmod d\). Each \(x_0\) needs only one lookup,
at \((c-a_0)\bmod d\).

For a matched pair start at \(j_0=\lfloor(a_0+b_0)/d\rfloor\).
All other positions are obtained by adding one increment in each
coordinate, including zero. For positive i and h the increments are
\[
 \Delta_x=\frac{D}{d}\frac{i(3Di\pm|x_0|)}2,\qquad
 \Delta_y=2h(dh\pm y_0).
\]
They come from squaring \(x_0\pm6Di\) and \(y_0\pm2dh\).
When \(y_0=d\) retain only the plus sign to count each absolute
value once. Both lists are sorted by visiting the lower then upper
increment at each step. Stop when the slot exceeds the last position.
Toggle each matching bit and take the cumulative XOR for prefix reads.

An independent [divisor sieve](grid_order_new_theta36_circle.cpp)
counted 2,400,821 primes and 2,609,775 marks. It agreed on every one
of the 22,500,000 prefix bits. The two searches followed identical
cuts. Another 8,189,585 prefixes on 33,015 small progressions agreed
with the formal series and prime-times-square enumeration. These cover
odd and even strides and partial 64-bit words.

## Consequence for prize-sized inputs

These small labels reach only 15 digits. The algorithm visits
\(D+\lceil d/2\rceil\) initial representatives even before pairing.
For the [100-million-digit draw](grid_order_new_theta36_axisprefix.md#sampling-and-decisions)
\(d\ge2^{332192810}/12\), so those loops alone cost at least
\(2^{332192807}\) iterations. The native implementation accepts only
\(d\le2^{21}\) and \(w\le2^{25}\).

The [sparse version](grid_order_new_theta36_axissparse.md) eliminates
storage proportional to d and reuses all decisions, but still visits
more than \(2^{166096415}\) coordinates on the first full line.
Both estimates put these implementations outside the one-year budget.
The conditional 54.54% bound assumes access to the exact answers.
The [direct Mersenne timing model](grid_census.md) concerns a different
family of integers.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_order_new_theta36_axisperiod.py
~~~
