# What the purple bands can predict

The [extended grid](grid_proth_rising.md) proved another **230,238**
prize-size candidates composite by identifying divisors. The common
spacing pattern around the remaining **7,152,386** is exact. The
small-prime screen produces the same image around every one of them.

A [shared calculation on the 32 neighbors](grid_companion_projection.md)
used the spacing below to verify 1,205,585 additional composites among
those neighbors. A [single coefficient](grid_companion_digit.md) can
encode a full round of probable-prime tests across all 33 positions.

In a window of 100,663,295 consecutive integers around any candidate
\(n\), just **33 positions** survive division by all primes through
50,331,647. In increasing order of absolute distance, the first few
possible prime positions are
\[
 n,\quad n+2,\quad n-4,\quad n+8,\quad n-10,\quad
 n+26,\quad n-28,\quad n+80,\quad n-82.
\]
Every other position in that window outside the list below has a known
small divisor. This statement counts offsets from each candidate.
**The 33 include the original candidate.** They are possibilities, and
any one of them may still be composite.

[Viewer](<../../../../../../Explore Prime Grid.html>) · [Overlap image](<../../../../../figures/Prime factor overlap.png>) · [Arithmetic replay](grid_proth_neighborhood.py)

## Why the spacing triples

For the [Proth interval](proth_binary_interval.md), use
\(N=50331647,\ A_j=6j+5,\ n_j=1+2^m L^2/A_j\), where
\(m=186964201\) and \(L\) is the lcm of positive integers through \(N\)
coprime to six. Each \(A_j\) divides \(L\), so \(L\mid L^2/A_j\).
The candidate is 1 modulo every prime through \(N\) other than 3.
Modulo 3 it is 2. In particular, all candidates share the same four
residues in the visualizer.

| Spacing | Candidate remainder |
|---:|---:|
| 2,310 | 1,541 |
| 32,766 | 21,845 |
| 32,767 | 1 |
| 32,768 | 1 |

For a displacement \(\Delta\) set \(v=1+\Delta\). At every small
prime other than three, \(n+\Delta\equiv v\). At three it is \(v+1\).
Thus \(v=0\) fails by parity. For \(0<|v|\le N\), any prime factor
of \(|v|\) other than three eliminates the position. The two unit
values \(v=\pm1\) give the center and \(n-2\), with the latter divisible
by three. The complete list of surviving displacements is
\[
 \boxed{\quad 0,\qquad 3^a-1,\quad -3^a-1\quad (1\le a\le16).\quad}
\]
They are symmetric about \(n-1\) except for the center and its missing
partner. Here \(3^{16}=43046721\le N<3^{17}\).
The exact endpoints are \(n-N-1\) and \(n+N-1\).

## Testing the visualizer's shifts

Every nonzero multiple of 2,310 within the window fails, since
\(1+2310k\) is 1 modulo three and cannot equal either unit. This rules
out all 32,766 neighbors on a line of 32,767 positions centered on
\(n\) at that spacing. At the smaller scale used to find the pattern,
many pairs 2,310 apart are both prime. At prize size, the construction
already fixes each candidate's position relative to every small factor.

For larger displacements along the crosshairs, remove all factors of
three from \(|v|\), testing \(v+1\) modulo three separately. The
remaining positive part is below \(N^2\) on all these lines. If it
exceeds one, it passes precisely when it is a prime above \(N\).

| Step | Survive out of 32,767 including center | Nearest other step |
|---|---:|---:|
| 1, row | 17 | +2 |
| 32,767, column | 1,477 | −1,542 |
| 32,766, rising diagonal | 4,777 | +1,543 |
| 32,768, falling diagonal | 2,453 | +1,572 |
| 2,310, diagonal band shift | 1 | None |
| 30,030, column band shift | 7,872 | +1,677 |

Positive steps increase the number. The table uses the viewer's upper
half extended arithmetically to each candidate. The lower half repeats
its numbers. The full-size plot of actual prime positions is unknown.
A scoring function that only sees these small-factor patterns assigns
the same score to every label. Divisor matches for primes
above \(N\) do vary among labels. The [return analysis](grid_proth_returns.md)
quantifies how far this can help under a probability model.
An [exact test of the long power](proth_interval_carry.md) gives a
different use for a repeating pattern.

## Checks

The replay sieved all 100,663,295 positions using 3,019,815 small primes.
The resulting list agreed with all 33 predicted offsets. It evaluated
the six crosshairs separately and verified the common residues on five
full-size numbers, including both [circled examples](grid_proth_rising.md).
The divisibility argument applies to all 8,388,608 initial labels.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_proth_neighborhood.py
~~~
