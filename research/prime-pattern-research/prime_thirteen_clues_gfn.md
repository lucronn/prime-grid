# Six square clues cannot all hold on a prize-grid line

**Every thirteen-base progression on the five-prime grid fails at
least two of the 18 fixed square clues, in either direction.**
This rules out the proposed pattern as a selection rule. It saves
zero primality tests. A failure here is compatible with a prime
modulus.

The [range search](prime_thirteen_reach.md) also tests the 119
possible lists left by the longer prefix. The best list on the
ordinary line needs only two cells to force a conflict here.

## What transfers

On the [ordinary line](prime_thirteen_clues.md) the difference
between column \(j\) and row \(i\) is \(a_{ij}=30{,}030(j-i)\).
Thus its positive clue means \(x^2\equiv a_{ij}\pmod{n_i}\).
Keep the 18 integers \(a_{ij}\) fixed and replace the row moduli
by generalized Fermat numbers \(F_i=B_i^{2^{21}}+1\).

The [base progression proof](prime_line_13.md#all-13-term-lines-of-bases-in-the-selected-grid)
gives the following form for every thirteen-term progression among
the 5,801,814 distinct unscreened bases. Count positions from one.

\[
 B_i=(d+36+6\varepsilon(i-7))S,\qquad
 \varepsilon=\pm1,\qquad 458\le d\le508,\quad 2\mid d,\quad 3\nmid d.
\]

Here \(S\) is the same product of five distinct field primes
above 13 throughout the line. The lower endpoint multiplier is
\(d\) for either orientation. The base step is \(6S\) in absolute
value. All [112 complete windows after the 42-bit cut](prime_thirteen.md#actual-prize-grid-after-published-cuts)
inherit the restriction. The proof below even permits every \(S\)
coprime to \(D=30{,}030\), dropping the field and size restrictions.

Asking instead whether \(F_j\) is square modulo \(F_i\) changes
the radicand. In that case the residue is
\(1-(B_j/B_i)^{2^{21}}\) modulo \(F_i\), since \(B_i\) is a unit
there. That question lies outside this calculation.

## A four-row obstruction

Every \(F_i\) is 1 modulo 8. Every odd prime dividing any
\(a_{ij}\) belongs to \(3,5,7,11,13\), and none divides \(F_i\).
Indeed \(B_i\) would have order \(2^{22}\) at such a divisor.
A square therefore needs positive Jacobi sign even when \(F_i\)
is composite. By quadratic reciprocity, the signs of \(-1\)
and \(2\) are positive and
\((p/F_i)=(F_i/p)\) for the five odd primes.

Write \(\delta_i=(D/F_i)\) and \(\chi_{p,i}=(F_i/p)\).
Select just these six clues from the 18.

| Row | Columns | Necessary signs |
| ---: | :--- | :--- |
| 1 | 12 | \(\delta_1\chi_{11,1}=+1\) |
| 7 | 2, 8 | \(\delta_7=+1,\ \chi_{5,7}=+1\) |
| 11 | 12 | \(\delta_{11}=+1\) |
| 13 | 5, 6 | \(\delta_{13}=+1,\ \chi_{7,13}=+1\) |

For instance, the last two gaps are \(-8\) and \(-7\).
The first gives the sign of \(D\) and the second then forces
the sign of 7. At 5 every nonzero base gives \(F_i\equiv2\),
a nonsquare. Thus \(5\mid d+36\), leaving only 464, 484 and 494.

Encode negative signs at rows 1, 7, 11 and 13 by bits of
weights 1, 2, 4 and 8. For each \(p\) let \(S\bmod p\) range
from 1 to \(p-1\). Discard masks with bit 8 set for \(p=7\),
and clear bit 1 for \(p=11\), since its contribution cancels
at row 1. The masks at 3 and 5 are always 15 and 13. For all
four required products to have sign +1, the remaining three
masks would have to XOR to \(15\mathbin{\mathrm{xor}}13=2\).

| \(d\) | Direction | At 7 | At 11 | At 13 |
| ---: | :--- | :--- | :--- | :--- |
| 464 | Increasing | 5 | 6, 8, 10, 12 | 0, 7, 8 |
| 484 | Increasing | 7 | 2, 12, 14 | 0, 13 |
| 494 | Increasing | 3 | 2, 4, 10, 12, 14 | 2, 4, 8 |
| 464 | Decreasing | 3 | 2, 4, 10, 12, 14 | 1, 4, 10 |
| 484 | Decreasing | 3 | 0, 2, 4, 6 | 0, 13 |
| 494 | Decreasing | 7 | 2, 8, 10 | 1, 2, 4 |

No triple in any row gives 2. This proves impossibility using
only remainders at five small primes.

## Minimum for the Jacobi obstruction

The [checker](prime_thirteen_clues_gfn.py) first combines local
failure masks for all 18 clues. At a fixed \(d,\varepsilon\)
the Chinese remainder theorem makes every combination of local
units attainable in the relaxed domain. The second calculation
enumerates all \(18\cdot2\cdot5{,}760=207{,}360\) oriented inputs.
It computes binary Jacobi symbols at the full signed radicands
using the positive denominator \(1+(B_i^{2^{21}}\bmod 4D)\).
The replacement is exact because \(4D\) is divisible by 8 and
every odd prime in the radicands. Both mask sets agree for
each starting multiplier and direction.

| Direction allowed | Distinct failure masks | Fewest failures | Six-clue obstructions |
| :--- | ---: | ---: | ---: |
| Increasing | 801 | 2 | 19 |
| Decreasing | 807 | 2 | 18 |
| Either | 1,597 | 2 | 2 |

Every choice of five or fewer cells misses some failure mask.
Exactly two six-cell sets intersect every mask in the union.
The second uses (3,10), (7,2), (7,8), (8,9), (13,5) and (13,6).
This minimality concerns the Jacobi signs on the relaxed domain.
A positive Jacobi sign alone does not certify an actual root.

Run the standard-library replay with assertions enabled.

~~~sh
nice -n 19 python3 -B prime_thirteen_clues_gfn.py
~~~

One low-priority Apple M4 replay used 0.34 CPU seconds,
0.35 elapsed seconds and 20,135,936 peak resident bytes.
It uses public arithmetic alone and reads no candidate outcomes.
