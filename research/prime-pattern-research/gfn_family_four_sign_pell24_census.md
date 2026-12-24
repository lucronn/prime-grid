# How often does the decimal mirror occur?

## Test fixed after group 23,458 and before the full census

Use all 625 of the original 311,037 groups with scale a multiple of
1,000. Check every shift −4 through +4. The hypothesis is that the
two signs always have at least 12,582,912 equal trailing digits,
immediately preceded by a carry from ten and then at least 12,582,911
columns adding to nine. Prove the exact boundaries using the first
nonzero decimal digit of the scaled radical coefficient. Check this
digit with two independent recurrences, reducing after each step.
Reject if any coefficient still vanishes at twelve places or if either
boundary is undecided. Count the sieve outcomes from the original public
masks. Confirm using the independent binary masks. This is a finite
description of a selected panel. No inference about prime yield.

## A three-column period

All **5,625 sign pairs** satisfy the test. For every group, exactly
three of the nine columns extend the matching tail. The three are
spaced three shifts apart. The amount of the extension can change.
In [group 23,458](https://lucronn.github.io/prime-grid/pell/#23458)
the extra digits at shifts −4, −1 and +2 are respectively 1, 1 and 2.
In [group 94,887](https://lucronn.github.io/prime-grid/pell/#94887)
the shifts are −2, +1 and +4 with extensions 1, 1 and 5.

Divide the starting coordinates by 1,000 and shift by (1 + √2)^j.
Call the resulting integer coordinates x and y. Neither vanishes
and they cannot both be multiples of five. Define e as the number
of factors of five in xy. In a squaring step the coordinates become

$$
(x^2+2y^2,\ 2xy).
$$

The real coordinate after squaring is nonzero modulo five since
−2 is a nonsquare there. This persists at every step. After the
first step the radical coefficient has exactly e factors of five,
and every later step preserves that count. The 22 steps supply
at least 22 factors of two. In this panel |x| and |y| are below
40,000, so e ≤ 6.

To see why the extra places recur every third shift, the ratio
y/x modulo five, allowing infinity, follows two cycles under
(x,y) ↦ (x + 2y, x + y).

~~~text
0 → 1 → 4 → 0
∞ → 3 → 2 → ∞
~~~

Each cycle contains exactly one state with xy divisible by five.
This also follows from (1 + √2)³ = 7 + 5√2. Three shifts multiply
both coordinates by two modulo five. The repetition applies to
the existence of extra digits. Higher powers of five determine
their number.

## Why both boundaries are exact

Use [the same norm identity](gfn_family_four_sign_pell24_digits.md#the-first-split-and-the-last-carry).
Put T = 12,582,912 + e and write the full radical coefficient
as 10^T W. Then W is even and coprime to five. The common K is
divisible by 10^25,165,824. Reducing the two signs modulo 10^(2T)
gives 1 ± 4W·10^T. The next T-digit blocks are nonzero and add
to 10^T. Their units differ since 8W is nonzero modulo ten, so
exactly T trailing digits agree. The next T−1 columns after the
carry all sum to nine. At column 2T counting from zero on the
right, the sum of the two numbers has digit 16W² modulo ten,
which is nonzero. With the incoming carry the mirror must stop.

| Extra digits e | Sign pairs |
| ---: | ---: |
| 0 | 3,750 |
| 1 | 1,493 |
| 2 | 318 |
| 3 | 48 |
| 4 | 13 |
| 5 | 3 |

The total is **70,778,876,715** mirrored columns across the pairs,
counting T−1 for each. The public screen ruled out both signs
in 562 pairs and one sign in 2,495 pairs. Both signs remain
open in 2,568 pairs. The period describes a decimal feature and
provides no primality certificate.

## Reproduction

Run the [census](gfn_family_four_sign_pell24_census.py) beside the
public data file with a standard Python 3.12 interpreter.

~~~sh
nice -n 19 python3 -B gfn_family_four_sign_pell24_census.py
~~~

The two recurrences modulo 10^12 and 10^16 and the formula for e
agreed on every column. An independent check used the original
coordinates, a table of nine unit powers, and the original binary
survivor masks. It reproduced both counts. The final census and
the independent check used 0.13 and 0.16 CPU seconds on one M4 thread.

## When the carry is part of the matching tail

In [group 697 at shift −2](https://lucronn.github.io/prime-grid/pell/#697)
both numbers have **100,184,779 digits**. Read the last twelve
digits through the carry, followed by four of the common zeros.

~~~text
−   359130859375 0000 …
+   640869140625 0000 …
               ↑
~~~

Both fives count toward the **10,485,794 matching digits**.
Adding them sends a carry left through **10,485,792 pairs**
that each add to nine. The negative sign has divisor 143,948,513,281.
The positive sign passed all 628 checks. Its primality is open.

Extending the census to every scale divisible by five gives
62,332 groups, each with nine sign pairs. The two possible
patterns account for all 560,988 pairs.

| Digits at the carry (−, +) | Pairs | First extension repeats every |
| --- | ---: | ---: |
| 5 + 5 | 221,742 | 2 shifts |
| 2 + 8 | 141,342 | 3 shifts |
| 8 + 2 | 141,569 | 3 shifts |
| 4 + 6 | 28,073 | 3 shifts |
| 6 + 4 | 28,262 | 3 shifts |

This gives **2,201,964,392,737** columns adding to nine and
**2,201,965,175,467** matching final digits, summed across pairs.
Both signs passed the screen in 254,086 pairs, one in 249,332
and neither in 57,570. The decimal statistics describe this
panel. Prime yield is unknown.

### Computing the two lengths

Let m = 2²² and η = 1 + √2. Shift the primitive direction by ηʲ,
giving a + b√2, and multiply by the scale s. When a is even, take
out √2 and put (u,v) = (b,a/2). Otherwise use (u,v) = (a,b).
Then u is odd. Write νₚ for the exponent of p in an integer and put

~~~text
L = m ν₂(s) + [a even] m/2          M = m ν₅(s)
X = (s(a + b√2))^m = x + y√2      K = x² − 2y²
U = ν₂(y) = L + 22 + ν₂(v)         V = ν₅(y) = M + ν₅(uv)
C = min(U + 2, V)                  T = min(U + 3, V).
~~~

The primitive norm is odd after stripping and coprime to five
because 2 is a nonsquare modulo five. Hence ν₂(K) = 2L and
ν₅(K) = 2M. Repeated squaring keeps the real part odd and adds
one factor of two to the radical coefficient each time. Modulo
five the first squaring gives exactly ν₅(uv) factors in the radical
part and a real part coprime to five. Later squares preserve this.
On the panel L and M are at least 2²¹, and both normalized
coordinates are nonzero with magnitude below 40,000.

The two integers satisfy

~~~text
P± = 1 + K² ± 4y(1 − K) + 8y²
P+ − P− = 8y(1 − K)
P+ + P− = 2 + 2K² + 16y².
~~~

Their difference has exactly T trailing zeros. Both equal 1
modulo 10^C. At position C from the right, counting from zero,
the digits come from ±4y/10^C modulo ten. They are nonzero
and add to ten. They coincide exactly when T = C + 1.
That forces both digits to be 5. The term 16y² has exactly 2C
trailing zeros and 2K² has more. Consequently the incoming
carry passes through positions C + 1 through 2C − 1, each pair
adding to nine. The nonzero digit of the sum at 2C ends the run.

### Why the spacing doubles or quintuples

When L < M the gap is at least 2²¹. The matching length is
L + 25 + ν₂(v). Multiplication by η toggles the parity of v
at every shift. The radical coefficient of η raised to 2^k
has exactly k factors of two, since its real part stays odd.
From a shift with v divisible by 2^k, moving 2^k shifts toggles
divisibility by 2^(k+1). This gives one residue class per level.
The first three periods are 2, 4 and 8.

In [group 104,786](https://lucronn.github.io/prime-grid/pell/#104786)
at shift −4 the coefficient is 17 × 484 − 12 × 3 = 8,192 = 2¹³.
That adds **13 digits**. In groups 697 and
[41,392](https://lucronn.github.io/prime-grid/pell/#41392) at
shift −2 the normalized coefficients are −512 and 512. Their
larger common scale gives the longest 5 + 5 runs in the census.

When L ≥ M, the bounds on the coordinates give T = M + ν₅(uv).
The two cycles above give the initial period three. In η³ = 7 + 5√2
the radical coefficient has one factor of five. Each fifth power
increases that valuation by exactly one by binomial expansion.
At level k, taking steps of 3 × 5^(k−1) therefore cycles through
the five possible next residues of the divisible coordinate,
after normalizing by the other coordinate. One step class
survives to level k + 1. The periods start at 3, 15 and 75.
The nine visible shifts test the first period and can show
at most one extension of the second level.

### Reproducing the expanded census

Run the same script above. It checks the formulas against
21 further squarings modulo 10^52 after removing common tens
from the first square. Each removed ten supplies 2²¹ places.
At most 37 more places are removed, leaving enough precision
for all twelve digits through the carry. The browser uses
the coordinates directly and four following zeros.

The expanded calculation took 6.06 CPU seconds on one Apple M4
thread. A separate trace and norm recurrence modulo 2^55 × 5^15
using the original rows and binary masks reproduced the counts.
Direct integer norms at m = 128 checked both boundaries and every
intervening digit on 1,575 smaller examples.
