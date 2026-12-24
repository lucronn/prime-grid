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
