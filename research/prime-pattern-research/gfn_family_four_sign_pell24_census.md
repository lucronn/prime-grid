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

## One step across 24,638 groups

In each group with a 5 + 5 carry, count D = L + 24 places from the
right. Read the next 23 places as one integer W, keeping leading zeros.
Every shift to the right adds **30,960,071,086,883,544,921,875**
to W for the positive sign and subtracts that amount for the negative
sign. Drop overflow at the left edge. The rule holds for all 197,104
adjacent shifts in these groups. [Compare two groups](https://lucronn.github.io/prime-grid/pell/#twins)

For example, the last three digits of the positive windows in groups
697 and 41,392 follow this cycle.

~~~
250 → 125 → 000 → 875 → 750 → 625 → 500 → 375 → 250
~~~

The step is odd and divisible by 5²³. At width k ≤ 23, its additive
order modulo 10ᵏ is exactly 2ᵏ. This proves a cycle of **8,388,608**
steps for the 23-place recurrence. Each displayed board has nine
shifts. The period concerns the arithmetic, independently of the size
and screening criteria for the candidates.

### The first digit that splits

Widen the window by one place to the left. The positive increments
fall into exactly two classes. Here a is the real coordinate of the
primitive direction before applying the scale.

| a | Groups | Adjacent transitions | Increment modulo 10²⁴ |
| --- | ---: | ---: | ---: |
| Even | 22,290 | 178,320 | 230960071086883544921875 |
| Odd | 2,348 | 18,784 | 730960071086883544921875 |

To prove this, write the powered input as

~~~
2^L 5^M (X + Y√2),   X + Y√2 = (u + v√2)^m,   m = 2^22.
~~~

As above, remove √2 when a is even, and absorb the part of the
scale coprime to ten into u and v. Thus u is odd. For the 5 + 5
groups M − L ≥ 2²¹. In the expression for P±, terms involving K
or the square of the radical coefficient vanish modulo 10^(D+24).
The constant 1 is below the window. As 2²² divides Y, the positive
window of width 24 is

~~~
floor(P+ / 10^D) ≡ 5^(M−D) (Y / 2^22)   (mod 10^24).
~~~

The negative window is its additive inverse. The real part after
two squarings is u⁴ + 4v²(3u² + v²), equal to 1 modulo 16. At
squaring k the radical coefficient is divisible by 2ᵏ, so each
subsequent squaring gains at least one bit of agreement with 1 in
the real coordinate. Hence X ≡ 1 modulo 2²⁴.

Let A + B√2 = (1 + √2)^m. Repeated squaring gives exactly 22
factors of two in B. From (A − 1)(A + 1) = 2B² and A ≡ 1 modulo
four, A − 1 has 44 factors of two. One shift changes Y to AY + BX.
Consequently

~~~
ΔW ≡ 5^(M−L−24) (B / 2^22)   (mod 2^24),
ΔW ≡ 0                        (mod 5^24).
~~~

Every squaring of 5 gains one further factor of two in the power
minus one. Thus 5^(2^21) is 1 + 2²³ modulo 2²⁴. The integer
(M − L)/2²¹ is odd exactly when a is even. This gives the two
binary residues. Combining each with zero modulo 5²⁴ gives the
table. Reducing by one decimal place merges them.

### Two groups with the same boundary in all 18 positions

Both groups have L = 10,485,760, M = 16,777,216 and even a.
At shift −4, direct squaring of their public coordinates gives
these positive windows.

~~~
    697   63720726966857910156250
 41,392   90478539466857910156250
~~~

Their difference modulo 10²³ is 26,757,812,500,000,000,000,000.
The common step preserves this offset. It has exactly 14 final
zeros and the digit immediately before them is 5. All D digits
below the window agree as both numbers are 1 modulo 10^D. The
exact match therefore has **10,485,798 digits**, and the next
two digits differ by five. Negating the offset preserves both
facts for the negative sign.

Seven of the 18 paired positions differ in whether the public
screen found a divisor. At shift −3, 2,013,265,921 divides the
positive number in group 697. In group 41,392 the positive number
passes all 628 checks. For the negative numbers these roles reverse,
with 469,762,049 dividing the one in group 41,392. Passing the
screen leaves primality open.

### Independent checks

The [census script](gfn_family_four_sign_pell24_census.py) reads
the two windows in each transition directly from decimal squaring
modulo 10⁵². It checks the histogram against an independent
calculation of the unit power modulo 2⁴⁶ and reconstruction by
the Chinese remainder theorem. A separate binary recurrence on
all shifted inputs reproduced both classes. The browser evaluates
each of the 18 displayed windows from the two groups’ coordinates
and checks the step before displaying the boards. Each board has
two signs per window.
