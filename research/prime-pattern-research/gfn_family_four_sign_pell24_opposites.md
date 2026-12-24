# Matching ends with opposite divisor screens

## Test specified before scanning the pairs · December 24, 2026

Use the 311,037 published Pell groups and the 18-bit survival masks
from all 628 divisors. Restrict both boards to scales divisible by
five, so all 36 candidates share at least two million final digits.
Match a mask to its exact bitwise complement. Each of the 18 positions
must have a divisor on one side and pass every check on the other.
Count unordered pairs, including any at equal absolute norm.

Rank by the number of trailing digits shared by **all 36 integers**.
Resolve ties by the smallest number of matching final digits across
the 18 corresponding pairs, then by the lowest group IDs. Use the
[carry formula](gfn_family_four_sign_pell24_census.md#computing-the-two-lengths)
and check the leading example by direct modular squaring. Verify
both masks independently from integer norms and enclose the digit
counts. Reject any mismatches. This is an example selected from
existing outcomes. It earns zero credit for predicting primes.
Use one low-priority CPU thread.

## All 18 results reverse

Each corresponding pair shares exactly **8,388,609 final digits**.
In each pair one number has a verified divisor and its partner
passes all 628 checks. A contains six open positions and B has
twelve. At shift zero, 167,772,161 divides both signs in A and
both signs in B remain open. [Try the two boards](https://lucronn.github.io/prime-grid/pell/#opposites)

| Board | Group | Starting coordinates | Digits per number | Open mask |
| --- | ---: | --- | ---: | ---: |
| A | 20,843 | 140,700 + 663,600√2 | 100,117,782 | 35,916 |
| B | 120,560 | 81,900 + 668,200√2 | 100,223,469 | 226,227 |

Number the positions from bit zero, negative then positive for
each shift from −4 to +4. A one means the screen found no divisor.
The two masks XOR to 262,143. Fourteen of the eighteen hits are
by the first prime. Four other primes complete the reversal.

| Board | Shift | Sign | Divisor |
| --- | ---: | --- | ---: |
| A | −1 | + | 145,626,234,881 |
| A | +3 | − | 38,923,141,121 |
| B | −3 | − | 469,762,049 |
| B | +1 | + | 42,278,584,321 |

### A three-step cycle at the first difference

All 36 numbers end in 8,388,607 zeros and a one. Here are the
two places immediately to the left of those zeros for the
positive sign. The right digit agrees within each column. Add
the bottom row to A's left digit to get B's left digit, wrapping
at ten.

~~~text
Shift  −4  −3  −2  −1   0  +1  +2  +3  +4
A      80  08  92  20  88  72  60  68  52
B      40  68  72  80  48  52  20  28  32
Add     6   6   8   6   6   8   6   6   8
~~~

The negative sign gives 4, 4, 2. The digit rule extends to every
integer shift. The screen comparison covers the nine shifts shown.

Put $m=2^{22}$, $D=2m$ and $R=10^D$. Divide each starting
coordinate by 100. Shift by $(1+\sqrt2)^j$ and raise to $m$,
writing the result as $X+Y\sqrt2$. The full power then has
coordinates $RX, RY$. The [norm identity](gfn_family_four_sign_pell24_digits.md#the-first-split-and-the-last-carry)
gives

$$P_\sigma \equiv 1+4\sigma RY\pmod{R^2}.$$

At shift −4 the powered coordinates of B minus those of A are
$(5,15)$ modulo 25. One shift multiplies this difference by
$U=(1+\sqrt2)^m\equiv17+12\sqrt2$ modulo 25. The resulting cycle is

~~~text
(5,15) → (20,15) → (0,20) → (5,15).
~~~

The norm of U is one, so the cycle also runs backwards. Four
times the second coordinate gives 60, 60, 80 modulo 100.
All three differences have exactly one terminal zero. This
proves both the matching length and the first differing digit.

### How the cycle changes with width

Read the next $r$ digits above the $D$ common places. Subtract
the A window from the B window modulo $10^r$. For either fixed
sign and $2\le r\le D$, the shortest period in integer shifts is

$$T_r=3\cdot5^{r-2}\cdot2^{\max(0,r-53)}.$$

For example, widening the window from two to three to four digits
gives periods 3, 15 and 75. These are periods of the difference.

Write $\Delta_j=X_j+Y_j\sqrt2$ for the **difference** of powered
coordinates at shift $j$. Repeated squaring at zero gives binary
valuations 29 and 23 for $X_0,Y_0$ and 5-adic valuations 1 and 1.
For $U=A+B\sqrt2$ the binary valuations of $A-1,B$ are 44 and 22.
Multiplying by U or its inverse preserves both binary valuations
of the difference because the cross terms have larger valuations.

For $t>0$ write $U^t=A_t+B_t\sqrt2$. An odd exponent keeps the
valuation of B by the binomial expansion and squaring increases it
by one. The norm equation gives

$$v_2(B_t)=22+v_2(t),\qquad v_2(A_t-1)=44+2v_2(t).$$

In $4(Y_{j+t}-Y_j)=4(B_t X_j+(A_t-1)Y_j)$ the first term has
strictly smaller binary valuation, exactly $53+v_2(t)$.

Modulo five, U has order three and $U^3\equiv1+10\sqrt2$
modulo 25. The ring modulo five is a field since two is a
nonsquare. Each fifth power of $U^3$ gains one factor of five
in the difference from one, by binomial expansion. Powers prime
to five preserve that valuation. Two consecutive radical outputs
recover the real coordinate modulo $5^r$ because B is invertible
there. Thus a period requires and suffices for
$(U^t-1)\Delta_0$ to vanish modulo $5^r$. As $\Delta_0/5$ is
a unit, this requires $3\cdot5^{r-2}\mid t$. Combining the two
coprime requirements proves the formula.

## Census and checks

Among 62,332 eligible groups, look up the complement of each
mask among earlier groups. The 6,407 unordered pairs involve
1,537 distinct pairs of mask values. Every pair has different
absolute norms. The exact common length of a board is the minimum
of $L+24$ and $M$ in the [carry formula](gfn_family_four_sign_pell24_census.md#computing-the-two-lengths).
When five limits the length, some sign pairs already differ
at that boundary. When two limits it, some columns have a 5
there and the others have a zero. Both occur within nine shifts.
The common length across two boards is the smaller board length.

| Common digits across all 36 | Pairs of groups |
| ---: | ---: |
| 2,097,176 | 3,523 |
| 4,194,304 | 2,784 |
| 4,194,328 | 35 |
| 6,291,480 | 33 |
| 8,388,608 | 32 |

Of the 32, seven guarantee one more digit for each corresponding
pair. The two lowest IDs under the stated ordering give A and B.
These 18 examples directly limit a rule using only that suffix.
It must give both members of each pair the same score. The examples
were selected on screen outcomes and cannot estimate prime yield.

Run the [check](gfn_family_four_sign_pell24_opposites.py) with
the [census](gfn_family_four_sign_pell24_census.py) and public
data file in the same directory.

~~~sh
nice -n 19 python3 -B gfn_family_four_sign_pell24_opposites.py
~~~

It replays all 628 divisors for each sign by quadratic norms,
checks the last 12 places above the common suffix two ways and
verifies each period and its prime quotients through 99 places.
This took 0.30 CPU seconds and 0.34 elapsed on one M4 thread
with 53,657,600 bytes peak RSS. A separate count on the original
binary masks reproduced all three selection counts. An independent
split-coordinate replay reproduced all 36 outcomes. A 192-bit Arb
evaluation of the conjugate product at all 36 positions enclosed
each base-ten logarithm inside a single unit interval. No GPU or
new primality outcomes. Discovery saving credited here is 0%.
