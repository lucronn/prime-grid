# How long do the matching digits last?

## Protocol before expansion · December 24, 2026

Use the [same two examples](gfn_family_four_sign_pell24_wrap.py) as the
published first-division comparison. Keep both signs, the same shifts,
the entire 12,582,912-place suffix and the base-three Euler exponents.
Form the exact integers and use the first common exponent prefix at
which the power exceeds both candidates. Record the difference of the
two integer quotients, checking the interval prediction and the previous
minimum. Then take **one more exponent bit** with canonical reductions.
Count decimal matches, initial matching length inside the suffix, and
the longest consecutive match at each step. Inspect the last 256
positions and the boundary where the first mismatch occurs. Record
a short fixed-width histogram across the full suffix. Preserve leading
zeros. Never score positions outside that window as matches.

Check the candidate construction by independent modular arithmetic
in the quadratic ring. Check each division by exact reconstruction
and remainder range. Require the first gap and both Euler prefixes
to agree with the earlier independently calculated quantities. Compare
two counts and verify displayed windows against the full digit strings.
The first gap is tiny relative to the suffix. Test whether the second
step still has any matching run of at least 64 decimal digits. The 10%
match rate of independent uniform digits is a descriptive reference.
These two selected examples cannot establish a prediction rule or an
average cost. Run sequentially at low priority, with no GPU or cloud.

## Exact results

The interval estimate allowed the first quotient gap to end in 3
or 4. Exact division selects **3 for both groups**. In the first
row below every individual comparison uses the same digit position
in two different 100,192,927-digit candidates' remainders, and in the
second it uses a separate 100,118,833-digit pair. The window always
covers the last 12,582,912 decimal positions.

| Group | Predicted minimum differences | Actual differences after first division | After one more bit |
| ---: | ---: | ---: | ---: |
| [96,010](https://lucronn.github.io/prime-grid/pell/#echo) | 865,465 | 951,791 | 11,324,769 |
| [188,806](https://lucronn.github.io/prime-grid/pell/#echo-188806) | 20,644 | 22,709 | 11,324,199 |

| Group | Step | All matches | Percentage | Longest consecutive match | First position of that run |
| ---: | --- | ---: | ---: | ---: | ---: |
| 96,010 | First division | 11,631,121 | 92.435845% | 11,525,188 | 1 |
| 96,010 | Next bit | 1,258,143 | 9.998822% | [6](https://lucronn.github.io/prime-grid/pell/#echo-run) | 1,258,259 |
| 188,806 | First division | 12,560,203 | 99.819525% | 12,557,611 | 1 |
| 188,806 | Next bit | 1,258,713 | 10.003352% | [7](https://lucronn.github.io/prime-grid/pell/#echo-188806-run) | 6,022,312 |

Positions here count from one at the **left of the window**. The viewer
counts places from the right so that the units digit is always place one.
The first maximal runs at the second step read **369794** and **7281297**.
Their immediate neighbors disagree. At every position in each of those
two 256-place samples, the first-step digits had matched. No 64-digit
match survived anywhere in either window. In particular, an exact copy
of aligned decimal blocks of that length fails at this step on both pairs.

## The carry that crosses an extra place

Set $D=10^{12582912}$. The candidates have $P_\pm\equiv1\bmod D$.
If $X=3^e=q_\pm P_\pm+r_\pm$ with $0\le r_\pm<P_\pm$, then

$$r_- - r_+\equiv q_+ - q_-\pmod D.$$

For group 96,010 the gap has 1,057,724 digits and ends in 423931869003.
The first disagreement, 4 versus 2, is exactly 1,057,724 places from
the right. In group 188,806 the gap has 25,300 digits and ends in
242862559493. The first disagreement is **25,301 places** from the
right, 4 versus 3. Subtracting the lower 25,300 digits borrows one
from that column. The extra mismatch explains why the width of the
gap alone cannot locate the first split.

## How to reproduce the comparison

For group 96,010 use $(x,y)=(938000,22000)$ at shift zero. For
188,806 multiply $134000+663000\sqrt2$ by $(1+\sqrt2)^2$, giving
$(3054000,2257000)$. Write

$$
X+Y\sqrt2=(x+y\sqrt2)^{2^{22}},\qquad H=X^2-2Y^2,\qquad
P_s=(H-2sY)^2+(2Y+s)^2,\quad s=\pm1.
$$

The [exact calculation](gfn_family_four_sign_pell24_echo.py)
uses trace doubling after taking out the factor of 1,000. It
cross-checks the quadratic norm directly modulo three primes and
verifies $P_s\bmod D=1$. The first 28 bits of each pair's
$(P_s-1)/2$ agree, giving $e=264583558$ or $255073028$. The next bit
is 1 in all four cases, confirmed both from the exact integers and
from independent interval prefixes. The previous power is below both
moduli in each case. The next step computes $3r_s^2\bmod P_s$, giving
the residues for exponents 529167117 and 510146057 respectively.

The replay checks every exact identity $X=qP+r$ and both remainder
inequalities. It recovers the suffix a second way using $(X-q)\bmod D$
for each local division. The first gap agrees with the floor from the
[interval calculation](gfn_family_four_sign_pell24_wrap.py). A byte
comparison in 192 bins of 65,536 positions and a separate digit-by-digit
count agree on all four totals. Run lengths use the full equality mask,
including across bin boundaries. The page embeds the counts and three
aligned 256-position samples per step.

Use Python 3.12 with gmpy2 2.3.2, python-flint 0.9.0 and numpy 2.5.5.

~~~sh
nice -n 19 python -B gfn_family_four_sign_pell24_wrap.py
nice -n 19 python -B gfn_family_four_sign_pell24_echo.py
~~~

The initial exact run printed the records with the emit option. It
took 104.21 CPU seconds and 105.09 elapsed seconds at low priority on
one M4 thread, with 1,351,221,248 bytes peak RSS. The default run
verifies the embedded records. The two prefix steps leave primality
open for all four candidates. They give no campaign speedup or general
independence claim.
