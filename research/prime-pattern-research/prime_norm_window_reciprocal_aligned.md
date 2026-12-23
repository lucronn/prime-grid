# Aligning the ten-limb family with the last 16M inverses

Raising the exponent by 37,356 puts all four raw blocks in the
same inverse column. With one forced final carry, the aligned row
needs exactly 8,306,688 digits. Reconstruction and local reduction
can use residues within the same workgroup. The [arithmetic and
calendar replay](prime_norm_window_reciprocal_aligned.py) puts the
equal-odds complete-square price at **6.5939396 ms** against the
historical 137,362-year comparator. The earlier geometry allowed
6.5969052 ms. A 0.04496% decrease covers the change of candidates
under the same yield assumptions. Device throughput requires a
separate measurement.

## Column geometry and the four-bit shift

Set \(B=2^{40}\), \(W=4096\), \(m=1014W=4{,}153{,}344\) and
\(r=40m+4=166{,}133{,}764\). This is the first exponent at or
above 166,096,404 with this alignment and the same four-bit shift.
Write \(A=B^m,\ L=16A,\ P=L^2+uL+1\). The [16M representation](prime_norm_window_reciprocal_sixteenfold.md)
uses \(X\equiv xL/2^{16}\pmod P\) and \(n=2m+1=8{,}306{,}689\)
inputs including the signed top. The full square has \(2n-1=16{,}613{,}377\)
coefficients, leaving 163,839 zero checks at length \(W^2\).

For fixed \(0\le b<W\) the final inverse gives all
\(w_{aW+b}\). At \(i=aW+b\) with \(0\le a<1014\), the
four values \(w_{i+jm}\) use rows \(a+1014j\) in this same column,
for \(0\le j<4\). Row 4056 at \(b=0\) holds \(w_{4m}\).
The remaining positions in that row and all later rows are padding.
For a predecessor \(i-d\) the row within the block becomes
\(a-[b<d]\), and the column is \((b-d)\bmod W\).
A negative row gives a zero for this block. The low and high seams
have their own corrections. Using \(a\) at both sides of a column
wrap would move the predecessor forward by 4096 digits.

Group the raw square as \(\sum_{j=0}^3 C_j A^j+t A^4\), with
\(t=w_{4m}\). The identity \(L^{-1}=-L-u\bmod P\) gives
the two rows for \(f\in\{1,3,6\}\)
\[
 \begin{split}
 F&=f(16^3C_1-16 C_3-u16^4 C_0+ut),\\
 G&=f(16^3C_2-16^5 C_0-u16^2 C_3+16(u^2-1)t),\\
 F+AG&\equiv 16^4 f X^2/L\pmod P.
 \end{split}
\]
The shortened blocks need two preceding coefficients, the nine taps
need eight more, and diagonal emission needs three. Thus 13 earlier
columns suffice for the two outer blocks and five for the inner two.
A strip may recompute these columns with the same original thresholds.
The existing signed top decomposition \(K=256K'+c\) yields the
correction \(-K'P\) including the high output \(c\). Its 12 low
and 20 high terms miss the three terminal sites because \(m\ge23\).
The earlier bound below \(2^{90}\) on every corrected coefficient
applies with the same taps and shift. The replay checks 1,512
addresses including both sides of a wrap and both end rows.

The input and raw counts increase by 1,868 and 3,736 respectively.
The padded lengths, roots and butterfly counts per inverse are fixed.
All \(m/256=16{,}224\) jitter groups per half are complete. Layout,
halo reads, barriers, retained tap histories and spills depend on the
strip schedule. A direct timing control can run the ordinary 16M fold
at this same exponent. The [paired fixture](prime_norm_window_reciprocal_sixteeninput.hpp)
requires \(36\mid r\) for its long representation, whereas the aligned
exponent has remainder 28.

## Removing the extra top digit

Take \(r=40m=166{,}133{,}760,\ L=A=B^m\), so the multiplier
\(D=L/A\) is one. Represent \(x\) by \(X=xL\bmod P\).
Now \(n=2m\). The last live raw coefficient is \(w_{4m-2}\)
at row 4055, column 4094. Check all 163,841 padded values,
including \(w_{4m-1}\) in the last block. The four block rows keep
the same addresses and local history requirements. In this case
\[
 F=f(C_1-C_3-uC_0),\qquad G=f(C_2-C_0-uC_3).
\]
Then \(Y=F+LG\equiv fX^2/L\bmod P\). The unsigned shortening
windows use shift zero. Split the combined coefficients into
balanced low and middle limbs and a signed high limb as before.
For diagonal \(T_i\), put \(v_i=\lfloor(T_i+B/2)/B\rfloor\).
The complete outgoing integer is
\[
 K=v_{2m-1}+\sum_{j=0}^{11} T_{2m+j} B^j .
\]
Subtract \(K\) at the start of the low block and \(uK\) at
the start of the high block. Its 12 coefficients have magnitude
at most \(B+1025\). The changes miss the final three positions
of the high block for \(m\ge23\), so the outgoing integer is
still \(K\). The emitted balanced row represents exactly
\(Y-K(1+uL)-K L^2=Y-KP\). Even allowing both tap sums the
corrected coefficient bound is
\(6(54 B^2+12 B)+18 B^2+2B<2^{90}\).

Force \(\theta_{2m-1}=1/2\) in the jitter recoding. This sets
\(\alpha_{2m-1}=v_{2m-1}\), making the outgoing shift difference
zero. The recoding telescopes within the \(2m\) ordinary digits.
At every position the emitted magnitude is at most \(B-2\),
including at the forced last position. The row has absolute value
below \(L^2\), while \(P-L>L^2\). Thus the only possible lift
of a terminal sign is the integer \(\pm L\). Reduction one place at
a time modulo \(B\) forces every digit to vanish except the digit
\(\pm1\) at position \(m\). The base-three and base-six entrances
also use the single position \(m\).

The direct full-array check at \(m=23,64\) rebuilt the 12 outgoing
coefficients before the correction and compared the entire corrected
value against the modular oracle. Thirty-six dense steps passed for
both bases and three multipliers, including the two extreme permitted
origins at rank zero. All twelve deliberate last-threshold controls
would lose the true value if the extra top were dropped. At \(u=3\),
\(P=(L+1)^2+L\) gives a square root of minus one with stored value
\((L+1)\sqrt L\). At each length, consecutive squares emitted the
canonical negative and then positive terminal rows.

## Supply, strikes and deterministic proof

Use the [same draw](prime_norm_window_reciprocal_ten.md) of a
\(2^{27}\)-rough stride \(1\le a\le2^{325}\) and independent
uniform origin \(2^{318}\le o<2^{357}-2^{352}-2^{318}\).
Set \(u_i=3+6(o+ai)\) for \(0\le i<2^{27}\).
Then \(0<u_i<2^{360}\), \(P\) lies strictly between \(2^{2r}\)
and \(2^{2r+1}\). Both endpoints have 100,022,493 decimal
digits at \(D=16\), and 100,022,491 at \(D=1\). Since \(P\equiv1\bmod8\) and \(P\equiv2\bmod3\),
both 3 and 6 are quadratic nonresidues whenever \(P\) is prime.

A pass \(b^{(P-1)/2}=-1\bmod P\) for either base forces the
order modulo every prime divisor to be divisible by \(L\) since
\(v_2(P-1)=r\). A composite would have to split as
\((1+cL)(1+dL)\) for positive integers \(c,d\). This gives
\((cd-1)L=u-c-d<L\), forcing \(c=d=1\) and \(u=2\), impossible.
The [sparse proof](prime_norm_window_reciprocal.md#sparse-deterministic-certificates)
therefore uses \(2r-1\) squares and at most 360 small
multiplications. The counts are 332,267,527 for \(D=16\) and
332,267,519 for \(D=1\). Both increase the previous count by
about 0.02249%.

For a public prime \(p\ge5\) the struck label still has one class
\[
 o+ai=-(2^r+2^{-r}+3)/6\bmod p.
\]
Only its location changes. The retained-prefix argument for every
interval of length \(2^{318}\) uses one class per squarefree product
and counts the same cut weights. The progression smoothing and
stride estimates are uniform over these classes. The replay recomputed
the relative errors below .01156 and .01177 and minimum local
survival above .03555435. The final standard deviation bound .00016
and lower density .03553 give
\[
 \Pr(\text{fewer than }2{,}200{,}000\text{ survivors})
 \le \left(\frac{.00016}{.03553-2200000/2^{27}}\right)^2
 <6.989\cdot10^{-5}.
\]
This is supply after the public sieve. The assumed prime indicators
on that list are a separate input to the price model.

For the [six-word strike calculation](prime_norm_window_reciprocal_stride.md)
the exponents \(r\pm384\) still start with 79 above their low
21 bits. The two binary ladders still use 42 squarings. The low-bit
popcounts change from 9 and 11 to 11 and 6 at \(D=16\), or
10 and 5 at \(D=1\). Both powers at \(r\pm2048\) also retain
prefix 79. At each exponent the replay checked 48 prescribed
first and last rank hits, and 40 zero-denominator cases for
strides equal to a public prime above \(2^{27}\). The old compiled pilot
contains the old exponent. The calendar retains the 300 ns premium
per emitted prime, with fresh strikes at the new exponent. Publication
work is modeled from public prime counts. Reusing the timing envelope
assumes the changed class locations and marking pattern fit its budget.

## Jitter risk and independent replay

In the [jitter proof](prime_norm_window_reciprocal_sixteenjitter.md)
use \(2m=8{,}306{,}688\) ordinary positions, with four high
random bits per position and a 24-bit displacement per group.
The first two Chernoff exponents are at least 128.332797 and
128.140569. The old Bernstein deviation 16,454 now gives only
127.98442. With \(e=65/2048,\ V=2m(1/8+e^2)\), increasing
the deviation to 16,456 gives
\[
 h=\frac{16456^2}{2(V+2(1+e^2)16456/3)}>128.0153.
\]
The \(D=16\) ceiling \(\lceil2me^2+16456+2(552)+2\rceil=25930\)
uses units of \(B^2\).

At \(D=1\), augment the probability space with an independent
four-bit level for the last site, using that site's actual group
displacement. Apply the original Bernstein and ambiguity events
to this ideal table. Real emission ignores the auxiliary level and
forces the last threshold to one half. For every history the final
canonical shift \(h\) is still zero or one. The forced reassignment
therefore changes at most one more position. In an ordered square
coefficient this costs at most two units, by changing the first
factor and then the second. The incoming corrections are already
covered by the common drift bound. The ceiling becomes **25,932**,
within the same centered three-field lift. Removing the auxiliary
level leaves the probability of the real algorithm's errors
unchanged, since the algorithm never uses it.

For either geometry the unrecoded integer spans an interval of
width below \(2P\), giving at most two representatives for each
true residue. Including both signs, all coefficients and the two
ambiguity events, the queue bound with the corresponding live
input count \(n\) is
\[
 2(2200000)(2r-1)(2(2n-1)+2)e^{-128}
 <1.249497\cdot10^{-33}.
\]
Keep the \(1.25\cdot10^{-33}\) debit. The probability statement
requires a table drawn independently of the all-failure queue,
independent levels at different sites, independent displacements
at different groups, and the same values on every repeated access.
A randomized miss can lose a discovery.

For a hit use a separate deterministic base-six evaluation. A
canonical unsigned 32-bit expansion needs 10,383,361 digits, so
its linear square fits \(20\cdot2^{20}\). The replay verified
primality and full transform roots for 3,837,788,161, 3,628,072,961
and 3,313,500,161. They are disjoint from the primary fields. Half
their product exceeds \(10383361(2^{32}-1)^2\), covering every raw
coefficient without random recoding. Exact integer carrying and
reduction complete this arithmetic route. The 14.8664943 ms price
per replay square is an assumption for the complete computation.

## Equal-odds comparison

Use the [paired calendar](prime_norm_window_reciprocal_sixteencost.md)
with 2,219 possible releases, two seconds per handoff, one second
once for setup, 75 reserve days and one replay at the new length.
Keep the same selection rule and earlier-list penalties. At cutoff
\(z=1448\cdot2^{57}\), assume independent final prime flags at
\(e^\gamma\log_2(z)/(2r+1)\), or \(3.6182323951\cdot10^{-7}\)
at \(D=16\) and \(3.6182324823\cdot10^{-7}\) at \(D=1\).
This decreases the assumed yield by 0.02249%. It requires a fresh
assumption for this candidate family.

| D | Final yield | Largest passing price at 50,171,470 days | Launches | Score | Score at +0.1 ns |
|---:|---:|---:|---:|---:|---:|
| 16 | 100% | 6.5939390 ms | 1,978,497 | .500000001520 | .499999999532 |
| 16 | 95% | 6.2642443 ms | 2,082,628 | .500000100719 | .499999991132 |
| 1 | 100% | 6.5939396 ms | 1,978,497 | .500000001378 | .499999999692 |
| 1 | 95% | 6.2642445 ms | 2,082,627 | .500000000529 | .499999998837 |

| Complete square | Days at .50, D=16 | Days at .50, D=1 | Launches at either D |
|---:|---:|---:|---:|
| 6.5969052 ms | 50,193,521 | 50,193,520 | 1,978,477 |
| 6 ms | 45,751,677 | 45,751,676 | 1,982,801 |
| 5 ms | 38,287,883 | 38,287,882 | 1,991,197 |

The dual-geometry replay used 1.47 CPU seconds and 1.60 wall,
peak 44,187,648 bytes on one low-priority CPU thread.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_reciprocal_aligned.py
~~~
