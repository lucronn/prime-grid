# Can a second quadratic form generate a candidate?

For every \(N=1+127\cdot4^h\) with \(h\ge166096402\), a representation by
\(x^2+y^2\) or \(x^2+2y^2\) requires **at least 26 shared binary positions**
if each coefficient has magnitude below \(2^{64}\). With 26 positions the
even coordinate must be divisible by \(2^{45847367}\). If that coordinate
has at most 132 trailing zeros, at least 44 positions are necessary.
These are bounds for exact integer representations. See the
[earlier root bounds](grid_heritage_quintic.md#arbitrary-choices-of-a-few-binary-shifts)
for modular formulas allowing division.

The [replay](grid_heritage_bisparse.py) found a three-position example at
\(h=12\). It generates a new family if the multiplier can vary. Among the
first 13 tested prize-size members of that family, three survived trial
division through \(2^{20}\). Their primality is unknown. The fixed grid
loses zero candidates by this argument.

## A three-position hit

At \(j=2h=24\) the prime \(2130706433\) equals \(32767^2+32512^2\).
Writing the coordinates as \(2^{15}-1\) and \(2^{15}-2^8\) gives the identity
\[
 (2^{2k-1}-1)^2+(2^{2k-1}-2^k)^2
 =1+(2^{k-1}-1)2^{3k}.
\]
The multiplier equals 127 only for \(k=8\). The coordinates are coprime.
Both are units modulo every odd prime divisor of the sum, so all such
divisors are 1 modulo four. At \(k=4\) the same formula gives
\(28673=53\cdot541\). The representation alone therefore gives no
selection among the members of this family.

For positive \(k\) divisible by four, the number is 5 modulo 12, and its
odd multiplier is below \(2^{3k}\). The base-three Proth congruence is
necessary by quadratic reciprocity and sufficient by Proth's theorem.
Among the 75 multiples of four from 4 through 300, exactly \(k=8,172\)
passed, giving primes of 31 and 687 bits.

The replay checked all 82,024 odd primes through \(2^{20}\) on the
survivors, stopping on the first small divisor for other members. These
were the survivors for multiples of four from 83,048,204 through 83,048,252.

| k | Decimal digits |
|---:|---:|
| 83,048,208 | 100,000,007 |
| 83,048,228 | 100,000,031 |
| 83,048,248 | 100,000,055 |

The sample is small and yields no measured speedup in prime discovery.

## Minimum shared positions on the fixed grid

Write \(Q(x,y)=x^2+D y^2\) for \(D=1,2\). Both forms represent each
prime on this grid because it is 1 modulo eight. This follows by splitting
in the Euclidean rings \(\mathbf Z[i]\) and \(\mathbf Z[\sqrt{-2}]\).
Choose x odd, swapping the two coordinates for \(D=1\) if necessary.
Then y is even and nonzero, since \(N=2\bmod3\). Put \(v=v_2(y)\).

Allow \((x,y)=\sum_{i=1}^s w_i2^{e_i}\) for arbitrary distinct
nonnegative integer exponents, and nonzero vectors \(w_i\) whose two
integer entries have absolute values less than \(2^b\). Each entry may
have either sign or vanish. A position counts once even when both entries
are nonzero. The lower bounds below are uniform over the specified grid,
including composite labels when the form represents them.

| b | Any v | v ≤ 1,000,000 | v ≤ 1,024 | v ≤ 2b + 4 |
|---:|---:|---:|---:|---:|
| 1 | 31 | 37 | 47 | 53 |
| 8 | 29 | 35 | 45 | 50 |
| 16 | 28 | 34 | 44 | 48 |
| 32 | 27 | 33 | 43 | 46 |
| 64 | 26 | 32 | 42 | 44 |
| 128 | 25 | 31 | 40 | 42 |
| 1,024 | 21 | 27 | 35 | 35 |
| 100,000 | 13 | 18 | 20 | 20 |

### From the high end

Order the exponents from high to low. Set \(r_i=\max(0,h-e_i)\),
\(r_0=0,\ A=b+7,\ G=2b+4\) and
\[
 z_i=\sum_{\ell\le i}w_\ell 2^{e_\ell-h},\qquad
 \delta_i=Q(z_i)-127 .
\]
We have \(r_1\le b\) by summing the geometric series for the length
\(\sqrt{Q(z_s)}\), which exceeds 11. Also \(r_s=h\) by oddness.
Every \(\delta_i\) is nonzero because \(-D\) is a nonsquare modulo 127.
Indeed the valuation at 127 of a nonzero rational norm is even, as seen
by removing the common power of 127 from both coordinates. Consequently
\(|\delta_i|\ge 2^{-2r_i}\).

If \(r_{i+1}>A\), the omitted tail has length below \(2^{b+2-r_{i+1}}\)
by summing the geometric series. Since \(\sqrt{Q(z_s)}<12\) and
\(Q(z_s)=127+2^{-2h}\), this gives
\(|\delta_i|<2^{A-r_{i+1}}\). In particular, always
\[
 r_{i+1}\le 2r_i+A.
\]

Call a step to \(r_{i+1}\) fast if
\(r_{i+1}>r_i+r_{i-1}+A+G\). This implies \(r_i-r_{i-1}>G\).
The integer \(2^{2r_i}\delta_i\) agrees with \(Q(w_i)\) modulo
\(2^{r_i-r_{i-1}}\), by clearing the denominator of the final term.
The bound on \(\delta_i\) puts the absolute value of the integer below
\(2^{r_i-r_{i-1}-G}\), and \(Q(w_i)<3\cdot2^{2b}\).
Their difference is smaller than the modulus, so they agree exactly.
Writing \(B\) for the bilinear form with \(B(w,w)=Q(w)\) gives
\[
 2B(z_{i-1},w_i)=-2^{r_i}\delta_{i-1}.                 \tag{1}
\]

**Two consecutive fast steps force an earlier short gap.**
Suppose the steps to \(r_i,r_{i+1}\) are fast. Then
\(r_{i-2}-r_{i-3}\le G\), with missing entries treated as zero.
Otherwise all three gaps ending at \(r_{i-2},r_{i-1},r_i\) exceed G.
Multiply (1) by \(2^{r_{i-1}}\) and reduce modulo \(2^G\).
The right side vanishes because \(r_i-r_{i-1}>G\).
Only \(2B(w_{i-1},w_i)\) remains on the left. Its magnitude is below
\(6\cdot2^{2b}<2^G\), hence it vanishes. The preceding fast step gives
\(B(w_{i-2},w_{i-1})=0\) by the same argument.

Now omit the zero pairing from (1) and multiply by \(2^{r_{i-2}}\).
The right side again vanishes modulo \(2^G\), since
\[
 r_i+r_{i-2}-2r_{i-1}>G
\]
by fast growth to \(r_i\) and \(r_{i-1}\le2r_{i-2}+A\).
This gives \(B(w_{i-2},w_i)=0\). Three nonzero pairwise orthogonal
vectors in a positive-definite plane are impossible.

The replay bounds \(r_i\) by keeping the last three flags for gaps at
most G and the last fast flag. For each state it stores separate upper
bounds on \(r_i,r_{i-1}\). Start at \((b,0)\) with three short gaps and
no fast step. A short gap allows a rise of at most G. A nonfast step
has the additional bound \(r_{i+1}\le r_i+r_{i-1}+A+G\).
A fast step is allowed if the last step was ordinary or the oldest
gap was short. All moves obey \(r_{i+1}\le2r_i+A\).
Taking coordinatewise maxima on merging states gives valid upper bounds
because every update is monotone. Write \(M_i\) for the largest bound
on \(r_i\). At \(b=64\), \(M_{25}=133922929\) and \(M_{26}=223205017\).

### From the low end

Reorder the positions as \(0=u_1<\cdots<u_s\).
For a prefix ending at \(u_i\), its norm minus one is divisible by
\(2^{\min(u_{i+1},2h)}\). If \(u_{i+1}>v\), the prefix has nonzero
second coordinate and odd first coordinate, so this difference is
positive. It is smaller than \(2^{2u_i+G}\) by summing the coefficients.
Thus \(\min(u_{i+1},2h)\le\max(v,2u_i+G)\).

Set \(L_1=0,\ L_2=\max(v,G)\), and \(L_{i+1}=2L_i+G\) thereafter.
By induction \(\min(u_i,2h)\le L_i\), hence
\[
          h\le \min_{1\le i\le s}\{L_i+M_{s+1-i}\}.
\]
For \(b=64\), the resulting necessary valuations for 26, 32, 40 and
43 positions are respectively 45,847,367, 716,236, 2,667 and 218.
There is no assumption on the distribution of valuations.

## Exact small examples

The replay tested all even \(8\le j\le1200\) using the deterministic
base-three Proth criterion. At each prime p the value
\(z=3^{(p-1)/8}\bmod p\) has order eight. Cornacchia's algorithm uses
\(z^2\) and \(z^2(z+z^{-1})\) as roots of \(-1,-2\), respectively.
All 24 representations passed exact substitution. At \(j=1098\)
the minimum counts using signed unit digits were 277 and 283, and the
minimum counts using 64-bit magnitudes were both nine.

To see why the count is exact, first allow repeated positions. Put
\(R=2^b\). Combine any two words at position zero using quotient and
remainder modulo R in each coordinate, moving the quotient to position b.
Repeat until at most one word remains at zero. Dividing an even pair
by two now preserves the optimum, since the word at zero has two even
coefficients and scaling back is immediate. When one coordinate is odd,
position zero is compulsory. Any word at position
\(0<t<b\) can be combined with the word at zero and redistributed to
positions zero and b by truncating division by R in each coordinate.
Indeed \((R-1)(1+2^t)<R^2\), so the quotient and remainder both fit.
Thus a lowest word can always be followed by positions at least b.
After it is removed and the pair divided by R, each coordinate is
rounded independently up or down. The replay takes the minimum over
these choices. This constructs an optimal expansion with distinct
positions even in the relaxed problem. Exhaustive support enumeration agreed on 3,072 pairs
with both coordinates from zero to 31 and \(b=1,2,3\).

~~~sh
rtk proxy nice -n 19 python3 -B -u grid_heritage_bisparse.py
~~~
