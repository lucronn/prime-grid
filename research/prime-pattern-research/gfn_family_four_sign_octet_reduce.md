# Eight reductions including the signed terminal correction

## Result · December 23, 2026

A degree-eight terminal can finish in **eight wide reciprocal
reductions** on both the filtered and ordinary paths. With
the [two-sided preweight](gfn_family_four_sign_preweight.md),
the last raw dot contributes only to the filter's starting
value. Combining them saves one further reduction after
the [earlier upper-half wrap](gfn_discovery_terminal_pairs.md#strict-pairs).
The change applies to squares and products in the same
terminal basis. It keeps the eleven transforms and carry.

## Accumulate just eight dots

In the five filtered fields let $J^8=t$, $\delta=\Delta(t)$
and use the weighted inputs $x_i=\delta^i f_i$. Write
$v=t/\delta^8$ when $\delta\ne0$. For an ordinary field
or a zero embedding use $v=t$ with unweighted inputs.
Take all input words in $[0,q)$.

Precompute $z_j=v x_j\bmod q$ for $j=4,5,6,7$. For
each pair $i\le j$ accumulate in $D_{(i+j)\bmod8}$ the
integer

$$
(2-[i=j])x_i
\begin{cases}
x_j & i+j<8,\\
z_j & i+j\ge8 .
\end{cases}
$$

Every wrapped pair has $j\ge4$. The four wrapped
diagonals require all four preweights in this scheme.
For a product of distinct inputs iterate over all ordered
pairs without doubling and preweight the right input at
indices 1 through 7. This is minimal for moving a wrap
onto one operand of every wrapped product since the
seven pairs $(i,8-i)$ form a matching. Both designs give

$$
0\le D_i\le 8(q-1)^2,\qquad
D_i\bmod q=[X^i]f_{\rm scaled}(X)^2\bmod (X^8-v)
$$

with the corresponding product for distinct inputs.
An ordinary terminal reduces all eight dots separately.

## Fuse the last dot

For a filtered terminal with nonzero $\delta$, compute
$c_i=D_i\bmod q$ only at $i=0,\ldots,6$. Then

$$
S=D_7+\sum_{i=0}^6 c_i,\quad F=\frac{t}{t-\delta^8}\bmod q,\quad
k'_0=F S\bmod q,\quad k'_{i+1}=k'_i-c_i\bmod q.
$$

The intermediate $c_7$ occurs only in the initial
sum, so $D_7$ can remain unreduced. The bound
$8(q-1)^2+7(q-1)<2^{64}$ holds through $q<1104000000$.
The [inverse schedule](gfn_family_four_sign_preweight.md#paying-for-only-a-fraction-of-the-lane-scales)
absorbs $\lambda^k\delta^{-i}$. For $\delta=0$ omit
the entire prefix and apply only the unit in the inverse.
The original nonsingularity condition $t\ne\delta^8$
still applies.

One option uses the existing ordinary reciprocal on S
and a separate constant product by F. A second option
absorbs that product into the reduction. Precompute
$R=\lfloor2^{64}F/q\rfloor$ and take

$$
h=\lfloor SR/2^{64}\rfloor,\qquad
r=((S\bmod2^{32})F-(h\bmod2^{32})q)\bmod2^{32}.
$$

Since $0\le SF/q-SR/2^{64}<1$, the quotient h is
exact or one low. Thus $0\le SF-hq<2q<2^{32}$,
and the wrapped low word r equals that integer.
Subtract q once when needed. This requires unsigned
high multiplication, including on the largest inputs.

For the signed rounded multiply in the [vector path](gfn_family_four_sign_vector.h),
use $c=\operatorname{round}(2^{31}v/q)$ and compute
$xv-q\operatorname{round}(xc/2^{31})$. Its absolute
value is at most $q(1/2+q/2^{32})<.758q$ for canonical
x. The sibling root has opposite sign, so negate that
result there before converting to a nonnegative word.

## Static comparison

Compare to reducing all 15 occupied convolution rows,
wrapping seven high rows, then reducing the total and
multiplying by F on a filtered terminal. Give the old
path the empty row 15 for free. The counts below use
the second option and count one reciprocal reduction
for the weighted finish, including a separate debit for
its extra low product.

| Per octet | Wide reductions | Modular constant products | Extra low products |
| --- | ---: | ---: | ---: |
| Ordinary, old | 15 | 7 | 0 |
| Ordinary, new square | 8 | 4 | 0 |
| Ordinary, new product | 8 | 7 | 0 |
| Filtered, old | 16 | 8 | 0 |
| Filtered, new square | 8 | 4 | 1 |
| Filtered, new product | 8 | 7 | 1 |

With $2^{18}$ octets per field, the six ordinary and
five filtered fields save 21,495,808 wide reductions
and 9,961,472 modular constant products per square.
The weighted finish adds 1,310,720 low products and
needs a 64-bit reciprocal alongside F. Relative to the
old 32-bit reciprocal, this adds 5 MiB across the five
fields using packed arrays, or 10 MiB with 16-byte
records. The separate-product option avoids this extra
storage and retains the same reduction count.

Each square still takes 36 raw products. Grouping them
into eight dots replaces seven modular joins by seven
additional wide accumulations if the first term starts
each sum. Wrapped inputs must now be ready before those
dots. The filtered final reduction depends on the other
seven. Table reads, setup, scheduling, vector shuffles
and elapsed time need a matched test. These counts apply
to the stated terminal baseline and give no campaign
timing credit.

## Checks

The [exact replay](gfn_family_four_sign_octet_reduce.py)
uses all eleven primes, four physical root classes and
their siblings, the eight host geometries and both signs.
It reverses the input scaling and checks the original
linear filter equation by ordered integer convolution.
Unit vectors and pair sums cover every square coefficient
on one geometry per field, orientation and root. All
ordered pairs of unit vectors cover the mixed product
there. Other checks include dense random and maximum
inputs. All 9,152 squares, 14,080 products, 160 extra
zero-embedding controls and 352 reciprocal boundary
cases passed.

Use the [one-thread environment](gfn_family_four_flags.md#reproduction).

~~~sh
probe gfn_family_four_sign_octet_reduce.py
~~~

One low-priority M4 thread used 1.12 CPU / 1.21 wall
seconds with 76,939,264 bytes peak RSS.
