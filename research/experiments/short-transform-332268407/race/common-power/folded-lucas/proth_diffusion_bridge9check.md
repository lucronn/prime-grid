# A positive control for the \(9G\) block

Two independent scaled evaluations of the
[ZERO mask](proth_diffusion_jointmask.md) gave **zero at
\(\ell=12\)** and **one at \(\ell=14\)**. Both agreed with
direct counts for 16 shorter labels. The calculation also verifies
a single contributing path at the actual prize exponent.
[Replay](proth_diffusion_bridge9check.py)

## Setup and active path

Put \(K=166096398,\ G_*=2^K\). At full size the block has
\[
  x=9G_*+y,\qquad A=10G_*^2+b,\qquad
  0\le y\le b<160G_*.
\]
The upper digits start at place \(G_*/2\). The reindexed weights
are \(18,40\), with the legal digits \(4,5,1\) in increasing
order. The replay checks \([z^{40}]D_{18}(z)=1\).

Take \(y=b=14G_*-1\). Equality forces the entire lower weight
into the bottom digit. It passes since
\(2x+1=46G_*-1\), and \(13\) is a submask of \(45\) above the
common low ones. In the [aligned coordinates](proth_diffusion_normalize.md),
\[
 x=23G_*-1,\qquad V=16A-8x=160G_*^2+40G_*-8.
\]
The low symbols \(2x_i+V_i\), with \(x_i,V_i\) denoting bits,
are three copies of 2 followed by \(K-3\) copies of 3.
The high words are \(22,160G_*+39\). The 104-dimensional machine
gives one, skipping a run only upon exact vector repetition.

## Keeping the high columns fixed

For the scaled checks set \(G=2^\ell\) and keep the two upper
weights \(9G,10G^2\). Let \(X=9G+y\) and \(D=16b-8X\).
The machine reads the low \(\ell\) bits of \(X,D\) followed by
the high words
\[
             i=\lfloor X/G\rfloor,\qquad
             160G_*+p,\quad p=\lfloor D/G\rfloor .
\]
This keeps the prize-size run above the changing low words.
The bottom digit range and **every** subset test use the
scaled leading weight \(9G\). The lower digit positions are
\(0,\ldots,\ell-2\).

Initially \(9\le i\le168,\ -72\le p\le2487\). The replay forms
the reverse columns in this rectangle, pruning exact zero
vectors. The low positions can add from 0 through 8 to
\(p+8i\) in \(\lfloor16b/G\rfloor\). No nonzero column has
\(2552\le p+8i<2560\), so keeping \(p+8i<2560\) imposes
\(b<160G\) exactly on contributing terms. Every retained column
satisfies \(p-8i+144<144\). Since
\[
      16(b-y)/G < p-8i+145,
\]
the integer bound proves \(b-y<9G\).

## Summing digits and checking the raw counts

Remove the bottom digit \(d\) and call the remaining lower
weights \(u,z\). Put \(W=2z-u\). Then
\[
 y=2u+d,\quad b=y+2W,\quad 0\le u\le W<9G/2,\quad
 D=8y+32W-72G .
\]
One more binary composition reads \(u,16W\) and sums the two
allowed choices of each digit bit when the preceding bit of
\(X\) is one. The high digit part \(s=\lfloor d/G\rfloor<160\)
is legal exactly when it is a submask of \(2i\) plus the last
low bit of \(X\). Apply the retained high columns and minimize
the resulting linear representation. Its dimension is 316.

At each lower position \(j\ge1\), the binary weight \(u_j\) of
the remaining lower digits is augmented by \(9G/2^j\) in the
subset test. A digit has form \((u_j\bmod2)+2s\), where \(s\)
is a submask of \(u_j+9G/2^j\). The child has binary weight
\(\lfloor u_j/2\rfloor-s\ge0\). The corresponding coordinate
satisfies \(W_j=u_j+4W_{j+1}\). Starting from empty lower digits
at position \(\ell-1\), XOR the packed child rows for every
allowed \(s\) and map them by this coordinate rule. A child
weight above the remaining budget divided by four can be
discarded. The last layer streams its nonzero coefficients
directly through the pairing of the two machine halves at a
ten-bit cut. This keeps the largest stored layer at
\(18432\times18432\) bits.

| \(\ell\) | Odd child coefficients | Odd bottom-digit sums | XOR |
|---:|---:|---:|---:|
| 12 | 5,034,457 | 2,065,262 | 0 |
| 14 | 83,501,055 | 34,323,301 | 1 |

For each \(c\), the entries below count positive odd/even
two-square representations of \(a^2+4ac\,2^{\ell+4}\) in order
\(a=1,3,5,7,9,11,13,15\). The parity across both rows for each
length agrees with the digit calculation.

| \(\ell\) | \(c\) | Counts |
|---:|---:|---|
| 12 | 7 | 0, 0, 0, 8, 1, 0, 0, 0 |
| 12 | 9 | 2, 1, 4, 0, 8, 0, 0, 4 |
| 14 | 7 | 1, 0, 0, 2, 2, 0, 0, 0 |
| 14 | 9 | 2, 0, 2, 0, 2, 0, 0, 0 |

The scaled tests check both output values. The full-size
contribution requires the separate symbolic identity.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_bridge9check.py
~~~

The script compiles its embedded single-thread C calculation
with the local `cc` in a temporary directory. The low-priority
replay took 2.2335 internal Python CPU seconds, 2.78 user
seconds and 0.17 system seconds including compilation and the
C child, 3.10 elapsed seconds and 85,164,032 bytes peak resident
memory. GPU and Colab use was zero.
