# Independent machine checks for the 147-band formula

The [ordinary two-digit machine](proth_diffusion_compose.md)
for the [cap-64 selection](proth_diffusion_wide.py) verifies both
window tables, including their extra terminal heads. The machine
also yields the following bounds. In the full digit sum, after
grouping equal upper weights, it suffices to retain
\[
                        R<x<M/2,\qquad A<41M/64.
\]
Here \(N=332192803,\ M=2^N,\ R=2^{166096401}\), with \(x,A\)
the binary and radix-four weights after summing the first two
digits. [Replay](proth_diffusion_widecheck.py)

## All four terminal heads

The replay obtains the bands from the cap-64 solve and constructs
the machine directly from the two signed operands and the subset
tests for each removed digit. The upper bounds on each coordinate
of the terminal head are \(21,5,1\) at the three successive depths.
The final machine has 430 dimensions. Its output columns in order
\((\lfloor x/M\rfloor,\lfloor A/M\rfloor)=(0,0),(0,1),(1,0),(1,1)\)
have Hamming weights \(59,0,59,11\).

The band bound gives \(x\le A\le64M/48=4M/3\). For the current
bottom digit \(d_0\), the cost of every other digit is at least
twice its binary weight, so \(A\ge2x-d_0\). If \(x\ge M\), then
\(d_0\le x<2M\) and \(d_0\) is a submask of \(2x+1\), forcing
\(d_0\le2x+1-2M\). This would give \(A\ge2M-1>4M/3\).
Thus only the two heads with first coordinate zero can occur.
The column for \((0,1)\) is identically zero, so all
contributing paths have \(A<M\).

From the \((0,0)\) column, read three leading ones in \(A\) with
either choice of each corresponding \(x\) bit. The numbers of
distinct nonzero columns after these steps are 2, 1 and 0. Hence
\(A<7M/8\). Now \(M/2\le x<M\) would give
\(d_0\le2x+1-M\), so \(A\ge M-1\), a contradiction.
With the top \(x\) bit fixed to zero, read all six-bit cost prefixes
from 40 through 63, allowing any of the next five \(x\) bits.
Only 40 leaves a nonzero column. This proves \(A<41M/64\) and
limits the upper cost \(v\) to 81 and 327 at the two splits below.

At \(x<R\) the [31 permitted leading bytes](proth_diffusion_jointmask.md)
of \(A\) all give zero columns. These prefixes use upper
multiplicities modulo two. The all-zero words and the unique
path at \(x=R,\ A=R^2\) also return zero.

## Comparison against all window codes

For \(j=3,4\), put \(k=2j-5,\ F=R/2^j\). Then
\(F^2=M/2^{k+6}\). Construct the eight-bit codes for all costs
\(0\le v\le64\cdot2^k\) by the [window matrices](proth_diffusion_windows.md).
The small inputs below supply the bottom eight bits of \(x,b\).
Keep the true offset \(vF^2\) in \(A=vF^2+b\). Read the low bits
and skip the middle zero run by exact repetition of the forward
row. Append \(k+6\) bits of \(v\) low first, with zero \(x\) bits.
The endpoint 128 or 512 has all these low \(v\) bits zero and uses
terminal head \((0,1)\). Both endpoint codes are zero.
The table for \(j=3\) equals every fourth entry of that for \(j=4\).

For the first comparison, replace the lower scale by four with
incoming \(u=1,2,3\). Directly enumerate two lower digits:
\(x_1=2u+d_1,\ x=2x_1+d_0,\ b=4d_1+d_0\). Impose the subset
tests and \(b<60u+4\), sufficient by the
[constant-term order bound](proth_diffusion_core.md). XOR all
their forward rows. For each odd \(a\) from 1 through 15, count
positive odd/even square representations of
\[
                 a^2+256ac,\qquad c=u-2s>0,\quad s\subseteq u .
\]
Taking the parity over \(s\) gives packed eight-bit masks
1, 16 and 2, respectively. Each direct machine output must equal
the binary inner product of this mask with the code at \(v\).

A second comparison tests all eight independent coordinates.
Use the individual formal inputs
\[
 (x,b)=(1,0),(1,1),(2,0),(3,0),(3,1),(4,1),(4,2),(5,0).
\]
For each \(a\), the unaggregated constant term is
\[
 \operatorname{CT}_T
  \left(\sum_{i\ge0}T^{4^i}\right)
  A_{3,a}A_{4,a} A_{5,a}^{-8x-2} T^{64b-4x}.
\]
This is the single-input formula before summing the lower digits,
so these inputs can be used as formal probes. If the three root
orders are \(p,q,r\), read the coefficient at
\(4x+(8x+2)r-p-q-64b\) of the series after removing those orders.
The index is below 315 since \(x\le5,\ r\le7\).
The eight resulting probe masks are 80, 128, 40, 165, 24, 172,
240 and 83. They have binary rank eight, so the eight machine
answers at each \(v\) determine the entire code.

| Split \(j\) | Codes | Nonzero codes | Direct square checks | Ones | Laurent checks | Ones |
|---:|---:|---:|---:|---:|---:|---:|
| 3 | 129 | 57 | 387 | 85 | 1,032 | 225 |
| 4 | 513 | 213 | 1,539 | 327 | 4,104 | 842 |

All 7,062 comparisons agreed. The low-priority replay used
1.0983 internal CPU seconds, 1.31 elapsed seconds and 59,375,616
bytes peak resident memory. Exploratory checks were additional.
GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_widecheck.py
~~~
