# Which columns remain after using tail information?

For the [33-term formula after two digit sums](proth_diffusion_compose.md),
multiplying by the actual tail coefficients increased the middle
rank to 871 at \(m=17\). A different restriction gives a sharp
reduction in part of the prize-size calculation. When the upper
half of the binary weight is zero, a 47-state graph leaves
only **31 distinct nonzero responses** to the low bits, spanning
11 dimensions. The [29-term formula](proth_diffusion_highdigits.md)
gives 62 such responses spanning 14 dimensions. Many different high costs give the same response.
The remaining problem is summing their tail coefficients.
[Replay](proth_diffusion_actualrank.py)

## Actual polynomial times response

Write \(n=m-4,\ M=2^n,\ L=\lfloor n/2\rfloor\). At
\(0\le x\le A\le29M/48\) form binary matrices
\[
 F(x,A)=[z^A]D_x(z),\qquad G(x,A)=F(x,A)\,f_2(x,A).
\]
Each row holds the low \(L\) bits of \(x,A\) and each column
their remaining high parts. Fill entries outside the range with
zero. Evaluate the machine for \(f_2\) by multiplying from both
ends and pairing at the cut.

| \(m\) | Rank of \(F\) | Ones, 33 terms | Rank, 33 terms | Ones, 29 terms | Rank, 29 terms |
|---:|---:|---:|---:|---:|---:|
| 9 | 4 | 6 | 4 | 6 | 3 |
| 11 | 10 | 47 | 13 | 44 | 15 |
| 13 | 21 | 680 | 58 | 701 | 59 |
| 15 | 46 | 11,548 | 226 | 11,746 | 226 |
| 17 | 92 | 202,702 | 871 | 205,519 | 872 |

The ten checks include the original auxiliary bits from direct square
counts and each formula's boundary terms. These are ranks of the specified
zero-filled products. A computation designed only for supported
inputs can assign arbitrary values elsewhere. The observations
do not bound its minimum possible rank.

## Restricting the high word first

Use \(n=332192803=4t+3,\ L=166096401=2t+1\).
If \(x<2^L\) then
\[
       A\le\sum_{i=0}^{L-1}4^i=(4^L-1)/3 .
\]
Indeed carrying any pair of binary units increases the radix-four
cost. Thus the high part of \(A\) is at most
\(\lfloor2^L/3\rfloor\), whose \(L+1\) bits are a leading zero,
\(t\) copies of 01, and a final zero.

Use only this necessary high-word bound in the following count.
Leave the low words free. Obtain the span of all low-word rows
by the [fixed-length recurrence](proth_diffusion_compose.md).
Start with the terminal column and multiply backwards through
the first high zero. For each subsequent bit of \(A\), the
matching bit of \(x\) is zero. Generate two bits at a time,
storing the full response vector and whether the prefix is
still equal to the bound. When equal the two bits must be
00 or 01. When below it all four choices are allowed. Zero
vectors can be discarded. The graphs close at 47 and 75 vertices respectively.

Append the final bit under the same comparison and pair each
column with the basis of low-word rows. The set of reachable
vertices stabilizes within 86 steps. After the last bit,
the 33-term formula has 31 different nonzero columns with binary rank
11. Counting words with multiplicity gives
\[
 278+321\binom{t-5}{1}+229\binom{t-5}{2}
     +92\binom{t-5}{3}+16\binom{t-5}{4}
   =31\,712\,437\,254\,155\,899\,715\,104\,576\,990\,308.
\]
For the 29-term version the analogous count is
\[
 \sum_{i=0}^5 c_i\binom{t-5}{i}
 =1\,053\,464\,275\,545\,850\,313\,488\,295\,846\,905\,242\,439\,170,
 \qquad (c_0,\ldots,c_5)=(327,506,569,418,176,32).
\]
To certify both evaluations, keep the terminal low-word span fixed
and vary the number of two-bit steps. Each count comes from powers
of the respective integer adjacency matrix. Its sixth forward
difference satisfies the same recurrence of order at most the
matrix size by Cayley–Hamilton. Starting at step five the first
47 or 75 such differences respectively vanish. All subsequent
ones therefore vanish as well. This proves the formulas through
the target step \(t=83048200\).

A high word can admit a response on arbitrary low words yet
have no actual contribution. In particular the
[exact lower boundary](proth_diffusion_boundary.md) eliminates
all but one small entry across the two masks after enforcing \(x\le A\).
The high-word reduction applies only to \(x<2^L\) and leaves
the other part of the range open as well.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_actualrank.py
~~~

The low-priority M4 replay used 3.0073 internal CPU seconds,
3.21 elapsed seconds and 49,053,696 bytes peak resident memory.
GPU and Colab use was zero.
