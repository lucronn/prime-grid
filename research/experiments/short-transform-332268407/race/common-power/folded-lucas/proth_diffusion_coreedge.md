# First odd lower cost after the constant-term window

For the [96-band formula](proth_diffusion_recode.md), the full
partial sum through the lower cost \(b_{13}\) defined below is **one**.
Thus
\[
 J_1(29)=1\ \oplus\
   \bigoplus_{\substack{\text{legal paths}\\ x>R,\ b>b_{13}}} f_{96}(x,A).
\]
Larger costs can change the final parity. This gives an exact partial
sum. The cost cutoff gives no runtime estimate. [Replay](proth_diffusion_coreedge.py)

After the initial two digits, put \(K=166096398,\ F=2^K,\ R=8F,\ M=128F^2\).
Split the remaining digits at place \(K\) as in the
[constant-term calculation](proth_diffusion_core.md). Write
\(x=uF+y,\ A=vF^2+b\), with \(y,b\) the binary and radix-four
weights of the lower digits. Here
\[
       C=M/131072,\qquad H=8C=F^2/128.
\]
For each \(b\), sum all admissible digit contributions modulo two.
The first \(b\ge C\) with an odd sum is \(b_{11}\) in the
[102-band formula](proth_diffusion_jointmask.md) and \(b_{13}\)
in the 96-band formula.

Define \(W(t)\) by reading the ordinary radix-four digits of \(t\),
replacing each 2 by 1 and adding 4 one place lower, then valuing
the result in binary. For \(u=11,13\) define
\[
 \begin{split}
 C_0&=(16u+3)\cdot2^{K-5},\qquad C_{i+1}=W(C_i)/2\quad(0\le i<23),\\
 S_u&=\sum_{i=0}^{23} C_i,\qquad b_u=H+S_u+1189,\qquad x_u=2S_u+2375.
 \end{split}
\]
The triples of initial coefficients at powers
\(K-5,83048195,41524096\) are respectively \((179,41,15)\)
and \((211,57,23)\). Both reach \(C_3=9\cdot2^{20762047}\),
\(C_{23}=7\cdot2^{17}\) and \(W(C_{23})=2304\).
Every use of this replacement in the recursion has a free lower
place below the last 2.

| Bands | Lower cost | Binary weight | Active upper costs \(v\) at that weight | XOR |
|---:|---|---|---|---:|
| 102 | \(b_{11}\) | \(x_{11}\) | 29, 67, 69 | 1 |
| 96 | \(b_{11}\) | \(x_{11}\) | 67, 69 | 0 |
| 96 | \(b_{13}\) | \(x_{13}\) | 31 | 1 |

For the 96-band formula the two copies at upper weight 11 cancel
throughout this interval, including at \(b_{13}\). The table gives
the first hits for each upper weight.

## Initial terms and permitted heads

The replay regenerates the 96 bands by solving at cap 42.
The [raw profile identity](proth_diffusion_recode.md) has three
unit profiles and seven selected empty-path heights, so the
additive constant vanishes. The same calculation proves that
all costs \(b<C\) sum to zero in this formula. In the 102-band
formula that core reduces to three unresolved parities.

Both machines give zero on the all-zero input. For \(x<R\)
the 31 possible high bytes of \(A\) all give zero columns, so
the low-weight cancellation also holds at each fixed \(b\).
At \(x=R\) the unique digit string has \(A=R^2\) and \(b=0\).
The direct machine responses here are one for 102 bands and zero
for 96. Only the 96-band result above removes \(x=R\) explicitly.

For both formulas \(x\le A\le d_{\max}M/48<M\), so each coordinate
has terminal head zero. The respective bounds on \(v\) are 106 and
112, with \(u\le v\). Upper digit strings with the same \((u,v)\)
have identical lower rules and response. Keeping only the odd
coefficients of \(D_u\) at \(v\) leaves 337 and 357 pairs.
The latter cover 84 values of \(v\), including the endpoint 112.
For the small \(b\) considered below, the column at 112 after the
first seven bits is zero.

## Prefix bounds

Read the [two-digit response](proth_diffusion_compose.md) from the
most significant end of \(N=2K+7\) positions using symbols
\(2x_i+A_i\) for bits of \(x,A\).

Take \(h=C,2C,4C\) and \(h\le b<2h\).
We have \(x\le b+112F\). If \(x\ge2h\), the bottom digit obeys
\(d_0\le x<4h\) and is a submask of \(2x+1\), hence
\(d_0\le2x+1-4h\). Every other lower digit costs at least twice
its binary weight. Consequently
\[
 b\ge2(x-uF)-d_0\ge4h-2uF-1>2h,
\]
a contradiction. If \(h\le x<2h\), the same reasoning gives
\(b\ge2h-2uF-1\), forcing the next three bits of \(b\) below its
leading bit to be ones.

Read the seven bits of \(v\), then 9, 8 or 7 zero columns,
respectively, up to the leading bit of \(b\). In each case the
resulting columns span eight dimensions. At that leading bit
\(x<h\) gives zero, while \(x\ge h\) leaves rank four. For the
three subsequent cost bits fixed to one, using both choices of
each binary-weight bit, the successive ranks are 2, 1 and zero.
Thus \([C,H)\) contributes zero.

Write \(b=H+\delta\) with \(0\le\delta<7F\). The same digit
inequalities force \(x<H\). Read seven bits of \(v\), six zeros
and the leading one of \(b\), with all corresponding \(x\) bits
zero. For each formula the nonzero columns here are identical
within that formula.

* In the 102-band calculation 60 odd upper pairs have a nonzero
  column. The only such pairs with \(u<12\) are
  \((11,29),(11,67),(11,69)\).
* In the 96-band calculation 50 odd upper pairs have a nonzero
  column. The active values of \(v\) are 27, 31, 35, 37, 41,
  53, 55, 59, 63, 67, 69, 73 and 75. The only active pairs with
  \(u<14\) are \((11,67),(11,69),(13,31)\). The first two have
  the same upper binary weight and identical columns, so they
  cancel for **every** lower digit continuation in this range.

For the remaining column scan, track the excess \(e\) of the
binary-weight prefix over twice the prefix of \(\delta\), initially
zero. At the next bits \(i,j\), replace \(e\) by \(2e+i-2j\).
Negative values stay negative, and values at least two stay at
least two. To test all \(x\ge2\delta\), discard negative values
and merge those at least two. Close the three column spans under
these transitions, starting with the common column. The dimensions
at \(e=0,1,\ge2\) are \(9,4,0\). Every vector has zero output
against the initial row. Thus a nonzero contribution requires
\(x<2\delta\). For \(\delta<6F\) this forces \(u<12\), and
for \(\delta<7F\) it forces \(u<14\). These bounds suffice for
\(b_{11}\) and \(b_{13}\), respectively.

## Carry lower bound and the sparse recursion

For ordinary radix-four digits \(r_j\) of \(b\), the
[carry calculation](proth_diffusion_contract.md) gives
\[
 d_j=r_j+4c_j-c_{j-1},\qquad
 y=\sum_j2^jr_j+\sum_j 2^{j+1}c_j,\qquad c_j\ge0,\quad c_{-1}=0 .
\]
A digit congruent to two modulo four would be even with bit one
set, impossible for a submask of \(2x_j+1\) where \(x_j\) has
the parity of \(d_j\). Thus each ordinary 2 forces \(c_{j-1}\ge1\).
Taking just those mandatory carries in a block gives its lower
bound \(W\). Extra carries increase the binary weight.

Fix \(u=11\) or \(13\), and restrict to \(\delta\le S_u+1189\).
The leading block \(H\) alone forces \(y\ge3F/16\). Therefore
\(2\delta>x\ge uF+3F/16=2C_0\). Once \(\delta\) is at least a
partial sum through \(C_i\), that prefix is present in its ordinary
radix-four digits. Indeed the entire remaining tail through 1189
fits strictly below the last position of the prefix, even after
the replacements. The replay checks separation of consecutive
blocks and the bottom position 7 of the final replacement.
Consequently \(C_i\) forces an additional \(W(C_i)\) in the
binary weight. Induction gives
\[
     \delta=S_u+c,\quad 1153\le c\le1189,\qquad
     2S_u+2304\le x<2S_u+2c.
\]

Extra carries into position 7 or higher cost at least 128.
The available excess over the mandatory weight is at most 73.
Hence all digits from position 7 up through the last lower
position are fixed. Their binary weight together with the upper
digits is \(2S_u+2304\), divisible by 256. For the residual weight
\(w=x-2S_u-2304\le73\), the submask tests are therefore the same
as for a standalone string of weight \(w\). At position \(j<7\),
the high part is a multiple of \(256/2^j\), while the low part
is below \(74/2^j\). The cost \(c\) also fits below \(4^6\).

## Last 17 bits

The replay checks the forced digits by the actual submask tests.
It computes \([z^c]D_w(z)\) for \(0\le w<2c-2304\).
Only two pairs survive the coefficient test. Direct evaluation
of the remaining 17 bits of the common column leaves
\((c,w)=(1189,71)\) in all three cases. Its low digits in ascending
position are \(1,5,5,1,0,1\), then zero. The upper strings at
\(v=29,31,67,69\) in the same order of positions are
\(1,3,1\), \(3,3,1\), \(3,0,0,1\) and \(1,1,0,1\).
A second pass constructs all input bits directly from each
complete digit string and applies the forward matrices from the low
end. All six tests across the two formulas return one. Long zero runs
are skipped only upon repetition of the exact vector.

The combined low-priority replay used 1.317 internal CPU seconds,
1.66 elapsed seconds and 57,540,608 bytes peak resident memory.
Exploratory checks were additional, including a stopped
48.05 CPU-second brute scan for the original formula.
GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_coreedge.py
~~~
