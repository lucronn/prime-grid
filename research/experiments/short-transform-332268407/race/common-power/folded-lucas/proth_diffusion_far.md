# Eliminating one whole digit for gaps 12 through 16

For multiplier 29, fixing the child \(C=x_1,\ W=A_1\) lets us
sum **every** first digit \(d_0\) by reading \(m-4\) pairs of
bits. The fixed transition table has 3,497 states. Each contains
at most four signed carry tuples. For the projection retaining
\(e>13\), the binary rank of the response on unrestricted input
words is exactly 100. The number of relevant children at the
prize exponent remains unknown. [Replay](proth_diffusion_far.py)

## Which inputs can matter?

Use [the first-row conditions](proth_diffusion_bands.md) for odd
\(m\ge9,\ M=2^{m-4}\). Write \(Y,Z\) for the disjoint low parts of
\(x-4A-\sigma,3x-4A-\sigma\) and \(-d,-e\) for their high parts.
Here \(\sigma=\operatorname{lowbit}(x)<M\) must be a power of four.
The gap \(d-e\) lies within one of \(2x/M\), strictly.
The [prefix bounds](proth_diffusion_prefix.md) put gaps 12–16
at \(6M<x<8M\) for \(d\le29\).
In the \(T_{29}\) projection, 19 formal pairs pass the high test
\((29-d)\,\&\,(29-e)=0\) in these gaps.

For \(x=6M+q\), set \(v=2x+1-8M-d_0\), \(L=q+1-v\) and
\(B=W-C\). Then
\[
 C=M-L/2,\quad A=8M-1+v+4B,\qquad
 16B\le3M+q+3-4v=3M+L+2-3v.                         \tag{1}
\]
For \(L\le0\), we would have \(M\le C<2M\) and
\(d_1\le2C+1-2M=1-L\). Thus \(B\ge C-d_1\ge M+L/2-1\),
so \(13M+7L+3v\le18\). This contradicts \(L\ge1-v\)
and \(4v<5M+3\). In particular \(C<M\).
Also \(16W\le11M+8C<19M\) by \(4A-x=3x-8C+16W\).

For \(0<L\le M\), the subset test gives \(d_1\le M-L+1\)
and \(B\ge L/2-1\). Thus
\[
                 7L+3v\le3M+18,\qquad 7q-4v\le3M+11.          \tag{2}
\]
Since \(L\) is even, \(L\le M/2\).
Conversely \(q\ge M\) requires \(L>M\). Indeed if \(q=M+r\)
and \(L\le M/2\), then \(v\ge M/2+r+1\). For \(r<M/2\)
this contradicts \(v\subseteq6M+2r+1\) and \(v<2M\).
For \(r\ge M/2\) we have \(v\ge M\) and
\(4L\ge3q-3M+1\) from (1), contradicting (2).

For \(0<q<M\), \(A\ge8M+q-2\) by the prefix bounds.
This excludes all \(d\le25\) and excludes \((26,13)\)
because gap 13 requires \(q>0\) and \(d\le26\) forces
\(3q+\sigma\le8\). Here \(q=2\) fails the power-of-four rule.
At \(q=1\), \(v=0\) and \(B=0\) are necessary, giving
\(Y=4,Z=6\) which overlap. For \(x=7M+r,\ 0<r<M/2\)
we get \(A\ge8M+r-2\) and the identical argument excludes
\(d\le25\). Larger \(x\) requires a gap of at least 15, where
the only formal pair with \(d\le25\) is \((25,10)\).
These bounds eliminate the nine pairs
\[
 (20,7),(21,7),(21,8),(21,9),(24,11),(25,11),(25,12),
 (25,13),(26,13).
\]
The other ten all occur in the replay. The original \(5,21,29\)
projection has the same ten here. Retaining \(e>13\) leaves
\((28,15),(29,14),(29,15),(29,16),(29,17)\).

## One common cancellation

At \(13M/2\le x<7M\), write \(s=7M-x,\ h=M-v\).
As \(v<q<M\), the first-digit mask gives \(v\le M-2s+1\).
By (2), \(2s-1\le h\le(7s+11)/4\), forcing \(s\le15\).
Hence \(h\le29,\ 16B\le4h-s+3\), and \(B\ge2x_2\) implies
\(x_2\le3\). Check those offsets with all paths from \(x_2\).
The test is uniform in \(M\). The first two digits are
\(5M+h-2s+1\) and \(M-(h+1-s)/2-2x_2\), with subset tests
determined by the displayed prefixes and the low five bits.
The signed first residue \(4+4h-16B-s-\sigma\) must be
nonnegative and is at most \(15-s\) by \(B\ge L/2-1\).
The second differs by \(-2s\) modulo \(M\), so any overlap
occurs within the low five bits.

The unique path has digits \((5M+3,M-5,1)\),
\((x,A)=(7M-3,9M-1)\), and pair \((29,16)\).
Reducing \(d_0\) by \(M/2\) gives
\((x,A)=(13M/2-3,17M/2-1)\) with pair \((28,15)\).
These paths cancel even after removing \(e\le13\).

## Two further bijections for the original projection

These use partners with \(e\le13\). Apply them only to the
original projection, as an alternative to the preceding cancellation.

* From every \((28,15)\) or \((29,16)\) path, add \(2M\) to
  \(d_0\) and subtract \(M/2\) from \(d_1\). This preserves \(A\)
  and increases \(x\) by \(M\). Here \(q<M,\ 0<L\le M/2\).
  By (1), \(d_1\ge C-B\ge M-L/2-(3M+L+2)/16>M/2\).
  The first digit gains the available \(2M\) bit, and the
  second loses \(M/2\), available since \(2C+1\ge3M/2\).
  The image consists exactly of the \((27,12),(28,13)\) paths
  with \(C\ge M/4\). Indeed there \(M/4\le C<M/2\),
  \(v<x-7M<M\), so the inverse bit changes are legal.
  The low residues stay fixed.
* From \((29,15)\) with \(C\ge3M/8,\ Z\ge M/2\), add \(M\)
  to \(d_0\) and subtract \(M/4\) from \(d_1\).
  Now \(7M<x<15M/2\) by the unique-path check and the gap.
  If \(d_1<M/4\), then \(d_1\le2C+1-3M/4\), forcing
  \(x_2=(C-d_1)/2\ge M/8\). For \(P\) the largest power
  of two at most \(x_2\), the next subset test implies
  \(A_2\ge2P-1\) and \(B=2(2A_2-x_2)\ge4P-2\),
  contradicting (1). Thus \(d_1\ge M/4\). The same bit changes
  at half the scale preserve both subset tests. The residues
  exchange their leading bits, giving precisely \((29,13)\)
  with \(M/8\le C<M/4,\ Y\ge M/2\). Conversely the last
  conditions give \(x>15M/2,\ v<x-15M/2\), so the inverse
  changes restore the original masks.

## The finite calculation

For each fixed child, read the low bits of \(C,W\) together,
least significant first. Sum over the bit of \(d_0\), allowed
when the previous bit of \(x\) was set, with a one initially.
Track signed carries of
\[
 d_0+2C,\qquad 2C-16W-3d_0-\sigma,\qquad 6C-16W-d_0-\sigma.
\]
The first one in \(x\) supplies the single bit of \(\sigma\);
reject odd positions and simultaneous ones in the last two
expressions. Divide the signed carries by two rounding down.
Equal tuples, including the previous bit of \(x\) and whether its
first one has appeared, cancel in pairs. After \(m-4\) columns
the high part of \(x\) is 6 or 7, which determines the remaining
high part of \(d_0\) in either case. Check that subset test and
add the one remaining bit of \(W\) to the last two carries.

Closing the four possible input transitions gives 3,497 reachable
states including position parity. The counts at widths zero
through four are \(2,377,1498,1084,536\). For the revised mask
start with the two terminal output columns indexed by the final
cost bit, returning zero on even input lengths. Close their binary
span under precomposition by each of the four transitions. Gaussian
elimination gives dimension 100. Every state is reachable, so this
is the exact rank for arbitrary prefix and suffix words under this
terminal convention. Admissible children satisfy additional conditions.

## Replay

The code compares direct radix rows with rows split at the first
digit, then checks every pair for every child against the automaton.
The two bijection counts are matched pairs before merging different
first digits. The final two columns count child inputs tested and
those giving one on the revised projection.

| \(m\) | Direct | Split | Full shift | Half shift | Revised split | Children | Active |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 9 | 32 | 32 | 10 | 0 | 18 | 41 | 8 |
| 11 | 147 | 191 | 24 | 0 | 97 | 412 | 49 |
| 13 | 1,404 | 3,232 | 328 | 238 | 1,490 | 5,585 | 500 |

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_far.py
~~~

The low-priority, one-thread replay used 0.5087 internal CPU
seconds, 0.73 elapsed seconds and 42,352,640 bytes peak resident
memory. GPU and Colab use was zero.
