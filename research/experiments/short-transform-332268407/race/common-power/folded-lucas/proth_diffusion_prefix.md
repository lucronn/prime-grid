# The first two digits determine a boundary for every gap

For the original projection at multiplier 29, the first two digits
settle **34 out of 97** relevant pairs. Exactly three of those
pairs contribute one. All 63 remaining pairs occur already at
\(m=13\). This is a statement about the support of one formula.
Each unknown still requires the parity of a sum.
[Replay](proth_diffusion_prefix.py)

The boundary applies to every height below \(3M\). At the full
archive height \(201326591\), before choosing the output mask,
it certifies 5,254,199,431,047,501 zero pairs and 351 singleton
pairs. It leaves 8,256,599,518,172,499 formal pairs open. The
count takes a sum over powers of two. It gives no timing estimate
for evaluating the remaining sums.

## Setup

Use the [unrestricted upper paths and low residues](proth_diffusion_bands.md).
Thus \(M=2^{m-4}\ge32\), the digit weights are \(x=\sum 2^j d_j\)
and \(A=\sum4^j d_j\), and the first digit satisfies
\(d_0\subseteq 2x+1\) with binary set-bit containment.
For a contributing nonempty path,
\[
 \sigma=\operatorname{lowbit}(x)=4^a<M,\qquad
 Y=dM+x-4A-\sigma,\qquad Z=eM+3x-4A-\sigma .
\]
The two residues are in \([0,M)\) and disjoint in binary. Write
\(g=d-e\), so \(|g-2x/M|<1\). Consider \(g\ge2\), requiring
\(x>M/2\). Choose the power of two \(c\) with \(cM/2\le x<cM\).
The digit excludes bit \(cM\) because \(d_0\le x\). Therefore
\[
 v=2x+1-cM-d_0\ge0,\qquad
 A=cM-1+v+4B,\qquad B=A_1-x_1\ge0 ,
\]
where \(x_1=(x-d_0)/2\) and \(A_1\) is the remaining
radix-four weight starting at digit one. The integer \(B\) is even.

## The last half-block

For \(x=cM-t,\ 1\le t\le M/2\), the possible gaps are
\(2c-1,2c\). Then \(4A-x+\sigma\ge3cM+t+\sigma-4\),
so \(d\ge3c\). Equality requires \(v=B=0\) and
\(t+\sigma\le4\). The even possibility \(t=2\) fails the power
of four condition. The following two paths pass both low tests.

| \(t\) | \(d_0,d_1\) | \(d,e\) | \(Y,Z\) |
|---:|---|---|---|
| 1 | \(cM-1,0\) | \(3c,c\) | \(2,0\) |
| 3 | \(cM-5,1\) | \(3c,c+1\) | \(0,M-6\) |

Only the first row is used when \(c=1\), since the second
then has gap one and can receive contributions from smaller \(x\).

## All preceding half-blocks

Choose a power of two \(1\le r\le c/2\). Write
\(x=(c-r)M+s,\ 0<s<rM/2\). These ranges and the last half-block
cover the allowed \(x\) since multiples of \(M\) are excluded.
Here \(2c-2r\le g\le2c-r\). The stronger bound is
\[
                        A\ge cM+s-2 .                          \tag{1}
\]
Indeed if \(v\ge s\) the bound follows immediately. Otherwise
\(l=(s+1-v)/2\) is an integer from 1 to \(rM/4\).
Now \(x_1=rM/2-l\), so \(d_1\) excludes bit \(rM/2\)
and \(B\ge x_1-d_1\ge l-1\). Substituting gives (1).

As a consequence
\[
 dM\ge(3c+r)M+3s+\sigma-8,\qquad
 eM\ge(c+3r)M+s+\sigma-8.
\]
In particular \(e\ge c+3r\). Equality requires \(s\le7\)
and \(4v+16B+\sigma\le3s+4\). Thus \(B=0\) and \(v<s\),
where \(v=s\) would violate parity. The remaining digit
\(d_1=x_1\) must consist entirely of ones by its subset test.
This gives \(x_1=rM/2-1,\ v=s-1\). The low parts of the first
digit and its allowed mask are \(s+2\) and \(2s+1\).
The signed low residues before reduction are \(8-3s-\sigma\)
and \(8-s-\sigma\). Since the latter is between zero and six,
disjointness depends only on the lowest bits. Checking the seven
offsets leaves exactly
\[
 s=7,\quad (d_0,d_1)=((c-2r)M+9,rM/2-1),\quad
 (d,e)=(3c+r+1,c+3r),\quad (Y,Z)=(M-14,0).
\]
Also \(d\le3c+r\) would require \(3s+\sigma\le8\), allowing
only \(s=1\) after excluding valuation one. Then \(v=B=0\)
by the bound on \(d\) and the parity of \(v\), giving overlapping
residues \(4,6\). Hence \(d>3c+r\).

## Counting and checks

The function `classify` takes the union over the possible ranges.
A pair is open if any range leaves it open. For the fast count,
the last half-block has open pairs at \(d>3c\) in both gaps
at least two. The remaining gaps can be written
\(g=2c-2r+k,\ 0\le k<r\), omitting \(k=0\) at \(2r=c\)
because that gap belongs to the preceding terminal range.
The smallest applicable \(r\) gives the weakest lower bound on
\(e\), so open pairs begin at \(d=3c+r+k+1\). There is a
singleton at \(k=1,\ d=3c+r+1\) for \(r\ge2\).
Summing the lengths of the open intervals uses arithmetic
progressions. Gaps zero and one are left open in this count.

At height 29, 87 of the 309 formal pairs are zero, ten are
singletons, and 212 are open. Among the 97 selected by the
original XOR at 5, 21 and 29 the three singletons are
\((3,1),(12,5),(29,20)\). Their joint parity is one.
The earlier gap-nine calculation already included the last of
these. The seven new zero pairs at gaps two through eight are
\((5,2),(8,3),(9,4),(10,5),(9,3),(11,5),(11,4)\).

| \(m\) | Height checked | Zero | Singleton | Open | Occupied among the 63 | Raw bit at 29 |
|---:|---:|---:|---:|---:|---:|---:|
| 9 | 90 | 969 | 15 | 1,806 | 42 | 0 |
| 11 | 65 | 477 | 15 | 981 | 61 | 1 |
| 13 | 29 | 87 | 10 | 212 | 63 | 0 |

All classified counts agreed with the radix-four polynomial
recursion. At \(m=9\) a separate submask enumeration checked
48,656 paths before cancellation, including actual multiplicities
in every classified pair. Direct positive square counts confirmed
the final bits. The low-priority Apple M4 replay took 1.0351
internal CPU seconds, 1.21 elapsed seconds and 39,944,192 bytes
peak resident memory. GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_prefix.py
~~~
