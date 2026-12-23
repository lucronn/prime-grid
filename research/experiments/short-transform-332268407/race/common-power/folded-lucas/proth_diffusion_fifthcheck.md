# Ordinary machine checks and the surviving low weights after split five

For the [164-band selection](proth_diffusion_fifth.py) write
\(N=332192803,\ M=2^N,\ R=2^{166096401}\), and \(x,A\) for
the remaining weights after summing two digits. Let \(b_5\) be
the cost of all digits below place \(R/32\). Put \(T=R/1024\)
and \(A_0=129M/1024\).

After removing the zero window \(b_5<T^2\), the remaining sum can
be restricted to
\[
   \boxed{19R/32+16\le x<M/2,\qquad A<41M/64.}
\]
Within this sum, at \(x<5R/8\) one can additionally require
\[
                    0\le A-A_0\le(60x+13)/64 .
\]
The endpoints in these bounds are necessary conditions for the
retained terms. The parity inside the bounds remains open.
[Replay](proth_diffusion_fifthcheck.py)

## Direct comparisons at all three splits

Regenerate the mask and construct the
[ordinary two-digit machine](proth_diffusion_compose.md) from the
164 band pairs. Its terminal head bounds are 21, 5 and 1.
There are 430 states and the four terminal columns have weights
55, 0, 74, 8 in the order
\((\lfloor x/M\rfloor,\lfloor A/M\rfloor)=(0,0),(0,1),(1,0),(1,1)\).

For each \(j\) put \(k=2j-5,\ F=R/2^j\), so \(F^2=M/2^{k+6}\).
Read all possible upper words \(v\) of \(A=vF^2+b\) with zero
corresponding bits of \(x\), using all \(k+6\) high bits and both
terminal heads with first coordinate zero. This includes head
\((0,1)\) at \(v=128,512,2048\) respectively. Join each high
column to each of eleven low rows after the eight low bits and
the intervening zero run. The replay skips only exact vector
repetitions. The two independent tests are those of the
[previous wide machine](proth_diffusion_widecheck.md).

* At scale four and \(u=1,2,3\), enumerate the two lower digits
  and compare to direct positive odd/even square counts.
* For eight formal inputs evaluate the individual Laurent
  coefficients. The resulting probe masks 80, 128, 40, 165,
  24, 172, 240 and 83 have binary rank eight, determining each
  projected code from its eight machine answers.

All 29,601 comparisons against the [window codes](proth_diffusion_windows.md)
agreed. Each preceding table equals every fourth entry of the next.
All three endpoint codes vanish.

| Split | Codes | Nonzero | Last nonzero \(v\) | Square checks | Ones | Laurent checks | Ones |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 3 | 129 | 57 | 62 | 387 | 87 | 1,032 | 221 |
| 4 | 513 | 223 | 248 | 1,539 | 369 | 4,104 | 881 |
| 5 | 2,049 | 862 | 992 | 6,147 | 1,365 | 16,392 | 3,244 |

## Bounds on the full machine

The upper-end argument in the [wide check](proth_diffusion_widecheck.md)
applies directly. Indeed \(x\le A\le4M/3\). If \(x\ge M\), the
bottom digit satisfies \(d_0\le2x+1-2M\), so
\(A\ge2x-d_0\ge2M-1\), impossible. Head \((0,1)\) vanishes.
Three leading ones of \(A\) with arbitrary \(x\) bits leave
successively 2, 1 and 0 distinct nonzero columns. Thus
\(A<7M/8\). For \(x\ge M/2\) the same digit inequality would
give \(A\ge M-1\). With the highest \(x\) bit now zero, only
40 among the six-bit cost prefixes 40 through 63 leaves any
nonzero column. Hence \(x<M/2,\ A<41M/64\).

At \(x<wR/8\) split at \(R/8\). For each upper binary weight
\(u<w\) keep the odd upper costs \(v\) of \(D_u\). The leading
byte \(p\) of \(A\) satisfies \(2v\le p<2v+w-u\) as in the
[upper-digit calculation](proth_diffusion_jointmask.md).
For \(w=4\) the nine bytes \(0,1,2,3,4,6,8,9,10\) all give
zero columns. For \(w=5\) the possible bytes are 0 through 11
and 32. Only 32 gives a nonzero column and requires \(u=4,v=16\).
The grouping into odd upper costs remains valid under any filter
on \(b_5\) because these upper digits lie above that split.

The input \(x=A=0\) and the unique path at \(x=R,A=R^2\)
return zero. The unique path at \(x=R/2,A=M/8\) returns **one**,
so the original strict low-weight cutoff is attained. This path
has \(b_5=0\) and is included in the zero window.

## The six groups below \(5R/8\)

Take \(x<5R/8\) and \(b_5\ge T^2\). The surviving byte 32 gives
the fixed contributions \(R/2,M/8\) from place \(R/8\) and above.
Split the remaining digits at \(T\), writing
\[
 x=R/2+sT+r,\qquad A=M/8+vT^2+d,\qquad 0\le s<128 .
\]
Here \(s,v\) come from the seven positions \(T\) through \(64T\).
The remaining digits below \(T\) give \(r,d\), where
\(0\le r<(128-s)T\) and \(d\le rT/2\). The already fixed weight
\(R/2=512T\) has no effect on the subset tests in those seven
positions. At relative position \(i\) it adds \(512/2^i\) to a
local weight less than \(128/2^i\). Consequently \(D_s\) gives
the upper multiplicities at those positions.

There are two cases for the filter. If all five positions
\(T\) through \(16T\) vanish, then \(32\mid s\) and this class has
support \(1024\operatorname{supp}D_{s/32}\). Require \(d\ge T^2\).
Otherwise the five positions alone give \(b_5\ge T^2\).
This second class is obtained by XORing the first class out of
the full support of \(D_s\).

Set \(q=\lfloor2d/T^2\rfloor\). Then
\[
         qT\le r,\qquad 0\le q<128-s .
\]
The first class requires \(q\ge2\). Since \(T^2/2=M/2^{22}\)
and \(x<5R/8\), the next fourteen symbols after the byte are
the bits of \(2v+q\) with corresponding \(x\) bits zero.
The replay enumerates the nonzero columns after these bits.
Exactly six triples survive, all in the second class:
\[
 (s,v,q)=(96,2048,0),(112,2048,0),(120,2048,0),
          (124,2048,0),(125,2047,2),(126,2048,0).
\]
In particular \(x\ge(512+96)T=19R/32\). For
\(x=19R/32+z,\ 0\le z<16\), only the first triple can occur.
The lower support is \(D_z\), since the top digit weights are
multiples of \(T\). For every such \(z\) and every odd coefficient
of \(D_z\), the direct remaining low-word test returns zero.

Finally \(2v+q=4096\) in all six cases, so
\(A=A_0+d'\), \(0\le d'<T^2/2\). Since
\(A_0=258(R/32)^2\) and \(d'<T^2\), the individual
[constant-term formula](proth_diffusion_core.md) applies at
the total offset 258, including any carry from the lower digits.
Its split-five code is 255. Each of the eight terms has order
at least \(64d'-60x-13\) from the root orders, so positive
order kills the response. This proves the additional cost bound.

The low-priority replay used 2.9438 internal CPU seconds,
7.86 elapsed seconds and 56,934,400 bytes peak resident memory.
Exploratory checks were additional. GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_fifthcheck.py
~~~
