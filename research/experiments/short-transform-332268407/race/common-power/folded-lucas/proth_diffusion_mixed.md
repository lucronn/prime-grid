# Adding the costs of each upper weight before solving

For \(1+29\cdot2^{332192807}\), put \(L=166096401,\ R=2^L\),
\(M=2R^2,\ F=R/32,\ G=F^2/2=M/4096\).
Use the [raw coefficients and legal paths](proth_diffusion_shiftfree.md).
Split a path at place \(F\), with upper binary weight \(u\), upper
radix-four cost \(v\), and lower weight and cost \(y,b\). Thus
\(x=uF+y,\ A=vF^2+b\). The positive odd/even two-square parity is

\[
 J_1(29)=
 \bigoplus_{\substack{\text{legal paths}\\
    199R/64\le x\le A<89M/4\\ b\ge F^2/1024}} f_\alpha(x,A).
\]

The selected raw terms, packed as in the linked construction, are

~~~text
0x7166cfdc055ea04c2279306a00615e975564948069a1a6103190c6c0085958a087ce91e403a8ef67857eb71ea3a1d65f58ce4146d8836aaf435b6408be231bd8
~~~

The [linear solver](proth_diffusion_mixed.py) gives the cutoff \(98F\).
A [separate direct calculation](proth_diffusion_mixedcheck.md)
improves it to \(199F/2\) using digit feasibility. The remaining
sum includes exponentially large indices. Its evaluation cost and
the value of the parity are open.

## Remove the fifth window first

Start with the same 512 raw variables, height cap 64, eight offsets
and 383 witnesses. The full order estimate gives \(x\le A<89M/4\)
before any restrictions. A path above the split with fixed \(u\)
affects lower digit legality only through \(u\). Its possible costs
have parity polynomial \(D_u(z)\). Costs exceed or equal their weights.

In \(b<F^2/1024\), the raw construction gives a word of eight
constant-term selectors per \(v\le2048\). Higher \(v\) vanish by
order. For \(u>0\), sum the lower digits as in the
[constant-term formula](proth_diffusion_core.md), with offsets
\(a=1,3,\ldots,15\) and \(c=u-2d>0,\ d\subseteq u\). After the
sum over \(u,v\), each resulting parity concerns
\(a^2+ac\,2^{L+1}\). There are 126 remaining linear forms after
[square normalization](proth_diffusion_squares.md) and the fixed
arithmetic certificates. Setting them to zero raises the rank
from 83 to 208. In the selected formula 3,925 labels occur oddly.
The 766 normalized labels all have certificates.

At \(u=0\) the selector word is hexadecimal fc. The completely
empty term contributes one from the 19 selected heights \(h=2j^2\).
For the other terms the order is at least \(64b-60x-13\), with
\(x=y\le b\). A contribution requires \(b=x\le3\), hence only a
units digit. The allowed weights 0, 1 and 3 yield the three
constant-term words 44, 80 and 00 in hexadecimal. The first
excludes the completely empty pair. Their XOR c4 has odd overlap
with fc. This cancels the empty contribution. The fifth window
therefore contributes zero in full.

## Grouping the complementary range

Fix \(u\) and one complete lower path with \(b\ge F^2/1024\).
Set \(i=\lfloor b/G\rfloor\). Since the largest lower place is
\(F/2\), \(b\le yF/2\), so \(u+i\le x/F\). For \(x<100F\),
all scales \(G'\ge G/512\) below satisfy \(4x<G'\).

For \(i>0\), use scale \(G'=G\), prefix \(p=2v+i\) and residual
\(b-iG\). Take the two removed digits below this scale and form
the [prefix state](proth_diffusion_recode.md). The tests and the
entering state are independent of \(v\), since \(x\) is fixed
and the upper cost changes by multiples of \(G\). In particular
\(0\le q,k\le2,\ \epsilon\in\{0,1\}\) and \(0\le D\le81\).
The completely empty exception was already removed. The remaining
response uses twelve backward steps from \(D+64p\).
For \(p>4096\), the initial order is at least
\(64p-35>4096\cdot64\), so the response vanishes.

The first six steps are zero steps on the unshifted state, leaving
a shift \(p\). The images of the \(18\cdot82=1476\) initial rows
span 23 rows in the 342-state box. For each such row, sum its
six-step response at shift \(2v+i\) over the support of \(D_u\)
and impose one homogeneous equation. This allows different upper
costs to cancel for the same lower path. Every omitted cost has
zero response by the initial order bound. The sum uses all upper
paths, including any terms already zero by the full order estimate.

For \(i=0\), take the unique \(n=1,\ldots,9\) with
\(G'=G/2^n\le b<2G'\). The prefix at this scale is
\(p'=2^n(2v)+1\). The first six steps again have zero input,
then one step reads a one and \(n-1\) steps read zeros. The
remaining shift is \(2v\) for the last six steps. The joint row
span over all nine positions has dimension 15. The initial order
bound with \(12+n\) steps again eliminates \(v>2048\).

## Limits of the linear system

The combined homogeneous rank through \(u+i=97\) is 511.
The target remains free, so setting it to one gives the unique
230-term solution. Including \(u+i=98\) raises the rank to 512.
This is an obstruction for the full set of formal rows at that
layer. Actual digit paths can reach fewer rows, as confirmed by
the independent calculation. Earlier window constraints at splits
three and four play no part in this system.

The low-priority single-thread M4 replay used 1.2728 internal CPU
seconds, 1.55 elapsed seconds and 67,715,072 bytes peak resident
memory. Exploration and additional checks cost extra. GPU and
Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_mixed.py
~~~

