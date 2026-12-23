# Legal paths realizing both rank minors

For the [fixed 230-term table](proth_diffusion_mixedrank.md) choose
\[
 \begin{gathered}
 L=166096401,\quad R=2^L,\quad M=2R^2,\quad
 r=40000000,\quad H=2^r,\quad F=R/(8H)=2^f,\quad G=F^2/2,\\
 a=4999995,\qquad s=4a=19999980,\qquad W=2^s.
 \end{gathered}
\]
The split is \(j=r+3=40000003\). Use \(X\) for the complete
binary weight after summing the two removed digits and \(x\)
for the local index in the embedding.

For every \(0\le x<W,\ 0\le V<W^2\) with
\(\operatorname{popcount}(V)\le s\), put
\[
 u=28H-3W+x,\qquad \ell=W^2-V,\qquad i=2\ell .
\]
There exists a legal string below \(F\) at incoming binary weight
\(u\), with lower radix-four cost \(b\), such that
\[
 \boxed{X<30HF,\qquad b=\ell F^2+\delta,\qquad
     0\le16\delta<X,\qquad Z(X,\delta)=1 .}
\]
Here \(Z\) is the parity of all admissible pairs of removed digits
giving the unshifted [zero-key state](proth_diffusion_lowzero.md)
\((q,k,\epsilon,D)=(0,0,0,0)\) at scale \(G\).
In particular \(12X<G\), \(i=\lfloor b/G\rfloor\), and this
coordinate survives the XOR over both removed digits for the
chosen remaining string. [Replay](proth_diffusion_realized.py)

## Consequence for the grouped response

On these inputs the zero-key coordinate of the grouped upper
response is \([z^V]D_x(z)\). Every cell of the triangular minor
\(V=B(z')\), \(0\le z'<W\), satisfies the popcount restriction.
So do the two minors in the [monotone scan proof](proth_diffusion_mixedrank.md).
For the first, \(V=4^{2a}B(z')\) with \(z'<2^a\). For the second,
\(V=4^{3a}+2^{3a+1}w\) with \(w<2^{a-2}\).
Thus even if all other inputs are left unspecified, the separated
rank of this coordinate is at least \(2^{19999980}\) and a fixed
monotone binary linear scan of \(u,i\) needs width at least
\(2^{4999992}\).

The original [fifth-window filter](proth_diffusion_mixed.md)
is compatible with this statement. Its weight cutoff holds since
\(uF>199R/64\). The filter on \(b_5\) depends only on digits
below \(FH=R/8\), so grouping the terminal coefficients at
\(FH\) still cancels all but the possible terminal \((25,1)\).
For that terminal the forced run of threes includes the position
\(FH/8=R/64\). This gives \(b_5\ge3R^2/4096>M/2^{21}\).
Even the cells whose grouped output is zero can be completed
to legal paths. The ordinary binary digits of \(u\) give such
a completion, since the bits of \(u\) at \(H/2,H/4,H/8\) are
all one. All upper strings have cost at most \(B(u)\le u^2\)
in units of \(F^2\), so the total stays below \(89M/4\).

The lower string can depend on the pair \((u,i)\). These results
concern evaluating that one coordinate on realizable inputs.
Other strings and other coordinates can still cancel in the
final parity. The width bound applies to a scan of \(u,i\);
an algorithm using extra information from the lower string can
differ.

## Achieving the exact upper part of the lower cost

List the set bits \(e_j\) of \(\ell\) in descending order, indexed
by consecutive \(j\) starting at 3. At place \(F/2^j\) assign
the single-bit digit \(2^{2j+e_j}\). Their cost is \(\ell F^2\).
The normalized weight after these digits is
\[
                  N=u+\sum_j2^{j+e_j}.
\]
To check the submask test at index \(j\), one needs bit
\(j+e_j-1\) of \(u+\sum_{h\le j}2^{h+e_h}\). The exponents
\(j+e_j\) are nonincreasing, so this bit is unchanged from \(u\).
Its position lies between \(s+2\) and \(2s+2\).
Indeed for \(V>0\) its minimum is
\[
  1+\operatorname{popcount}(\ell)+\nu_2(\ell)
       =2s+2-\operatorname{popcount}(V).
\]
At \(V=0\) there is just the bit \(2s+2\). These positions in
\(u=28H-(3W-x)\) are all ones since \(3W-x<4W\) and \(2s+2<r\).
The digits therefore pass. Their contribution to \(N\) is at
most \(8(2s+1)W^2<H\), so \(27H<N<29H\).
The bottom assigned position is at least \(2^{f-2s-3}\).

## A correction block fitting every incoming weight

Below these assigned positions add a string of cost \(Q_0/16\)
where \(Q_0=NF\), and call its binary weight \(Q_1\).
Then add cost \(Q_1/16\) and call its weight \(Q_2\).
Continue for 23 blocks.

For any input \(Q\) used this way put \(n=\nu_2(Q)\) and
\(p=\lfloor n/2\rfloor-2\). Read the radix-four digits of
\(Q/16\) down through place \(2^p\), high first. Initialize a
carry \(c=0\). At ordinary digit \(b\), replace \(4c+b\) by
a legal digit and a carry to the next lower position, as below.
Each entry gives the digit and new carry.

| Incoming \(c\) | \(b=0\) | \(b=1\) | \(b=2\) | \(b=3\) |
|---:|---|---|---|---|
| 0 | 0, 0 | 1, 0 | 1, 1 | 3, 0 |
| 1 | 4, 0 | 5, 0 | 5, 1 | 5, 2 |
| 2 | 8, 0 | 9, 0 | 9, 1 | 9, 2 |

Carry one implies the previous weight is odd, and carry two
implies that it is three modulo four. These invariants ensure
legality of every digit by checking the previous weight modulo
four. A remaining carry at the bottom gives one extra digit
\(4c\) at place \(2^{p-1}\). The cost is preserved because
the new digit plus the outgoing carry equals \(4c+b\).

The ordinary digit at place \(2^p\) is nonzero and its
replacement is odd. The optional extra digit adds an even
multiple of \(2^p\) to the weight. Thus the resulting \(Q'\)
has valuation \(p\). If \(2^d\) is the largest occupied place,
then \(4^d\le Q/16\). All digits are at most nine so
\(Q'<18\cdot2^d<8\sqrt Q\).

Writing \(n_k=\nu_2(Q_k)\), it follows that
\[
 n_k=\left\lfloor\frac{n_0+4}{2^k}\right\rfloor-4,\qquad
 \log_2 Q_k<6+\frac{L+2}{2^k},\qquad f\le n_0\le L+1 .
\]
The first block fits strictly below the initial digits because
\((L-2)/2<f-2s-3\). For \(0\le k\le22\) the displayed upper
bound on \(\log_2 Q_k\) is below \(2n_k\) even with \(n_0=f\).
The block of cost \(Q_k/16\) therefore starts strictly below
the previous block's lowest possible position \(2^{n_k-1}\).
At the end
\[
           n_{22}\ge26,\quad 11\le n_{23}\le15,\quad Q_{23}<2^{26}.
\]

## Finishing at a small input

Write \(Q_{23}=q2^n\) with \(q\) odd. Below place \(2^{n-1}\)
choose a legal tail of odd binary weight \(y\) and cost \(d\).
Then
\[
 X=\sum_{k=0}^{23}Q_k+y,\qquad
 \delta=\sum_{k=0}^{22}Q_k/16+d,\qquad
 X-16\delta=E-16d,\quad E=Q_{23}+y .
\]
The added 23 weights are each less than \(2^{6+(L+2)/2}\)
and \(y<2^{n+1}\), so \(X<30HF\).

Since \(X,E\) are odd the [exact zero-key formula](proth_diffusion_lowzero.md)
uses the same factor \(B_0(t)+t\) at each. The powers of
\(A_5^{-2X}\) and \(A_5^{-2E}\) agree below degree \(2^{27}\)
because \(2^{26}\mid X-E\) and \(A_5\) is a unit in characteristic
two. The target degree \(E-16d\) is less than \(2^{27}\).
Consequently \(Z(X,\delta)=Z(E,d)\), and a one forces
\(X-16\delta\ge3\).

For each \(n\) the replay tries all odd \(y<48\) and costs
\(d<2^n\) of odd multiplicity in \(D_y\). It retains a basis
of rows after the \(n\) low bits. An odd pairing with the
column for \(q\) selects an actual path. For remaining cases,
place digit 1 or \(2^{n-j+1}-1\) at \(2^j\) for some
\(1\le j\le n-2\), and a short ordinary string of weight
less than \(2^j\) below it. The digit of consecutive ones is
legal because the assigned weight above it is divisible by
\(2^n\). The added short string passes its own submask tests
independently. The six short candidates in the replay are checked
by explicit digit reconstruction.

| \(n\) | Odd \(q\) tested | Needed the larger tail family |
|---:|---:|---:|
| 11 | 16,384 | 366 |
| 12 | 8,192 | 207 |
| 13 | 4,096 | 83 |
| 14 | 2,048 | 44 |
| 15 | 1,024 | 16 |

All 31,744 cases admit a legal tail with \(Z(E,d)=1\).
As a separate end-to-end control, use \(L=2368,\ r=64,\ W=4\)
and seven correction blocks. For every one of the 44 input pairs
in the stated popcount range, the replay constructs every digit,
checks the full submask conditions and evaluates the zero-key
machine on the original \(X,\delta\) without the short reduction.
All return one.

The low-priority replay used 1.2541 internal CPU seconds,
2.12 elapsed seconds and 58,621,952 bytes peak resident memory.
Exploratory checks were additional. GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_realized.py
~~~
