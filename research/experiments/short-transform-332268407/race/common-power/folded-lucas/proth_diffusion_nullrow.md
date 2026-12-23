# Every nonempty raw mask retains a full coefficient array

Changing the 512 raw coefficients can cancel the row used for the
[230-term rank bound](proth_diffusion_mixedrank.md). For every nonzero
choice, at least one of eight formal input rows contains a complete
array of the upper path coefficients. Here are bounds on the binary
rank separating \(u,i\), and on the width of any one-pass linear
scan with a fixed interleaving respecting each input's bit order.
The entries are the exponents of two in the lower bounds.

| Depth \(r\) | Domain with \(i>0,\ H=2^r\) | Separated rank | Scan width |
|---:|---|---:|---:|
| 83,048,194 | \(u+i<103H/2\) | 41,524,096 | 10,381,021 |
| 55,365,460 | \(u+i<257H^2\) | 55,365,460 | 13,841,362 |

These statements concern the *formal* intermediate response. Legal
lower paths may reach only a subset of the inputs. The complexity
of summing over those paths directly, or evaluating the final
parity by another algorithm, remains open.
[Replay](proth_diffusion_nullrow.py)

## Recovering a scalar row

Write \(T=\Delta(z)\) and use the [raw roots and
heights](proth_diffusion_shiftfree.md). At each height
\(h=1,\ldots,64\) the eight bits \(\alpha_{a,h}\) are ordered
by \(a=1,3,\ldots,15\), least significant first. Let
\(\beta_j(h)\) be their binary dot product with the indicated byte.

| \(j\) | \((q,k,\epsilon,D_0)\) | Byte (hex) |
|---:|---|---|
| 1 | (0,0,0,0) | ff |
| 2 | (0,0,1,1) | 99 |
| 3 | (0,1,1,3) | c3 |
| 4 | (0,1,0,3) | 81 |
| 5 | (1,2,0,14) | 0f |
| 6 | (1,2,1,15) | 09 |
| 7 | (1,1,1,14) | 03 |
| 8 | (1,1,0,14) | 01 |

If every earlier byte has dot product zero at this height, then in
the Laurent series field
\[
 \bigoplus_a \alpha_{a,h}T^{D_0}
 A_{3,a}^{-\epsilon} A_{4,a}^{-k} A_{5,a}^{-2q}=\beta_j(h).
\]
Indeed the root equation \(A_j^2+A_{j-1}A_j=T^{2^{j-2}-1}\)
gives a conjugate sum \(A_{j-1}\) and product \(T^{2^{j-2}-1}\).
At levels 5, 4 and 3 the respective conjugate pairs are
\(a,16-a\), \(a,8-a\) and \(1,3\), identifying signed residues
at each level. Thus
\[
 T^{14}\operatorname{Tr}_5(A_5^{-2})=A_4^2,\qquad
 T^3\operatorname{Tr}_4(A_4^{-1})=\operatorname{Tr}_4(A_4)=A_3,
 \qquad T\operatorname{Tr}_3(A_3^{-1})=\operatorname{Tr}_3(A_3)=1 .
\]

Suppress \(h\) and put \(b_a=\alpha_a+\alpha_{16-a}\) for
\(a<8\), \(c_1=b_1+b_7,\ c_3=b_3+b_5\).
The first four tests give \(c_1+c_3,c_1,b_1+b_3,b_1\).
A vanishing test makes the next conjugate weights equal.
After four zeros all \(b_a=0\). Taking the level-five trace leaves
the lower-half weights \(\alpha_1,\alpha_3,\alpha_5,\alpha_7\)
and a factor \(A_4^2\). The next tests give their sum,
\(\alpha_1+\alpha_7,\alpha_1+\alpha_3,\alpha_1\).
All eight zeros force the entire column to vanish.

Choose the first \(j\) with a nonzero vector \(\beta_j\) over the
heights. Define
\[
 g_t=\bigoplus_{h=1}^{64}\beta_j(h)[z^h]T^t,\qquad 1\le t\le64 .
\]
This vector is nonzero by unit triangularity. For the formal row
at shift \(D_0+64(2v+i)\), the height calculation after \(8+2r\)
steps extracts \([z^{256H^2h}]T^{64(2v+i)}\) with weight
\(\beta_j(h)\). Every exponent in \(T^n\) for \(n>0\) has the
two-adic valuation of \(n\). It follows that \(2v+i=4tH^2\)
is necessary. For \(i=2\ell>0\), grouping upper costs \(v\)
therefore gives exactly
\[
 P_r(u,\ell)=\bigoplus_{t=1}^{64}g_t [z^{2tH^2-\ell}]D_u(z),
\]
where \(D_u\) counts legal strings at weight \(u\) by radix-four cost,
modulo two.

## Embedding from a least-weight entry

At any depth \(s\) with a nonzero entry, choose \((a,b)\) minimizing
\(a+2b\) with \(P_s(a,b)=1,\ b\ge1\), taking largest \(b\) in a tie.
For \(W=2^m,\ 0\le x<W,\ 0\le V<W^2\),
\[
 \boxed{P_{s+m}(aW+x,\ bW^2-V)=[z^V]D_x(z).}
\]

Split at place \(W\). Any possible lower string has weight \(x+jW\)
and cost \(V+\delta W^2\) for integers \(j,\delta\ge0\). With
those digits fixed, legality below \(W\) sees only the upper weight
\(a-j\), so the upper sum is \(P_s(a-j,b+\delta)\).
The highest lower place is \(W/2\), giving
\[
 2(V+\delta W^2)\le W(x+jW)<(j+1)W^2 .
\]
Thus \(2\delta\le j\). Strict inequality contradicts minimality
for any surviving upper sum. Equality with \(\delta>0\) contradicts
the tie rule. For \(j=\delta=0\), each lower digit at place \(f\)
is less than \(W/f\), so adding the upper weight changes no relevant
bit in its submask test. The remaining strings give precisely \(D_x\).

In the broad domain take \(s=0,\ W=H\). Some \(P_0(0,2t)=g_t=1\),
so \(a+2b\le256\). The embedded array lies in \(u+i<257H^2\).

## Keeping the array inside a linear weight cutoff

The following finite calculation gives a uniform small anchor at every
\(s\ge6\). At depth two, form \(P_2(u,b)\) symbolically in the 64
variables \(g_t\) for \(w=u+2b<192\). Both digit recurrences check
all these linear forms, using the coefficients at \(32t-b\).
Sweep even thresholds \(B=2,4,\ldots,192\). Retain entries with
\(w<B\), indexed by the deficiency \(d=B-w\) and \(b\).
Reduce each form fully modulo all equations from earlier stationary
tables. This restriction concerns vectors \(g\) annihilating the
earlier tables.

At current threshold \(C\), initially \(B\), append a new lowest
digit \(4b-\ell\). The new weight is \(2w+\ell\), so no discarded
parent can enter the doubled threshold. Each surviving parent
\((d,b)\) contributes its form by XOR to \((2d-\ell,\ell)\) when
\[
 1\le\ell\le\min(2d-1,4b),\qquad
 4b-\ell\subseteq 4(C-d)-2\ell+1 .
\]
Here \(\subseteq\) is binary submask inclusion. Replace \(C\) by
\(2C\). An empty table stays empty. If a nonempty table maps to
itself and \(\operatorname{lowbit}(C)\ge\max b\) before the
step, all later steps have the same tests. Every tested digit is
below \(4\max b\), and the term \(4C\) changes only higher bits.

For each stationary table, process keys in decreasing lexicographic
order \((d,b)\). A form can produce the first one exactly when
independent of all preceding forms in this order. Record those
keys, and add the table's equations to the constraints for the next
threshold. The replay gives 41 nonempty stationary tables of
combined rank 64. Nonempty stationary tables settle in at most
three doublings. Some transient tables take four doublings to
vanish. The largest table has 109 entries, with \(d\le23,\ b\le44\)
throughout. All 64 possible first-one keys satisfy
\[
 d=b\le23,\qquad \max(B+2b,B,d,b)=(206,192,7,7)
\]
in lexicographic order, using the original threshold \(B\).

Consequently any nonzero \(g\) hits a stationary table, annihilating
all previous ones. Since smaller weights and all ties occur inside
that same threshold, for all \(s\ge6\) the chosen anchor satisfies
\(a+2b=B2^{s-2}-b\). Take \(r=s+m=83{,}048{,}194\),
\(m=41{,}524{,}096\), so \(W^2=H/4\). Every embedded entry has
\[
 u+i=aW+x+2bW^2-2V<(B+2b)H/4\le103H/2 .
\]

## Ranks and target scales

The [triangular and merged minors](proth_diffusion_mixedrank.md)
use \(u=aW+x,\ i=2bW^2-2V\). The offset in \(u\) is a multiple
of \(W\), and the offset in \(i\) is a multiple of \(2W^2\).
These alignments preserve both minors. In particular, for
\(W=2^{4k}\), after \(3k\) low bits of \(u\), reading at most
\(4k\) bits of \(i\) leaves the triangular minor of order \(2^k\).
Reading more leaves the merged minor of rank at least \(2^{k-3}\).
Reversing and transposing gives the same bound for a high-to-low
scan. Separating the two inputs gives rank at least \(W\) by
the strictly increasing maximum cost of the binary expansion of \(x\).
The argument after embedding uses only \(W\) and the two alignments.

For \(R=2^{166096401}, F=R/(8H), G=F^2/2\), we have
\(G/R=2^{166096394-2r}\). At the low-weight split \(G=64R\)
and \(x_{\rm total}<103HF/2=103R/16\) ensures \(4x_{\rm total}<G\).
At the broad split \(G=2^{14}HR\), so \(x_{\rm total}<257H^2F\)
also ensures \(4x_{\rm total}<G\). In either case \(u+i\le
x_{\rm total}/F\) for legal lower paths. The formal domains include
all rows in these ranges, whether or not each is realized by a path.

## Examples and checks

Under the 383-witness raw arithmetic constraints, requiring consecutive
scalar vectors to vanish raises the homogeneous rank from 83 through
147, 211, 275, 334, 397, 450, 500 and 512. The four terms
\((1,29),(7,29),(9,29),(15,29)\) retain the target while vanishing
through row six. Requiring row seven to vanish eliminates the target.

Including the [fifth-window equations](proth_diffusion_mixed.md)
and the empty-term correction starts at rank 209, then gives
273, 337, 400, 458, 500, 510, 511 and 512. An 88-term solution
reaches row six. Independent direct expansion checks its 1,948
odd labels, 391 normalized labels, zero-weight word 66 in hex and
eight empty terms. Requiring row six to vanish eliminates the target.

The replay checks 800 packed trace identities and 4,096 entries
of the \(W=4\) embedding over the 64 unit vectors, including 320
ones. The low-priority single-thread M4 run used 1.2855 internal
CPU seconds, 2.53 elapsed seconds and 53,444,608 bytes maximum
resident memory. Exploration and repeat runs cost extra. GPU and
Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_nullrow.py
~~~
