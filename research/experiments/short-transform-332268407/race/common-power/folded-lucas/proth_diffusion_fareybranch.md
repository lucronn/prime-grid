# A further zero from 13,841,365 earlier tree roots

Use the [three-level formula](proth_diffusion_farey.md) and
\(h=2n+1=83,048,201\). At level \(2n\) keep only nodes originating
at roots \(2\le r\le n-1\) that always select the smaller even
entry **after** their first \(r-1\) steps and retain a larger
odd entry than the chosen one at every such step.
For each node add \(f_4\) there, \(f_3\) on its children, and
\(f_1\) on its descendants three levels later. This entire
contribution has parity **zero**. The other earlier branches remain.
[Replay](proth_diffusion_fareybranch.py)

## The selected paths

Fix \(r\), and set
\[
        J=2^{2n-r+1},\quad M=4^{r-1}.
\]
The [initial parametrization](proth_diffusion_fareytail.md)
continues on the indicated branch, with constant odd index \(u\)
and increasing scale, until the odd coordinate would cease to be
positive. Thus at level \(2n\) the nodes in question are
\[
    (x,y,z)=(M-u(J-u),Ju,J(J-u)),\qquad
    0<u<B=\frac{J-\sqrt{J^2-4M}}2,\quad u\ {\rm odd}.
\]
Indeed \(M/J^2\le1/256\), so \(u<2M/J\le2^{r-1}\), in the
available range at age \(r-1\). Positive final \(x\) guarantees
all earlier comparisons along the continuation. A nonempty
list requires \(M>J-1\), equivalently \(3r\ge2n+3\). The range
is therefore \(27,682,735\le r\le41,524,099\).
Already at \(r=n-1\) there are at least \(2^{n-7}\) nodes since
\(B>M/J\). At that root \(f_4\) was also included in the
[late-root calculation](proth_diffusion_fareytail.md). Its value
is individually zero here.

## Only two comparisons survive

Modulo 32 the input is \((s,0,0)\), \(s=u^2\bmod32\).
All \(f_4\) tests here vanish. A child has smaller even entry
zero modulo 32 or twice an odd integer, so its \(f_3\) vanishes.
For a child step write \(>\) when the odd entry is larger than
the chosen even one, and \(<\) otherwise. Applying (1) of the
tree calculation modulo 32 three times, the only histories
that can give \(f_1\) are as follows.

| \(s\) | Comparisons | Restriction on the last two choices |
|---:|---|---|
| 1 | \(>,>,>\) | Either even entry |
| 9 | \(<,>,>\) | Select the smaller one at the last step |
| 17 | \(<,>,>\) | Select the larger one at the last step |
| 25 | None | |

For example after \(<\) and \(>\) the residues are
\((-3s,4s,12s)\). The last \(>\) gives \(-7s\) or \(-15s\)
as the new odd entry. For \(>,<,>\) the last odd residue
is \(-3s\), and for \(<,<,>\) it is \(5s\), neither equal
to one. A last \(<\) fails the even-entry requirement.

Since \(z>15x+16y\), three \(>\) comparisons require three
successive selections of the smaller entry and \(x>7y\).
After first choosing \(a>x\) with other entry \(b\), the
child is \((a-x,2x,2x+4b)\). At \(s=9\), the two possible
choices in the second step require respectively \(a>7x\)
and \(a>7x+12b\) to finish. At \(s=17\) they require
\(a>15x+16b\) and \(a>15x+12b\). Thus selecting \(z\)
first gives cancelling alternatives. Selecting \(y\) first
leaves only \(s=9,\ y>7x\). All these nodes have distinct
even entries, as do their children.

Consequently the two sets that remain have the following descriptions
with \(A_k=(4J-\sqrt{16J^2-k^2 M})/k\).
\[
        0<u<A_1,\quad u\equiv\pm1\bmod16,
        \qquad
        A_7<u<B,\quad u\equiv\pm3\bmod16 .
\]
Here \(x>7y\) is the first interval and \(y>7x\) within
\(x>0\) is the second. Each endpoint comes from the smaller
root of the corresponding quadratic. These square roots are
irrational since the scaled differences have odd part three
modulo four.

## Reuse and certify the endpoint bits

Put \(t=r-2\), so \(0\le t\le n-3\) before removing empty lists.
Write the deficit of the [power-of-four calculation](proth_diffusion_strictsquare.md)
as
\[
 \Delta(H,t,k)=2^{H-t}-\sqrt{4^{H-t}-4^{t+1} k^2}.
\]
Then \(A_k=\Delta(h,t,k)/k\) and \(B=\Delta(h-3,t,1)\).
For an endpoint \(E\) and residue pair \(\pm e\), the prefix parity
is \([e\le \lfloor E\rfloor\bmod16<16-e]\).
The \(A_1\) prefix at \(e=1\) is the earlier 3,990 odd layers
with the last two layers removed. Their bits were one and zero,
leaving 3,989. The two other endpoints require \(e=3\).

For the new \(k=7\) calculation, use the same interval algorithm
with \(d=\lceil\log_2 k\rceil\), \(b=H-2t-1,\ U=H-t\),
and step \(s=2b+2\). The scaled deficit is
\[
 \Delta/k=\sum_{i\ge1} C_{i-1} k^{2i-1}2^{U+1-si}.
\]
Terms through \(a=\lfloor(U-3)/s\rfloor\) are multiples of
16. The tail after \(R\) terms is strictly smaller than
\(2^{U-2(b-d)(R+1)}\), using the earlier bound before dividing
by \(k\). In dense layers take \(R=\lceil U/(2(b-d))\rceil+1\).
Binary splitting multiplies each successive Catalan ratio by
\(k^2\) and starts with \(C_a k^{2a+1}\). As in the earlier
calculation, both endpoints of the resulting integer interval
give the same floor in every dense layer. At \(b<8+4d\)
the replay instead uses a direct square root with an exact
squared remainder check. The residue there is
\(\lfloor (2^U-1-\lfloor\sqrt{4^U-4^{t+1}k^2}\rfloor)/k\rfloor
\bmod16\); computing the numerator modulo \(16k\) suffices.

| Endpoint | Zero-prefix layers skipped | One-term layers | Dense layers | Direct roots | Odd prefixes |
|---|---:|---:|---:|---:|---:|
| \(B\) | 41,519,534 | 2,287 | 2,274 | 3 | 2,797 |
| \(A_7\) | 41,514,973 | 4,570 | 4,548 | 7 | 5,618 |

Every row covers 41,524,098 layers. The XOR of 3,989, 2,797
and 5,618 modulo two is zero. The first count reuses an arithmetic
endpoint result. Adding the original divisor subset to this
partition would require a separate overlap argument.

## Validation and cost

On 150,315 nodes across \(7\le n\le23\) the explicit three-level
responses matched both comparisons. At each size the aggregate
matched the endpoint formula. Direct square roots verified 542
dense evaluations and all 14 complete histograms for \(k=1,7\)
at seven smaller heights. The original \(k=1\) controls also
passed after generalizing the binary split.

The two target runs shared one low-priority M4 thread, with
2.8841 and 7.2486 internal CPU seconds, 10.44 elapsed seconds
combined and 184,139,776 bytes peak resident memory. The
separate response and histogram controls took 1.31 seconds
elapsed. GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_fareybranch.py
~~~
