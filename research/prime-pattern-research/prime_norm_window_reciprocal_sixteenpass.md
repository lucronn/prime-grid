# Three scalar passes for a 16M linear square

The [CPU replay](prime_norm_window_reciprocal_sixteenpass.py) checks a
\(4096^2\) transform with a folded cyclic square in its middle. Its
schedule uses **14.48% fewer full modular products per field** than the
[18M scalar control](prime_norm_window_reciprocal_prune.md) given the
same center, encoder and outer unity skips. The counts cover input through the
scaled inverse. Recovery, recoding, the [local fold](prime_norm_window_reciprocal_sixteenfold.md)
and hardware timing need separate accounting.

## Layout and matrix

Let \(W=4096\), \(N=W^2\) and \(n=8{,}304{,}821\). Pad the signed
input with zeros. The support length \(2n-1=16{,}609{,}641\) leaves
167,575 positions available for zero checks. In each field take
\(\omega\) of order \(N\), and write \(\rho=\omega^W\).
The replay checks primality by trial division and
\(\omega^{N/2}=-1\) in every field.

| Field | Prime | Root of order \(N\) |
|---|---:|---:|
| \(p\) | 3,942,645,761 | 2,005,499,580 |
| \(q\) | 4,076,863,489 | 1,717,502,447 |
| \(r\) | 4,194,304,001 | 2,580,763,344 |

For input \(Wa+b\) and frequency \(u+Wv\) the phase is
\(\rho^{au}\omega^{bu}\rho^{bv}\). First transform \(a\) to \(u\).
At each \(u\) twist each input by \(\omega^{bu}\), cyclically square
in \(b\), then undo that twist. A wrapped term receives
\(\rho^u\). Finally invert \(u\) to \(a\). The unnormalized inverses
multiply every output by \(N\).

Use the layout of the [18M slab](prime_norm_window_reciprocal_slab.metal)
with \(u=h+8l\) and indices
\([h][\lfloor b/8\rfloor][l][b\bmod8]\). A width group owns eight
adjacent \(b\) and processes two \(h\) at a time, giving 512 groups.
A height group owns one \(h\) and four consecutive \(l\), giving 1,024
groups. Each processes four low height frequencies at a time, in two
batches. The grouped height accesses span \(4\cdot8\) adjacent words.
Both passes use 1,024 threads with \(16\cdot512\) shared words, 32 KiB.
Stage the 24 mixed constants for the four width frequencies in this
same storage before the first height exchange, then the 24 reciprocal
constants after the last. Use uniform barriers around scratch reuse.
All lanes must reach each barrier, including lanes skipping unit phases.

## Twisted height transform

Write \(b=e+512s\), \(v=k+8j\) with \(0\le e,j<512\) and
\(0\le s,k<8\). At fixed \(u,e\) the outer operation is
\[
 Y_k=\rho^{ek}\sum_{s=0}^7
 x_s\omega^{u(e+512s)}(\omega^{N/8})^{sk}.
\]
The subsequent transform of \(e\) to \(j\) uses root \(\rho^8\).
Construct powers of \(\omega\) by reducing the exponent modulo \(N\)
and multiplying its low 12-bit power of \(\omega\) by its high-part
power of \(\rho\). These two tables occupy 32 KiB per field.

1. Pair \(s=i,i+4\) for each \(i=0,\ldots,3\). Multiply both
   members by \(F_t=\omega^{u(e+2048t)}\) for \(t=0,1\), respectively,
   before taking the sum and difference. This resolves the low bit
   \(\ell\) of \(k\).
2. Within each \(\ell\) pair \(i\) with \(i+2\) for \(i=0,1\),
   multiplying the latter by \(G_\ell=\omega^{1024(u+W\ell)}\).
   Sums and differences resolve \(k\bmod4\).
3. For \(k=0,\ldots,3\) multiply the odd branch by
   \(J_k=\omega^{512(u+Wk)}\). Sums and differences give the branches
   at \(k,k+4\). Apply the final factors \(\rho^{ek}\) for each
   output index. Reverse the operations and negate the exponents
   on return, applying the reciprocal factors **after** transposed
   butterflies for the first three sets of factors.

Per \(e\) and direction this costs two products to construct \(F\),
eight to apply it, four each for \(G,J\), and 24 additions. The
final phases cost seven products except at \(e=0\). Construct
\(G,J\) once for all \(e\) at fixed \(u\) and sign, costing
\(2\cdot6W=49{,}152\) products per field.

In each 512-point pass the exchange step \(s=1,8\) uses powers of
\(\rho^8\) with exponent \(k(d-d\bmod s)\) for \(1\le k<8\),
\(0\le d<64\). Skipping unit phases removes 63 products, leaving
\(64(3\cdot4+2\cdot7)-63=1{,}601\). The width uses one ordinary
outer octet per \(d<512\). In the forward width the last four inputs
are zero because \(n<N/2\). Its addition count is 16 instead of 26.
With the same unit skips in the outer phase, one width direction costs
\(8\cdot1{,}601+4\cdot512+7\cdot511=18{,}433\) products per line.
One height direction costs \(8\cdot1{,}601+18\cdot512+7\cdot511
=25{,}601\) before the shared setup.

## Cyclic square at the center

The final forward octet and first inverse octet in each height
subtransform are adjacent, with only pointwise squares between them.
Their combined result is eight times the cyclic square of that octet.
Split \(x=x_0+z^4x_1\) into two polynomials of degree at most three.
Set \(E=x_0+x_1\), \(O=2(x_0-x_1)\), and compute
\[
 C=4E^2\bmod(z^4-1),\qquad D=O^2\bmod(z^4+1).
\]
The low and high halves are \(C+D,C-D\). Reducing the result at
\(z^4=1,-1\) gives \(2C,2D\), which proves the scale.

For \(E=(a,b,c,d)\) put \(P=a+c,Q=a-c,U=b+d,V=b-d\). Compute
\[
 A=(P+U)^2,\quad H=(P-U)^2,\quad
 S=2(Q+V)(Q-V),\quad T=4QV .
\]
Then \(C=(A+H+S,A-H+T,A+H-S,A-H-T)\).
For \(O=(a,b,c,d)\) compute
\[
 D=\big((a+c)(a-c)-2bd,\ 2(ab-cd),\
        (b+d)(b-d)+2ac,\ 2((a+c)(b+d)-ab-cd)\big).
\]
Reuse \(ab,cd\). This takes 11 products and 50 additions including
doublings and recombination, down from 16 and 52. An alternative uses
\(i=z^2\), \(i^2=-1\), \(A=a+ic\), \(H=b+id\). Write
\(D=A^2+iH^2+z((A+H)^2-A^2-H^2)\). Three formal complex squares
each take two base products using \((a+c)(a-c),2ac\). This gives
10 products and 54 additions overall. Their relative cost depends
on the device.

## Removing a full product from the encoder

Let \(R=2^{32}\) and let each Montgomery multiplication return
\(xy/R\bmod m\) for field \(m\). Keep roots and other linear factors
scaled by \(R\). If digits enter scaled by \(R^k\), the linear layers
preserve their scale. Every center output has exactly one quadratic
product on each path, so the inverse returns \(NR^{2k-1}\) times the
raw coefficient. In the [Garner lift](prime_norm_window_reciprocal_crt.metal)
the first Montgomery multiplier for a raw field becomes
\(R^{2-2k}/(N P)\bmod m\) with prefix \(P=1,p,pq\), respectively.

* For \(k=-1\), write \(d=hR+l\), \(0\le l<R\), adding \(m\) to
  a negative \(h\). Set \(w=l(2-m)\bmod R\). Since \(m=1\bmod
  2^{24}\), \(m(2-m)=1\bmod R\). The answer is
  \(h-\lfloor wm/R\rfloor\) plus \(m\) on borrow. This uses one
  low-word and one high-word multiplication. The lift takes \(R^4/(NP)\).
* For \(k=0\), use the canonical remainder of \(|d|\) with quotient
  estimate \(\lfloor |d|\lfloor2^{48}/m\rfloor/2^{48}\rfloor\).
  For \(|d|<2^{42}\) the product fits in 59 bits, and the remainder
  is below \((1+1/64)m<R\). Subtract \(m\) once if needed and restore
  the sign modulo \(m\). The lift takes \(R^2/(NP)\).

Use ascending moduli so \(p<q\) and \(pq<rR\). The first Garner
digit fits the second field, and Montgomery reduction of the first
pair needs only one correction. Compute the second digit by modular
subtraction with borrow or use an overflow-aware addition. For a
centered lift compare the full reconstruction with \(\lfloor pqr/2\rfloor\).
Under the [jitter bound](prime_norm_window_reciprocal_sixteenjitter.py)
\(|C_i|<25{,}926\cdot2^{80}<pq\lfloor r/2\rfloor\), the top Garner
digit alone exceeds \(\lfloor r/2\rfloor\) exactly for negative lifts.
The bound requires its specified good event. Unrestricted signed
40-bit inputs can exceed the available range.

## Counts and checks

Let \(M=N/8\). Before the lift, the main option uses
\(2W(18{,}433+25{,}601)+N+49{,}152-5M\) full products. The 16
layers of octets cost \(16M\cdot26-M(10+2\cdot2+2)\) additions.
The deductions are the padded entrance, two twisted layers and
the center. Device-table counts include both reads per mixed power
and exclude shared reads. The two center changes remove two root
references apiece per octet. Surface bytes equal \(20N+8n\).
In the [matched Metal path](prime_norm_window_reciprocal_slab.metal)
both widths skip outer products with a unity factor. This subtracts
\(2(7\cdot4608+8\cdot4096)=130048\) products and twiddle reads
from the original 18M center and encoder comparison.

| Per field | Products | Add/sub | Device table reads | Surface bytes |
|---|---:|---:|---:|---:|
| Published pruned 18M | 450,350,394 | 1,011,351,552 | 251,904,000 | 451,307,984 |
| 18M with 11-product center, encoder and skips | 429,196,288 | 1,006,632,960 | 247,055,360 | 451,307,984 |
| 16M with 11-product center and encoder | 367,067,136 | 838,860,800 | 209,829,888 | 401,982,888 |
| 16M with 10-product center and encoder | 364,969,984 | 847,249,408 | 209,829,888 | 401,982,888 |

The 11-product 16M schedule removes 18.49% of full products from
the published control, including the transferable improvements.
Against the matched 18M schedule the reductions are 14.48% in products,
16.67% in additions, 15.07% in logical table reads and 10.93% in surface
bytes. Input reduction still costs instructions. All three 16M fields
need wide addition with overflow detection. Caching, register spills,
barrier costs, divergent skips and the 32 KiB scratch limit need
device testing.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B prime_norm_window_reciprocal_sixteenpass.py
~~~

The replay checked both centers on 384 seeded octets against direct
cyclic sums. It checked every frequency and inverse entry of 12 sparse
width lines across the partial last row, and every output of 18 sparse
height lines against independent weighted convolution with a wrap.
Each encoder passed 1,062 signed pairs and 16 signed lift cases across
the three fields. The final low-priority M4 run used 0.36 CPU and 0.38
wall seconds, peak RSS 19,349,504 bytes. These are component checks.
Complete square equivalence, GPU throughput and discovery-time savings
remain unmeasured.
