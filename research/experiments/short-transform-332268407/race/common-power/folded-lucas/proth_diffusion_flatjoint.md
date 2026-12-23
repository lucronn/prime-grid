# Common witnesses and cancellation in the 53-band control

For the [53-band formula](proth_diffusion_minproject.md) at the
prize exponent, **all 13 high words** admit at least one input
that passes both the tail-coefficient and response tests. The
total over \(x<R\) simplifies to **eight groups** using three
independent response vectors. [Replay](proth_diffusion_flatjoint.py)

Write \(L=166096401=2t+1,\ R=2^L,\ E=R/16,\ S=2^{t-5}\).
Thus \(S^2=R/2048\). For \(x,a<R\) and \(A=qE^2+a\) write
\[
 h=\lfloor A/R\rfloor=qR/256,\qquad
 C_q(x,a)=f_2(x,qE^2+a)
\]
where \(f_2\) uses the two-digit machine with the 53 selected
bands. Define the five columns
\[
             P=C_8,\quad Q=C_{36},\quad U=C_{48},\quad
             V=C_{64},\quad W=C_{80}.
\]
The replay compares columns on the exact length-\(L\) low row
space. These five have rank four and \(Q+U+W=0\).
All additions of responses are in characteristic two.

## Exact common inputs

For each row take \(x=uE+jS+e,\ a=bS^2+e\). Every displayed input
has \(C_q(x,a)=1\) and \([z^A]D_x(z)=1\).

| \(q\) | Column | \(u\) | \(j\) | \(b\) | \(e\) |
|---:|:---:|---:|---:|---:|---:|
| 8 | \(P\) | 6 | 40 | 448 | 0 |
| 32 | \(P\) | 12 | 48 | 1280 | 0 |
| 34 | \(P\) | 15 | 60 | 1360 | 0 |
| 35 | \(P\) | 15 | 60 | 1360 | 0 |
| 36 | \(Q\) | 14 | 18 | 260 | 0 |
| 37 | \(P\) | 15 | 60 | 1360 | 0 |
| 48 | \(U\) | 12 | 4 | 16 | 0 |
| 64 | \(V\) | 8 | 0 | 0 | 0 |
| 72 | \(P\) | 14 | 48 | 1280 | 0 |
| 76 | \(Q\) | 14 | 18 | 260 | 0 |
| 77 | \(P\) | 15 | 60 | 1360 | 0 |
| 80 | \(W\) | 12 | 0 | 0 | 1 |
| 85 | \(P\) | 15 | 60 | 1360 | 0 |

The response test reads the nine leading high bits as \(q\), then
\(L-8\) zeros. The low pair has nonzero bits only in the leading
11 positions, a six-bit block starting at \(t-5\), and position
zero. The replay skips runs only after an exact vector repetition.
The [high-word graph](proth_diffusion_minproject.py) gives an
upper bound of 13 words, so these witnesses attain the bound.

For the coefficient test, split the digits at \(F=R/32\).
Let \(p,v\) be the binary and radix-four weights of the top five
digits, reindexed from zero. The low subset tests depend on this
block only through \(p\), so retain just \([z^v]D_p(z)=1\).
Since \(jS+e<F,\ a<F^2\), it is necessary that
\[
              p\le 2u,\qquad v\le4q,\qquad
              p+2(4q-v)\le2u .
\]
Indeed the lower digits contribute at most \(F/2\) times their
binary weight to \(A\). For each listed input the only such
pair is \((2u,4q)\). The replay checks all top weights below
32 by raw digit enumeration and independently by radix rows.

The remaining weights are \(jS+e,bS^2+e\). Except for \(q=8\)
the latter is the maximum possible radix-four weight at that
binary sum. Carrying binary pairs strictly increases the cost, so
only the ordinary binary digits can attain it. For \(q=8\), the
cost is \(7(8S)^2\), with ordinary radix-four digits 1 and 3.
They give binary weight \(5(8S)\), precisely the required value.
Carrying any four units in radix four strictly decreases the
binary weight, proving uniqueness at this minimum. All the
digits one pass the subset test, and digit three passes because
the remaining binary weight at its position is odd. These arguments
also apply when the fixed upper block is attached. Together with
its odd coefficient they prove the required parity.

## Eight groups after the actual high costs are matched

Split now at \(E\). Call the reindexed weights of the top four
digits \(p,v\) and put \(c=q-v\). For a response \(C\), define
\(G_{p,c}(C)\) by summing over all legal lower digits whose
binary and radix-four weights are \(x-pE,cE^2+a\) respectively,
with \(x,a<R\). Each path contributes \(C(x,a)\). Use the
ordinary subset tests with incoming binary weight \(p\). Only
\(c\ge0,\ p+2c<16\) can occur, since the remaining digits
contribute at most \(E/2\) times their binary weight.

The exact list of pairs after imposing this necessary bound
and the odd coefficient of each top block is as follows.

| \(q\) | \((p,c)\) |
|---|---|
| 8 | \((1,7),(2,4),(3,3),(3,5),(5,1),(6,0),(7,1)\) |
| 32 | \((12,0),(13,1),(14,0)\) |
| 34 | \((13,1)\) |
| 35, 37, 77, 85 | \((15,0)\) each |
| 36, 76 | \((14,0)\) each |
| 48, 80 | \((12,0)\) each |
| 64 | \((8,0)\) |
| 72 | \((13,1),(14,0)\) |

Combining equal pairs with their column weights reduces 22
triples to ten pairs. The \(q=32,72\) rows cancel at
\((13,1),(14,0)\). The four copies of \((15,0)\) and both
copies weighted by \(Q\) at \((14,0)\) disappear.
At \((12,0)\) the sum is \(P+U+W=P+Q\).

One more digit cancels two entire groups. At the \(R/32\) split
the next digit \(d\) gives
\[
    (p',c')=(2p+d,4c-d),\qquad
    d\subseteq2p'+1,\quad c'\ge0,\quad p'+2c'<32 .
\]
Both \((1,7)\) and \((13,1)\) give precisely
\((29,1),(30,0)\), each once and with common weight \(P\).
All further tests therefore agree. The final expression for
the part with \(x<R\) is
\[
 \boxed{\displaystyle
 G_{8,0}(V)+G_{12,0}(P+Q)+
 \sum_{(p,c)\in\{(2,4),(3,3),(3,5),(5,1),(6,0),(7,1)\}}
 G_{p,c}(P).}
\]
Refining these eight groups gives the same 20 groups as direct
enumeration at \(R/32\). Each still requires summing many
low paths. The complete 53-band identity concerns
\(J_1(29)+J_7(5)\), including the other range \(x\ge R\).

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_flatjoint.py
~~~

The single-thread low-priority replay used 0.3701 internal CPU
seconds, 0.51 elapsed seconds and 44,924,928 bytes peak resident
memory. GPU and Colab usage was zero.
