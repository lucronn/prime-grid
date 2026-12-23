# Recovering an inverse edge from its leading bits

After the residue split, **28 leading bits of each operand and their bit
lengths** determine the label of every relevant inverse edge. A variant
uses 30 bits without splitting residues. A third method computes one
integer from each operand and adds them. Each label then occupies at
most three consecutive sum indices. All three methods reject products
above the label range, including arbitrarily large quotients.

The [existing decoder](proth_eta_erasure.md) can use the same trial mask
and schedule. These identities simplify every edge weight. Summing the
weights over the inverse relation remains open. [Replay](proth_eta_prefix.py)

## The full label range

Use \(m=332192807,\ W=2^m,\ Y=2^{30},\ T=2^{26},\ p=469762049\).
Take odd \(Y<a<2^{166096418}\) and \(Y<b<W\) with
\(ab=1+Wh\). Define
\[
 i=\lfloor\log_2 a\rfloor,\quad k=\lfloor\log_2 b\rfloor,\quad
 s=i+k-m,\quad
 A=\lfloor a/2^{i+1-d}\rfloor,\quad B=\lfloor b/2^{k+1-d}\rfloor.
\]
The product of the lower endpoints divided by \(W\) is
\(v=AB\,2^{s-2(d-1)}\). For \(d\le30\) both operands lose at least
one unit since they are odd. Consequently
\[
        v<h<ab/W<v(1+2^{1-d})^2.
\]

* **28 bits.** Keep opposite nonzero residues of \(a,b\) modulo 3.
  Then \(h=2\bmod3\) since \(W=2\bmod3\). Take
  \(h_* = 2+3\lceil(v-2)/3\rceil\). We have \(h_*\le h\).
  If \(h_*<3T\), the largest possible excess is bounded using
  \[
  (3T-1)\big((1+1/(2T))^2-1\big)
       =3-1/(4T)-1/(4T^2)<3.
  \]
  Thus \(h<h_*+3\), forcing equality \(h=h_*\).
* **30 bits.** Take \(h_*=\lceil v\rceil\) before any residue test.
  If \(h_*<3T\), then \(3T((1+1/(8T))^2-1)<1\) gives
  \(h<h_*+1\), again forcing equality. Test \(h_*=2\bmod3\).

In either method reject \(h_*\ge3T\). One can first discard \(s>27\),
which already forces \(h\ge2^{28}\). Since \(h\ge1\), the remaining
range is \(-1\le s\le27\), with \(s\ge0\) in the split case. Compute
\(\lceil v\rceil=1+((AB-1)\mathbin{\mathrm{div}}2^{2(d-1)-s})\)
and, for the split, round up to the next allowed residue including
the current one. All products fit unsigned 64-bit arithmetic.

For \(t=(h_*-2)/3\), look up the trial bit \(M(t)\). On the inverse
graph, \(M(t)=1\) exactly when both operands avoid every prime through
\(Y\). The moment weight is therefore
\[
 w_{\lfloor\log_2(i/30)\rfloor}
 M(t)(58456253+87684378t)^j\bmod p .
\]
This version includes all \(t<T\), extending the earlier selection
range from \(N=65075262\). Every eligible composite still contributes
its smallest prime factor because \(n_t<2^{m+28}\) and \(3T<Y\).
The smallest-factor band and the one-sided probability calculation
apply throughout. The transform has the same known support.

To obtain the original contributions at and above \(N\) as well, impose
the original upper cutoff separately. With \(A_6=r2^{i-5}\) the
rounded six-bit value, \(A_6 b\le3WN\) is equivalent to
\(A_6h<3Na\), since \(0<A_6<W\). Equivalently require
\(h\le\lfloor3Na/A_6\rfloor\), as \(v_2(3Na)=1\) and
\(v_2(A_6)\ge25\). This extra threshold depends only on \(a\).

## An additive index with integer arithmetic

Keep the modulo-3 split. Set \(L=2^{27}=2T\), and here take
\(d=31\) leading bits. The following function of a positive integer
\(x<2^{32}\) approximates the fractional part of its binary logarithm
scaled by \(2^n\). Initialize \(u=x\,2^{31-\lfloor\log_2x\rfloor}\),
\(J=0\). At each of \(n\) steps use
\[
 V=u^2,\quad c=\lfloor V/2^{63}\rfloor,\quad
 u=\lfloor V/2^{31+c}\rfloor,\quad J=2J+c.
\]
Write \(J_n(x)\) for the result. Since \(2^{31}\le u<2^{32}\),
the square fits an unsigned 64-bit word. Rounding the normalized
mantissa down at a step loses less than \(2^{-31}/\log 2\) in
binary logarithm. Each step doubles the previous loss. The remaining
fractional logarithm lies in \([0,1)\), giving
\[
 0\le 2^n\{\log_2 x\}-J_n(x)
    <1+(2^n-1)2^{-31}/\log 2.
\]

Compute the sum index
\[
 q=sL+J_{27}(A)+J_{27}(B).
\]
For each operand the initial truncation costs less than
\(L\,2^{-30}/\log 2\) in this scale. At least \(b\) loses low bits
because \(b>W/a\). Thus the lower endpoint product is below \(Wh\).
Writing \(X_h=L\log_2h\), we obtain
\[
             0<X_h-q<2+3/(8\log 2)<2.55.
\]
For each label \(t<T\), use its short candidate \(h'=2+3t\) to
compute \(D_t=2^{31}\lfloor\log_2 h'\rfloor+J_{31}(h')\).
Then \(0\le16X_{h'}-D_t<2.45\). The entire test is
\[
                         -2\le D_t-16q\le40 .
\]
At the correct label the bounds follow by integrality. For any
distinct allowed quotients with at least one below \(3T\), the scaled
logs differ by at least
\[
 L\log_2(1+3/(3T-1))\ge6T/((3T+2)\log 2)>2.8 .
\]
If \(h'<h\), the tested difference is below \(16(2.55-2.8)<-2\).
If \(h'>h\), it exceeds \(16\cdot2.8-2.45>40\). Thus the query never
requires a logarithm of the full quotient. Each accepted interval
of integers \(q\) contains at most three entries. Entries belonging
to different labels are disjoint by the same gap bound.

## Checks and sharpness of the lower-endpoint rules

All three locators matched every one of the 8,592 distinct pairs
from the [first tile](proth_eta_erasure.md) and the
[modulo-257 records](proth_eta_poles.md). For these 31-bit factors,
write \(d_0=\lfloor\log_2(h/a)\rfloor\). The leading 31 bits of
\(b=(Wh+1)/a\) are \(\lfloor h2^{30-d_0}/a\rfloor\). The omitted
addition to the integer numerator lies strictly between 0 and 1,
so it cannot change the quotient after division and flooring.

With 27 bits the split formula returned \(h-3\) for 585 pairs,
including 36 where the wrong label passed the trial sieve. With
29 bits the unrestricted formula returned \(h-1\) for 27 pairs.
Both failed at \(a=1073890991,\ t=62036008,\ h=186108026\).
Shortening prefixes can only decrease the lower endpoints, proving
minimality for these two rounding rules. Other uses of the same
prefixes may have different limits.

An additional 1,661 prize-width pairs above the range passed the
rejection check, including 356 in the split. The replay also checks
\(x=3\cdot2^{\lceil m/3\rceil},\ a=x-1,\ b=W-1-x-x^2\), whose
quotient \(h=x-55\) has 110,730,938 bits. Two complete small
operand ranges used \((m,\log_2 T)=(23,6),(25,7)\), reducing the
prefix lengths and fixed-point precision by \(26-\log_2 T\).
The unrestricted checks covered 96,758 edges. Among 21,433 split
edges, the additive table and split formula retained the same 280
as direct multiplication, before the roughness filter.

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_eta_prefix.py
~~~
