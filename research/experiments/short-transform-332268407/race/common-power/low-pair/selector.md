# One leading coefficient selects a Proth input

Use the [single-seed series](heat.md) \(A_i(n)\) over \(\mathbf F_2\).
For \(C=1+2^m u\), \(m\ge5,\ u>0\) odd and
\(u<2^{m-4}\), choose **any**
\[
 m+\lfloor\log_2 u\rfloor\le i\le2m-5,\qquad
 D=2^i,\quad n=1+2^{m-2}u,\quad a=-2^{2m-5-i}u^2.
\]
Then the full raw bit is the first admissible coefficient of one series,
\[
 \boxed{\displaystyle\frac{\tau(C)}2\bmod2=[q^a]A_i(n).} \tag{1}
\]
For example, the entire original batch can use level \(i=664385611\)
and the exponents \(-u^2\). Choosing \(i=m+\lfloor\log_2 u\rfloor\)
instead removes a long stretch of single-child descent. A one still
requires checking primality, as the parity accepts some square multiples.

## Why every other frequency drops out

Write \(T_h=h(h+1)/2\) and \(E(q)=\prod_{s>0}(1+q^s)\).
Here \(C=4n-3=(2n-1)^2+8Da\), and \(a=-(n-1)^2/(2D)\).
The square-root condition \(x^2\equiv1\bmod2^m\) forces
\(x\equiv\pm1\bmod2^{m-1}\). The size condition on \(u\) thus
makes \(C\) nonsquare. In [formula (2)](heat.md), put \(j=n-1\)
and use \(A_i(-s)=A_i(s)\) to get
\[
 \frac{\tau(C)}2\bmod2=
 [q^a]E^{-3}\sum_{h\in\mathbb Z}q^{T_h}A_i(n+h).
\]
By the series order bound, a term can matter only if
\[
 S(h)=2(D+1)(a-T_h)+(n+h)^2
 =2n-1-\frac{(n-1)^2}{D}+(2n-D-1)h-Dh^2\ge0.
\]
But \(S(-1)=-(n-1)^2/D<0\) and
\(S(1)=C+1-2D-(n-1)^2/D<0\), since \(C<2D\).
The concave quadratic has \(0<S(0)<2(D+1)\), hence the only
possibility is \(h=0\) and the constant term of \(E^{-3}\).
In particular \(a=-\lfloor n^2/(2(D+1))\rfloor\), proving (1).

## Integer labels for all requests

At level \(i\) fold frequencies using evenness and the quasi-period
of [formula (3)](heat.md). A coefficient request at \(0\le n\le D+1\)
and exponent \(b\) has label
\[
 L_i(n,b)=(2n-1)^2+8Db .
\]
The \(D\) interior frequencies have distinct label residues modulo
\(8D\), since odd squares are equal modulo \(8D\) only when their
roots agree up to sign modulo \(4D\). They cover all residues
congruent to 1 modulo 8. Negative labels vanish identically.

To prove this last statement, consider a single transition at an
interior frequency. A child at signed frequency \(k\) requests
exponent \(b'=2b-(n-k)^2\). Its folded frequency \(l\) is the least
absolute residue of \(k\bmod D+2\), and its folded exponent is
\[
 b''=b'+\frac{k^2-l^2}{D+2}.
\]
The sign of this correction follows from
\(A_{i-1}(k)=q^{(l^2-k^2)/(D+2)}A_{i-1}(l)\).
Let \(H=D+1,\ H'=(D+2)/2\), and \(v_H(x)=x(H-x)/H\). Substitution gives
\[
 \frac{L_i(n,b)-L_{i-1}(l,b'')}{4}
   =D\,\frac{(Hk-(H+1)n)^2}{H(H+1)}
     +v_{H'}(l)-v_H(n).
\]
For \(k\notin\{n,n+1\}\), the right side is positive because
\(|k-n-n/H|\ge1\) and \(DH/(H+1)>H/4\).
Of \(n,n+1\), take \(k=n\) for \(2n<H\), and \(k=n+1\) otherwise.
This child has the same label, and is interior. For the other choice
the label drop is \(4(D-2n)\) on the left or \(4(2n-D-2)\) on the right.
The only extra equality is an endpoint \(l=H'\). The endpoint
formulas and the level-zero seed have no negative labels. Induction
therefore proves the claim. The sharper order bound at canonical
frequencies is
\[
 b_i(n)=-\left\lfloor(2n-1)^2/(8D)\right\rfloor .
\]
The surviving interior child of equal label has a unique inverse.
From a child \((l,b'')\) choose \(n=l\) if \(b''\) is even,
and \(n=H-l\) if it is odd. The parity determines which of
\(b''=2b\) and \(b''=2b+2n-H\) applies. This equality explains why
a long deterministic prefix can represent the same input at many levels.

## Packing the requests

The [implementation](selector.py) starts with mask 1 at the selected
frequency. Bit \(s\) at \(n\) requests exponent \(b_i(n)+s\).
If a mask represents \(M(X)\), the transition via a signed \(k\)
adds the nonnegative powers of
\[
 X^{-\delta} M(X^2),\qquad
 \delta=(n-k)^2+\frac{l^2-k^2}{D+2}+b_{i-1}(l)-2b_i(n)
\]
to the folded child's mask by XOR. This performs all exponent
requests at once. The [quadratic truncation](heat.md) gives finite
bounds for \(k\) using the highest requested exponent. Both endpoints
are evaluated by sparse square or triangular-number masks.

## Measured scaling and held-out checks

[Replay record](selector.json) uses \(u=3\) for the size sweep.
A scalar transition counts one active coefficient sent to one child
before merging. A mask shift handles several such transitions with
an integer of variable length. The last column sums the bit lengths
of the live masks at the widest stored layer, excluding temporary
integers and interpreter overhead.

| \(m\) | Scalar transitions | Mask shifts | Frequency masks | Peak bits |
| ---: | ---: | ---: | ---: | ---: |
| 8 | 1,691 | 196 | 37 | 290 |
| 12 | 108,364 | 1,383 | 81 | 4,610 |
| 16 | 7,862,301 | 9,511 | 183 | 73,730 |
| 20 | 539,149,141 | 62,377 | 426 | 1,179,650 |

The odd exponents \(7,9,11,13,15\) were held out from this sweep.
For 52 inputs, both extreme permissible starting levels matched
direct divisor enumeration and an independent count of two-square
representations. Nine inputs were prime and one additional composite
had a one. The code also checked 13,492 individual label transitions.

The equal-label path reaches every lower level at the highest label
\(C\). Its bit cannot cancel against any smaller label. Thus the
explicit masks in this implementation ultimately need lengths
proportional to \(C\), even after folding. At prize size this
precludes expanding them. The operation counts give no measured
discovery speedup or new ETA.

    rtk proxy nice -n 19 python3 -B low-pair/selector.py
