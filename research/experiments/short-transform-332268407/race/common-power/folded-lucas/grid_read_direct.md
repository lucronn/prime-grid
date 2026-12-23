# Direct inverse sections for the four scan offsets

For the [592-read locator](grid_run_locator.md), the first requested bit
is the coefficient at \(q^1\) of \(P W^{-191897B}\), with \(B=2^{332192807}\).
I tested a projection onto the desired residue class using the binary
theta field. Even keeping only positive powers strictly below \(q^B\),
at least \(2^{163153994}\) distinct conjugate projections of this
Laurent series remain linearly independent over the constant field.
The construction forces other residues. The bit at residue one is open.

Continuing the actual four-offset scan indefinitely gives a series of
degree \(2^{332192823}\) over a field already containing the inverse
coordinate. Its conjugates form a basis. This bounds methods computing
the entire scan series. The finite scan uses at most 504 scheduled
bits, then up to 88 adaptive reads. [Replay](grid_read_direct.py)

## The projection

Work over \(k=\overline{\mathbf F}_2\). Write
\[
 W(q)=\sum_{a>0,\ 3\nmid a}q^{a^2},\quad v(W(q))=q,\quad
 P(q)=W(q)^{17}+W(q)^{20},\quad Q(w)=w/v(w).
\]
Let \(L=65536,\ D=8L,\ m=332192807,\ B=2^m,\ T=BD=2^s\).
The scan takes blocks \(8h+2i\) for \(0\le i<4\) and within them
offsets \(u_i=1570,454,238,125\). Put
\[
 j_i=(2i+1)L-1-u_i,\quad C_i=3j_i+2,\quad F_i=P W^{-BC_i}.
\]
Define \(X_j=[w^{B(3j+2)-16}]Q\), \(Y_i(x)=\sum_{h\ge0}X_{j_i+Dh}x^h\)
and \(Z(x)=\sum_i x^iY_i(x)^4\). Thus \(Z\) interleaves the four
offsets in their actual order.

Write \(\Pi_r f\) for the terms of \(f\) with exponent \(r\bmod T\).
All terms of \(F_i\) have exponent \(1\bmod24\), since \(P\) has
support \(17\bmod24\), \(BC_i=16\bmod24\), and \(W/q\) has only
powers of \(q^3\). Also \(\operatorname{ord}F_i=17-BC_i>1-3T\).
Hence
\[
 \Pi_1 F_i=q\,g_i(q^T),\qquad
 g_i(z)=\sum_{h\ge0}[q^{1+3Th}]F_i\, z^{3h}.
\]
The locator's residue substitution yields
\[
 X_{j_i+Dh}=[q^1] F_i W^{-3Th}
 =\operatorname{CT}_q g_i(q)W(q)^{-3h}.
\]
Substitute \(w=W(q)\), using \(qW'/W=1+w^3\).
Only powers divisible by three occur in \(g_i(v(w))/(1+w^3)\),
because \(v(w)/w\) has support on multiples of three. Consequently
\[
 v(w)(1+w^3)^T Y_i(w^3)^T=(\Pi_1 F_i)(v(w))=:H_i,
\]
\[
 v(w)^4(1+w^3)^{4T}Z(w^3)^T=\sum_i w^{3iT}H_i^4=:H_* .
\]

## Conjugates and the actual offsets

The [theta tower](proth_eta_field.md) over \(k(W)\) at level \(s-1\)
is cyclic of order \(M=2^{s-3}\). Its action multiplies the odd
square residue indices by the odd squares modulo \(T\). In particular,
the parts of \(W+W^4\) at these indices belong to the tower and
transform by this rule. The same holds for all parts of \(W\).
Indeed \(W=\sum_{j\ge0}(W+W^4)^{4^j}\), so all nonzero residue
classes need only finitely many terms, and the remaining part follows
by subtraction from \(W\). Convolution extends the rule to polynomials.
For \(F_i\), put \(W^{3T}\) in the denominator. It is fixed and
supported on residue zero. The numerator is polynomial since
\(C_i<3D\). The conjugates of \(\Pi_1 F_i\) therefore run through
\(\Pi_r F_i\) for all \(r=1\bmod8\). Their sum is \(F_i\).

After \(q=v(w)\), the base is \(k(w)\), and the traces of \(H_i\)
are \((w^{17}+w^{20})w^{-BC_i}\). In particular
\[
 \operatorname{Tr}H_*=(w^{17}+w^{20})^4
      \sum_i w^{B(3iD-4C_i)},\qquad 3iD-4C_i=4+12u_i-12L.
\]
The actual offsets are distinct, so this trace is nonzero. For any
generator \(\sigma\) of this cyclic group, \((1+\sigma)^M=0\) and
\((1+\sigma)^{M-1}\) is the trace. Applying the successive powers to
any of these elements gives a chain of length \(M\), proving that
its conjugates form a basis.

The transcendence argument in the theta tower shows that \(q\) is
transcendental over \(k(W)\), so \(v(w)\) is transcendental over
\(k(w)\). Extending the base by \(v(w)\) and then taking the perfect
closure preserves the cyclic degree and the normal bases. Frobenius
is bijective there. The identities above show that \(Y_i(w^3)\) and
\(Z(w^3)\) each have \(M=2^{332192823}\) independent conjugates over
this larger base. Over \(k(w)\) alone each series is transcendental,
since algebraicity in the identities would force \(v(w)\) algebraic.

For example, a linear space over the larger base containing one of
these series and closed under squaring needs dimension at least \(M\).
In dimension \(d\), a linear relation among the first \(d+1\)
Frobenius iterates gives a nonzero additive polynomial of degree at
most \(2^d\). It vanishes on all conjugates and their binary span,
which has \(2^M\) elements. This bound concerns computing the infinite
series by such a linear state.

## A finite obstruction in the first block

For \(1\le r<B\), the coefficient of \(q^r\) in \(F_i\) is
\[
 \sum_{\ell=0}^{j_i}[q^{BC_i+r-3B\ell}]P\,
 [q^{3\ell}](W/q)^{-C_i}.
\]
The next index of \(P\) is \(r-B<0\), and the first weight is one.
Choose one prime \(p_\ell=3\bmod4\) for each \(1\le\ell\le j_i\),
all distinct, above \(2^{21}\), with \(102\ell\) a quadratic residue.
They are reused across offsets. Since \(m\) is odd, this condition
allows \(17x^2=3B\ell\bmod p_\ell\). The root is simple, so one can
select a lift avoiding equality modulo \(p_\ell^2\). Impose these
conditions simultaneously with \(x=1\bmod102\) by CRT.

Take \(x\) in the resulting progression with
\[
 \sqrt{BC_i/17}<x<\sqrt{B(C_i+1)/17},\qquad r=17x^2-BC_i.
\]
Then \(r=1\bmod24\). The first coefficient of \(P\) is one, since
\(17x^2\) has exactly one odd prime exponent and that exponent is
one. Each competing integer has a prime \(3\bmod4\) to valuation
one, ruling out two-square representations. Therefore \([q^r]F_i=1\).
Different \(x\) give different residues below \(B\). The corresponding
conjugates \(\Pi_r F_i\) have disjoint supports even after truncation
to this interval.

The interval has length greater than \(\sqrt B/2^d\) when
\(68(C_i+1)<4^d\). If the largest assigned prime has \(b\) bits,
the progression modulus is below \(2^{7+2bj_i}\). The number of
distinct witnesses is at least \(2^{\lfloor m/2\rfloor-d-7-2bj_i}\).

| \(j_i\) | \(C_i\) | Largest assigned prime | \(d\) | Lower exponent |
|---:|---:|---:|---:|---:|
| 63,965 | 191,897 | 5,989,639 | 12 | 163,153,994 |
| 196,153 | 588,461 | 14,506,847 | 13 | 156,681,039 |
| 327,441 | 982,325 | 23,310,571 | 13 | 149,724,333 |
| 458,626 | 1,375,880 | 32,335,691 | 14 | 143,165,082 |

For \(H_*\), take the first row's witnesses and work in \(q\)
coordinates before substituting \(q=v(w)\). The conjugate
\(\sum_i W^{3iT}(\Pi_r F_i)^4\) has support \(4r\bmod T\), distinct
among these witnesses. Its coefficient at \(4r\) is one. A contribution
from offset \(i>0\) would need an exponent \(r-aT\) in \(F_i\)
with \(4a\) in the support of \(W^{3i}\). Thus \(3\mid a\) and
\(a\ge3\), impossible since \(r<B\) and \(C_i<3D-1\). This proves
the finite independence claim through positive degree \(4B-1\)
for the interleaved normalization as well. Passing straight to
the single residue of interest would avoid building this basis.

Direct inverse expansion and separate projected powers agreed on
48 scaled reads including 26 ones. A constructed example at \(m=1601\)
verified all twelve competing valuations. The four full lists used
918,960 visited primes. A replay took 1.17 CPU seconds.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_read_direct.py
~~~
