# Giving a sign one bit of the root

For the [10,874,643 Riesel survivors](paired_band.md), a predictor given a
square and **any one of bits 0, 1 or 2 of its root** still changes sign
on fewer than 67% of shifted pairs on every composite. The bound allows
an arbitrary fixed function of these inputs. Each bit can be used
separately with the [0.670 stopping rule](shift_budget.md).

On a prime, a predictor reaching 95% changes would let a quantum
algorithm recover a verified square root of **any** nonzero square with
one coherent query. The recovery probability exceeds 89.998% for bits
0 through 62 and 50.99% for every other bit below position 332,192,808.
The algorithm needs at most two ordinary integer square roots after the
Fourier measurement. This reduction assumes a clean phase oracle and a
full quantum Fourier transform. Its cost depends on implementing both.

The positive control computes a full modular root and uses the bit to
choose its sign. The bit by itself gave 49.998% to 50.606% in three
small prime controls. The search for a cheap predictor remains open.
[Code](side_bit.py) · [Results](side_bit.json)

## Inputs and scope

Write \(n=k2^m-1\), \(m=332192808\) and \(2^{30}<k<2^{31}\).
For a fixed bit \(0\le d<m\), put \(Q=2^{d+1}\) and let
\(j(t)\) be bit \(d\) of the canonical representative in \([0,n)\).
Use the [shifted comparison](shift_test.md)
\[
 g(t)=F(t^2\bmod n,j(t)),\qquad
 P(g)=\Pr[g(t+s)\ne g(t)] .
\]
The sign \(F\) may depend on \(n,d\). Choose uniform \(t\bmod n\)
and an independent shift uniform over the central \(L=(n+1)/2^{20}\)
consecutive integers starting at \((n+1-L)/2\). Each evaluation of
\(F\) receives its own square and label. Multiple simultaneous labels
or information about the other endpoint require separate analysis.

The identity behind both bounds is
\[
 j(Qu\bmod n)=\mathbf 1_{\{u>n/2\}},\qquad 0\le u<n.
\]
Indeed \(Qu\bmod n\equiv\lfloor Qu/n\rfloor\bmod Q\) because
\(n\equiv-1\bmod Q\). The quotient runs from zero to \(Q-1\).
For every nonzero root, negation flips the bit.

## Composite inputs

Every [composite has a coprime split](stream_signs.md) \(n=ab\),
\(2^{30}<a<b\), using the updated trial bound. We show
\[
 P(g)\ \le\ \frac23+\frac{Q(a+b)/3+1}{L}+\frac{4(a+b+1)}n. \tag{1}
\]
The proof uses this split solely to bound the rate. Since
\((a+b)/n=1/a+1/b<2^{-30}+2^{-256}\), the following rounded ceilings
apply to the block.

| Bit | Composite pass ceiling |
| ---: | ---: |
| 0 | 66.731772% |
| 1 | 66.796876% |
| 2 | 66.927084% |
| 3 | 67.187501% |
| 4 | 67.708334% |
| 5 | 68.750001% |
| 6 | 70.833334% |
| 7 | 75.000001% |
| 8 | 83.333334% |

### Folding the two orientations

Take independent continuous uniform \(U,V\) on the circle
\(\mathbb R/\mathbb Z\). Then \(X=U+V,\ Y=U-V\) are independent
uniform points, since this surjective group homomorphism preserves
normalized Haar measure. Round \(U,V\) to the nearest grid points
\(i/a,l/b\). The indices are uniform independently of the errors.
The integer \(T=ib+la\bmod n\) is uniform by the Chinese remainder theorem.

Choose an independent fair \(J\in\{0,1\}\). Define
\[
 A_J(x)=(-1)^J Q\,\operatorname{dist}(x,\mathbb Z)\pmod 1,\qquad
 t=n A_J(T/n),\qquad H=g(t).
\]
Use the representative in \([0,1)\) for \(A_J\). For either value
of \(J\), this map preserves uniform measure since \(Q/2\) is an
integer. Hence \(Z=A_J(X), W=A_J(Y)\) are independent and uniform.
The discrete \(t\) is uniform too. Each nonzero value occurs twice
over the \(2n\) choices of \((T,J)\), using the two signs of \(T\)
and the single compatible label. Zero occurs for \(T=0\) at both labels.

Replacing \(V\) by \(-V\) swaps \(Z,W\) and changes \(ib+la\)
to \(ib-la\). Their squares agree modulo \(n\). Since \(t^2=Q^2T^2\bmod n\)
and the label of a nonzero \(t\) is \(J\), the value \(H\) is
unchanged. The case \(T=0\) requires \(i=l=0\), also fixed. Therefore
the joint law of \(H,Z,W\) is symmetric in the last two coordinates.

Put \(h(z)=\mathbb E[H\mid Z=z]\). Use independent continuous shifts
uniform in the arc of length \(L/n\) centered at \(1/2\), forming
\(Z',W'\). Put \(D=(h(Z)-h(Z'))/2\), \(D'=(h(W)-h(W'))/2\).
These are independent copies with symmetric distributions. By
exchangeability and the symmetry just proved, \(w=\mathbb E D^2\)
satisfies
\[
 w=\mathbb E[HD]=\mathbb E[H(D+D')]/2\le\sqrt{w/3}.
\]
The last step is the [symmetric quantile inequality](erased_bits.md#an-exchangeable-pair-inequality)
with zero-mass lower bound zero. Thus \(w\le 1/3\), and
\(-\mathbb E h(Z)h(Z')\le w\) by expanding the squared sum.
Two independent draws of \((H,Z)\), conditioned on their circle
difference lying in the central arc, have unequal signs with probability
at most \(2/3\).

### Comparing the continuous and discrete shifts

On two independent draws the continuous and discrete acceptance events
both have probability \(L/n\). The discrete event uses the difference of
the two \(t\)'s. Its arc contains exactly \(L\) grid points. Replacing
the continuous conditioning by the discrete one increases the unequal-sign
probability by at most the conditional probability of leaving the arc
given discrete acceptance.

Write \(E=(U-i/a)+(V-l/b)\) using centered errors. Its law is symmetric
and independent of \(T,J\), and \(|E|\le(a+b)/(2n)\).
Except when \(T/n\) is within this distance of 0 or \(1/2\), the map
to \(Z\) is linear modulo one on this error interval. Consequently
\(Z=t/n+\sigma Q E\bmod1\) for a sign \(\sigma\) determined by \(T,J\).
Extend the sign choice arbitrarily over the exceptional set. Either
draw can be exceptional with total probability at most \(4(a+b+1)/n\),
also under discrete acceptance because the two marginals stay uniform.

The two signed errors remain independent with the law of \(E\) even
conditional on the discrete indices. For the extended linear formula,
a translation by \(\Delta\) loses at most \(n|\Delta|+1\) of the
central discrete offsets, counting the escaping edge. Two independent
uniform reals on an interval of length \(1/a\) have mean absolute
difference \(1/(3a)\). Summing the two grid contributions gives
\(n\mathbb E|\Delta|\le Q(a+b)/3\), proving (1).

## Prime inputs and one-query recovery

Let \(p=n\) be prime. Use the normalized inner product and Fourier
coefficients on \(\mathbb Z/p\), and centered frequency representatives.
The [shift kernel](readout_root.md#why-the-energy-concentrates) has
absolute value at most \(2^{19}/|k|\) off zero and value one at zero.
If \(P(g)\ge0.95\), the energy on \(0<|k|\le D\) satisfies
\[
 A\ge 1-\frac{0.1}{1-2^{19}/D}. \tag{2}
\]
Multiplication by \(Q\) is a permutation. Let \(v\) be the projection of
\(g(Qu)\) onto \(Qk\) for these \(k\), so \(\|v\|^2=A\).
Split \(v=e+o\) into even and odd functions.

For \(j=0,1\), define \(f_j(u)=F((Qu)^2\bmod p,j)\). At \(u=0\)
give both functions label zero, since that is the actual bit there.
Both functions are even. With
\[
 C(u)=\operatorname{sgn}\sin(2\pi u/p),\quad C(0)=0,\quad
 M_0=(f_0+f_1)/2,\quad M_1=(f_0-f_1)/2
\]
we have \(g(Qu)=M_0+C M_1\). The vectors
\[
 y=(M_0,M_1),\qquad z_0=(e,Co)/\sqrt A
\]
are unit vectors and their inner product is \(\sqrt A\), since \(o(0)=0\).
If a frequency set \(\mathcal B\) retains all but \(\epsilon\) of the
energy of \(z_0\), its projection \(\Pi\) on both channels gives
\[
 \tfrac12\sum_j\|\Pi f_j\|^2=\|\Pi y\|^2
 \ \ge\big(\sqrt{A(1-\epsilon)}-\sqrt{(1-A)\epsilon}\big)^2. \tag{3}
\]
Indeed the unit direction of \(\Pi z_0\) has inner product at least
\(\sqrt{1-\epsilon}\) with \(z_0\). Cauchy–Schwarz bounds the
orthogonal components. The difference before squaring is positive here.

For any nonzero input square \(z=x^2\), choose a uniform \(j\), prepare
a uniform \(u\bmod p\), and query the clean phase
\(F(z(Qu)^2\bmod p,j)\), overriding the label at \(u=0\).
This equals \(f_j(xu)\) without knowing \(x\). After the Fourier
transform, a mode \(w\) appears at \(\omega=xw\bmod p\) with probability
\(|\widehat f_j(w)|^2\). We give sets \(\mathcal B\) on which \(\omega\)
can always be decoded. Write \(c=\omega^2z^{-1}\bmod p\). Whenever a
proposed lift \(c+hp=s^2\) is an ordinary square with \(p\nmid s\),
return \(\omega s^{-1}\bmod p\) after verifying by squaring. Zero
input is immediate.

### Direct decoder for \(Q<2^{64}\)

Set \(D=2^{32}\), \(R=2^{136}\) and
\(\mathcal B=\{w:0<|w|\le QD+R\}\).
For nonzero centered \(r\), a geometric sum gives
\[
 \widehat C(r)=\frac{-i}{p}\frac{\cos(\pi r/p)-(-1)^r}{\sin(\pi r/p)},
 \qquad |\widehat C(r)|\le1/|r|.
\]
At even \(r\) this is at most \(1/p\) in magnitude.
Truncating \(C\) to \(|r|\le R\) costs squared norm at most \(2/R\).
Since \(\|o\|_\infty\le\sqrt{2D}\|o\|\), the high-frequency loss of
\(Co\) is at most \(4D\|o\|^2/R\). Its zero-frequency loss is at most
\(2D\|o\|^2/p^2\) by the even-frequency bound. Thus
\(\epsilon<2^{-100}\). Equations (2) and (3) give success above
89.998%. Each retained \(w\) has \(0<w^2<p\), so use \(h=0\).

### Two lifts for \(Q\ge2^{64}\)

Put \(D=2^{25}\), \(\lambda=(p+1)/Q\ge2^{30}\) and use
\[
 \mathcal B=\{Qk+r:0<|k|\le D,\ r=0,\pm1\}.
\]
These frequencies are distinct, nonzero and centered. Retain just
the two frequencies \(\pm1\) of \(C\) in a function \(T_1\).
The translates of the support of \(o\) by \(1,-1\) are disjoint,
so \(\|T_1o\|^2=\|T_1\|^2\|o\|^2\). At every nonzero \(Qk\)
with \(|k|\le2D\), \(|\widehat{CT_1}(Qk)|\le2/(Q-1)\).
The sum of absolute Fourier coefficients of \(|o|^2\) is at most
\((\sum|\widehat o|)^2\le2D\|o\|^2\). Expanding the squared error,
using \(\widehat{CT_1}(0)=\|T_1\|^2\), gives
\[
 \|(C-T_1)o\|^2\le
 (1-2|\widehat C(1)|^2+8D/(Q-1))\|o\|^2<0.190\|o\|^2 .
\]
Here \(|\widehat C(1)|=\cot(\pi/(2p))/p\ge
(2/\pi)(1-\pi^2/(8p^2))\). Equations (2) and (3) now give a recovery
probability above 50.99%.

* If \(Q\le\sqrt p\), then \(w^2=c+hp\) with
  \(0\le h<D^2+2<Q\). Since \(p\equiv-1\bmod Q\),
  \(h\equiv c-r^2\bmod Q\). Try the two least nonnegative residues
  \(c\bmod Q\) and \((c-1)\bmod Q\).
* For \(Q>\sqrt p\), first replace \(\omega\) by
  \(\lambda\omega\bmod p\) and recompute \(c\). The corresponding
  integer frequency is \(k+\lambda r\), nonzero and of magnitude
  below \(\sqrt p+1+D\). Its square is below \(2p\), so try \(h=0,1\).

## A Jacobi label

If the sole extra label is \(\chi(t)=(t/n)\), then \(\chi(-1)=-1\).
Of a nontrivial CRT square root of unity and its negative, exactly one
has Jacobi symbol \(+1\). Multiplication by this root preserves both
inputs, including on nonunits. The [original CRT rounding bound](erased_bits.md#composite-inputs)
therefore still applies, with the signs of the two factors interchanged
if necessary. On a prime let \(x\) denote the unique root of \(z\ne0\)
with \(\chi(x)=1\). Querying \(F(zu^2,\chi(u))\) evaluates \(g(xu)\)
directly. The [square-only Fourier decoder](readout_root.md) gives
the same 89.998% recovery guarantee.

## Independent checks

The [replay](side_bit.py) uses \(L=(n+1)/16\). The positive control
computes \(r=z^{(n+1)/4}\bmod n\), replacing \(r\) by \(-r\) when
its bit disagrees with the supplied one. It takes the sign from the
half-circle starting at \(-1/8\) turn. On primes this exactly reproduces
the asymmetric profile of the actual input. Three small cases exercise
the three decoders separately, using \(D=16\), \(R=64\) in direct mode,
and the stated three translates in both lift modes. These reduced
parameters test the arithmetic of the decoders on small moduli.

| Prime | Bit | Changed signs | Decoder | Recovered square root of 2 |
| ---: | ---: | ---: | --- | ---: |
| 22,783 | 0 | 96.875% | Direct | 99.4659% |
| 39,679 | 6 | 96.875% | Two residue lifts | 88.5316% |
| 58,111 | 7 | 96.875% | Scale then lift | 90.2949% |

At each prime the code checks the phase table against direct orientation
of the two possible roots. A 160-bit interval Fourier transform evaluates
both labels. Every protected mode decoded correctly, including 180 and
8 cases with nonzero lifts in the last two examples, respectively.

For composites \(167\cdot233,\ 157\cdot331,\ 337\cdot463\), the code
checks uniformity of the folded discrete map over all \(2n\) input
pairs. The power control changed signs on 49.986% to 49.999% of pairs.
A separate control uses the product of the two CRT cosine signs,
flipping one label on square residues divisible by 17. Its inputs
were checked for consistency on every square and bit. It reached
64.578% to 64.656%. Prefix sums counted 2,126,940,744 shifted pairs
per common method across the six inputs. The first run took 6.42 seconds
on one low-priority CPU thread, with no GPU use. [Full counts](side_bit.json)

    rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B side_bit.py
