# How many inputs fit ten square planes?

At the [parity grid](gfn_discovery_parity_grid.md) field cap, at most
\(2^{-24,534,054}\) of the residues of any 100-million-digit modulus
can have **any** representation meeting the ten-plane centered guard.
Even ten ideal 32-bit planes leave the fraction below \(2^{-3,767,334}\).
The [all-half argument](gfn_packing_floor.md) supplied one hard input.
Here the count covers every integer digit vector, including alternative
carries and uneven digit weights, without specifying a rounding law.

## Scope

Fix \(n=2^{21}\) and a representation in which each \(d\in\mathbb Z^n\)
decodes to at most one residue. Any number of vectors may represent
the same residue. Allow a fixed diagonal \(W\) with positive real
entries \(w_i\), \(M=\max_i w_i\le 2^{200}\), and
\(w_iw_j\ge w_{(i+j)\bmod n}\) for every ordered pair. Positive
integer product weights satisfy this condition. The unweighted case
has \(W=I\). Require the exact coefficients before carry to satisfy

\[
c=W^{-1}((Wd)\star(Wd)),\qquad \max_k |c_k|\le Q,
\]

where \(\star\) denotes multiplication modulo \(X^n+1\). Grant the full
product of the ten primes as half-width \(Q\), including both endpoints.
This grants the parity bit and relaxes the existing \(0.995Q\) limit.
Each extra bit in the table doubles the allowed half-width at every
position. The bound concerns this centered lift. A decoder using
additional state to select a representation, subunit product weights,
or a proof confined to reachable witness powers needs separate analysis.

## Counting proof

Choose \(k\) with \(w_k=M\). Multiplying \(w_iw_{k-i}\ge M\) over
all i, with indices modulo n, gives \((\det W)^2\ge M^n\).
Consequently \(x=Wd/\sqrt M\) ranges over a lattice of covolume at
least one, and \(x\star x=Wc/M\) has every entry bounded by Q.

Evaluate x at the n roots of \(X^n+1\) with normalization \(1/\sqrt n\).
The transform is unitary by orthogonality of these roots. Group each
conjugate pair into one real two-vector \(z_j=\sqrt2(\Re y_j,\Im y_j)\)
using one entry \(y_j\) of the pair. This real transform is orthogonal.
The transformed square has entries \(\sqrt n\,y_j^2\), so

\[
\frac n2\sum_{j=1}^{n/2}\|z_j\|_2^4
  =\|x\star x\|_2^2\le nQ^2 .
\]

Surround each passing d by its unit cube and map the cubes by the
same scaling and orthogonal transform. Their interiors are disjoint
and each volume is at least one. The fourth root of the sum above
defines a norm bounded by the Euclidean norm. Each cube therefore
increases the radius by at most \(\sqrt{nM}/2<2^{110}\). All cubes
fit in the ball of radius \(A=\lfloor(2Q^2)^{1/4}\rfloor+1+2^{110}\).

Polar integration on one pair gives
\(\int_{\mathbb R^2}\exp(-\|z\|_2^4)\,dz=\pi^{3/2}/2\).
Multiplying over pairs and integrating by the fourth power of the
radius gives the following upper bound on the count of vectors.

\[
\mathrm{vol}(A)=
\frac{(\pi^{3/2}/2)^{n/2}A^n}{(n/4)!}
\le \left(\frac{\pi^3 e A^4}{n}\right)^{n/4}
< \left(\frac{85 A^4}{n}\right)^{n/4}.
\]

Here \(m!\ge(m/e)^m\), \(\pi<22/7\) and \(e<68/25\). Set
\(B=\lceil85A^4/n\rceil\). The table rounds the log base two of the
count up to \((n/256)\operatorname{bitlength}(B^{64})\).
A modulus with at least 100 million decimal digits has at least
\(10^{99,999,999}>2^{332,192,806}\) residues. The replay verifies
this lower bound by rounding down after each binary powering step.

## Integer results

Use the largest ten distinct primes \(1\bmod 2^{19}\) below or equal
to each cap. The last row grants the full 320-bit product limit.
The last column is the remaining bit deficit at one fewer extra bit.

| Field cap | Count upper, bits | Deficit, bits | Extra bits required at least | Deficit one below |
| ---: | ---: | ---: | ---: | ---: |
| 1,103,626,241 | 307,658,752 | 24,534,054 | 24 | 416,806 |
| 1,174,929,409 | 308,592,640 | 23,600,166 | 23 | 531,494 |
| \(2^{31}-1\) | 317,710,336 | 14,482,470 | 14 | 850,982 |
| \(2^{32}-1\) | 328,294,400 | 3,898,406 | 4 | 752,678 |
| \(Q=2^{320}\) | 328,425,472 | 3,767,334 | 4 | 621,606 |

The necessary bit counts give no construction at the first passing
width. The [local decoder test](gfn_skip_ten_check.md) treats other
forms of side information under its specified rounding model.

## Replay

The [checker](gfn_discovery_plane_capacity.py) compares two prime
inventories and exhausts four short rings at \(n=4,Q=8\). For
\(Wd=(a,b,c,d)\) put \(D=a^2+b^2+c^2+d^2\) and
\(H=ab+bc+cd-da\). The raw square has energy \(D^2+2H^2\), so
\(D\le2MQ\) bounds every passing input. Among 14,756 vectors in
the enclosing boxes, weights \((1,1,1,1),(1,2,1,2),(1,2,4,8)\)
and \((1,2,2,2)\) admitted 609, 265, 45 and 191 respectively.
Positive wrap changed 13,696 energies. Removing the weights changed
7,810 squares. The rejected weights \((1,1,1,4)\) violate both the
pair condition and the covolume bound.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_discovery_plane_capacity.py
~~~

The single-thread replay used 0.17 CPU seconds, 0.19 elapsed seconds
and peak RSS 20,463,616 bytes.

## Protocol for the actual witness before the large power

The volume estimate permits an exceptional trajectory. Test the
[d = 484 timing point](gfn_discovery_parity_chain.md#t4-protocol-before-allocation)
immediately after 28 warmup steps and before the first timed square.
It represents \(3^{\mathtt{0x15e064a8}}/484\) modulo \(C^n+1\).
Grant arbitrary unweighted signed integer digits and all ten
ideal 32-bit planes with free parity. Predict that the minimum
energy of the possible representations already exceeds the
necessary limit. Check both halves of the digit stream, the
signed boundary between the last and first positions, the
exceptional residue \(-1\) and changes of carry on tiny rings.
Use a single low-priority core and exact integer arithmetic.
Also check the first square analytically over every retained d
in the parity inventory. Failure at a specific square still
allows a fallback, so keep its timing contribution open.

## A required input after 28 warmup steps

**The exact first timed input fails even with ten ideal 32-bit
planes and free parity.** Uniform coverage is unnecessary for
this conclusion. Here the digit weights are all one. The
[physical replay](gfn_discovery_plane_witness.py) uses the
exponent prefix independently enclosed by the [schedule](gfn_discovery_parity_schedule.py).
The two draw tables can change the digits while preserving this
scaled value.

Let \(C=dS\), \(M=C^n+1\), and let J be the signed shift with
\(J^n=-1\). For a digit vector x with square coefficients bounded
by Q, Cauchy–Schwarz on the conjugate-pair energies above gives
\[
 \|x\|_2^2\le\sqrt n\,Q,\quad
 \|x\|_\infty\le n^{1/4}\sqrt Q .
\]
For any two integer vectors x and y evaluating to the same residue,
\(x-y=(C-J)h\) with integral h. Indeed the quotient by \(C-J\)
in \(\mathbb Z[J]/(J^n+1)\) is evaluation modulo M. Consequently
\[
 (C-1)\|h\|_\infty\le\|x\|_\infty+\|y\|_\infty.
\]

At the **initial seed** take y supported at \(n-1\) with value
\(-3S\). The full parity table has \(458\le d\le638\). For
either of the first two field caps the integer checks give
\(256nQ^2<C^4\) and \(638^2Q<9C^2\). Thus both x and y have
magnitude below \(C/4\) and h vanishes. The actual square has
coefficient \(-9S^2\) at \(n-2\), exceeding the allowed magnitude.
This argument covers every retained parity base at both caps.

At the **first timed input** let E be the 29-bit prefix
\(\mathtt{0x15e064a8}\). Each mixed update squares the decoded
power and optionally triples it while retaining the scale \(1/d\).
Compute \(3^E=jM+r\) by direct division. Set \(l=-r\bmod d\),
so that \(X=(r+lM)/d\) is the scaled residue since \(M=1\bmod d\).
Here \(d=484\), \(l=407\), the quotient j has 249,219,387 bits,
and \(0\le X<M-1\). Take the n nonnegative ordinary radix digits
y of X. For any \(Q\le2^{340}\) the carry bound above gives
\(\|h\|_\infty\le2^{20}\). At each position x differs from y
modulo C by the incoming signed carry, including the reversed
sign at zero. Therefore
\[
 E_0=\sum_i \max(0,\min(y_i,C-y_i)-2^{20})^2
 \le\|x\|_2^2,\qquad Q\ge\lceil E_0/\sqrt n\rceil .
\]
The integer ceiling is below \(2^{340}\), so larger Q already
satisfy this necessary inequality. It evaluates to

~~~text
34599617669334799467154412661681683831942918198133938418285031722378308477502990455182435082876572
~~~

| Field cap | Necessary extra bits beyond parity | Minimum divided by width with one fewer bit |
| --- | ---: | ---: |
| 1,103,626,241 | 24 | 1.76911093 |
| 1,174,929,409 | 23 | 1.90066036 |
| \(2^{31}-1\) | 15 | 1.17578102 |
| \(2^{32}-1\) | 5 | 1.10055010 |
| Ideal product \(2^{320}\) | 5 | 1.01240132 |

Re-evaluating the streamed digits modulo
\((2^{61}-1)\cdot1,000,000,007\) gave
1,852,247,025,088,734,787,087,648,855. This also checked
\(dX+(j-l)M=3^E\) against modular powering. SHA-256 for
the low and high halves in increasing position, 20 little-endian
bytes per ordinary digit, respectively

~~~text
82ee0295cdffa7fe594af4b84f2568a8e0866b1f317cd454f239d9c049b3adcb
97bbb48fe00797e31d2410d99eba41d22222766a746f02330086053d6624b480
~~~

The first timed slice is in the warmup portion of the pilot.
The result rules out running the complete trajectory with ten
planes under this guard. It gives no fraction of later steps
needing a fallback. A proof with extra side information or a
different decoding condition would need a new cost comparison.

The small check exhausted 35,122 signed vectors including 64
representations of minus one. Dropping the carry allowance made
846 energy lower bounds false. The full power, division and
2,097,152-digit replay used 20.88 CPU / 21.28 elapsed seconds
on one low-priority M4 core, peak RSS 1,014,300,672 bytes.
Run with the [offline prefix](gfn_discovery_survival.md#reproduction-and-resources)
and argument `gfn_discovery_plane_witness.py`.
