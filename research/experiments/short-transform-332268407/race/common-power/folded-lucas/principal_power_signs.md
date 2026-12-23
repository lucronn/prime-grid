# Can early powers reveal the size of their image?

For a prime \(N=1+k2^m\), the map \(a\mapsto a^{2^L}\) on units
has exactly \((N-1)/2^L\) possible outputs when \(L\le m\).
Many composites have a much larger image relative to their modulus.
Two ways to observe this difference give little leverage under the
assumptions below. A classifier using four Jacobi signs scored at most
**50.5443%** on an exact small control. A separate rough-factor model
bounds rejection by pairwise collisions among 3,019 random bases at
**0.503%**, even with all early powers provided for free.

[Deterministic replay](principal_power_signs.py) ·
[Multiplicative checkpoints](principal_checkpoints.md)

## Exact small control

Draw two independent uniform units modulo \(N\). Set \(Y_i=a_i^{16}\).
Read the Jacobi signs of \(Y_1-1,Y_1-3,Y_2-5,Y_1-Y_2\).
Replace each zero independently by a fair sign to study sign information.
Record the probability of a nonunit difference separately.

| Modulus | Ordered image pairs | Total variation to four fair bits | \(\Pr(\gcd(Y_1-Y_2,N)>1)\) |
|---|---:|---:|---:|
| 65,537 | 16,777,216 | 0.0109891444 | \(1/4096\) |
| \(8191\cdot127=1,040,257\) | 66,556,260,225 | 0.0003488575 | \(4157/257985\) |

Each value in the image has the same number of preimages by the
homomorphism property. Count ordered pairs in each prime field. For the
composite, combine the two histograms by multiplying corresponding
Jacobi signs under the Chinese remainder theorem. The replay checks
that procedure against direct FLINT Jacobi evaluation on all 13,225
image pairs modulo \(41\cdot47\). It also checks each collision
probability against the product of local no-collision probabilities.
The event includes \(Y_1=Y_2\bmod N\), which gives gcd \(N\).

The two laws have total variation \(648246809010145/59553533543841792\).
With equal prior probabilities and only the four signs visible, the
optimal accuracy is \((1+\mathrm{TV})/2=0.50544255538\).
The size estimates below follow from separate calculations.

## A bound for a fixed list of pairings

Let \(N\) be odd. Fix a prime \(q\mid N\) of odd multiplicity.
For independent uniform units \(a_i\bmod N\), let \(Y_i=a_i^{2^L}\).
Write
\[
 D=\gcd(2^L,q-1),\qquad H=(q-1)/D .
\]
Modulo \(q\), each \(Y_i\) is uniform on a subgroup of size \(H\).
Observe \(T\) predetermined Jacobi signs of
\[
 Y_i-c,\qquad Y_i-cY_j\quad(i<j).
\]
Coefficients are nonzero modulo \(q\), distinct for the same single
index or ordered pair. Randomize zeros as in the control.

Every nonempty product of signs has absolute expectation at most
\[
 \epsilon=\frac{(TD-1)\sqrt q+1}{q-1}+\frac{\binom T2}{H}.
\]
Indeed, after averaging the independent coins, a product containing
a zero contributes zero. CRT factors the expectation over prime powers.
The selected component at \(q\) equals the Legendre symbol of the
product, and the other components have absolute expectation at most one.

Choose an incident variable \(Y_i\) in the selected forms and fix the
other inputs modulo \(q\). The \(d\ge1\) incident forms are affine
in \(Y_i\) with nonzero roots. Two such roots from the same index
pair are distinct. Roots depending on different other variables
coincide with probability at most \(1/H\), also valid for a constant
and a variable root. Thus the exceptional probability is at most
\(\binom d2/H\). Otherwise substitute \(Y_i=u^D\) with uniform
\(u\in\mathbf F_q^\times\). The product of the incident forms has
\(dD\) distinct roots over the algebraic closure since \(q\nmid D\).
The quadratic Weil character-sum bound gives \((dD-1)\sqrt q\) over
the full field. Removing zero costs at most one.

By Parseval on the sign cube and Cauchy–Schwarz, total variation to
uniform is at most \(\sqrt{2^T-1}\,\epsilon/2\).
For \(T=3000,\ L\le3000,\ q\ge2^{10000}\) this is below \(2^{-489}\).
The same bound applies separately to a prime and to a composite
satisfying the factor and coefficient conditions. The distance between
their sign distributions is at most the sum of their bounds.

## Related inputs and adaptive polynomial queries

A conditional extension allows reuse of intermediate values. On every
path of a depth-\(T\) binary decision tree, let each observation be the
randomized Jacobi sign of a polynomial of degree at most \(2^L\) in
the original independent uniform units. Require that **every nonempty
subset product on that path** is nonzero and is not a constant times
a square over \(\mathbf F_q\). This condition needs separate justification
for each proposed construction. Put \(R=T2^L<q\).

Factor such a product as \(AB^2\) with \(A\) nonconstant and squarefree.
Choose a variable \(x\) occurring in \(A\). Over the function field of
the other variables the polynomial in \(x\) is separable since its
degree is below the characteristic and the distinct factors involving
\(x\) stay coprime. The resultant of \(A\) and its \(x\)-derivative is
nonzero of total degree at most \(2R^2\) in the other variables.
Schwartz–Zippel bounds exceptional specializations by \(2R^2/(q-1)\).
The same argument charges \(B=0\) at most \(R/(q-1)\).
Apply the preceding univariate estimate to \(A\) on good specializations.
The parity bias is at most
\[
 \eta=\frac{(R-1)\sqrt q+1+2R^2+R}{q-1}.
\]
For a prescribed leaf, evaluate its fixed path of polynomials. Expanding
the indicator of the prescribed word as a product of \(T\) half-sums
gives a probability within \(\eta\) of \(2^{-T}\). Summing over leaves
bounds total variation by \(2^{T-1}\eta\). For \(T=3000,L\le3019\)
and \(q\ge2^{13000}\) this is below \(2^{-470}\).

Both estimates concern observers restricted to the sign transcript.
Access to the input integers, raw bases, full residues, zero locations
or deliberately constructed square identities can change the problem.
The estimates assume the stated large factor exists.

## How often does a gcd help?

For this calculation assume a distribution of candidates with no prime
factor at most \(B=2^b\), and \(\Pr(q\mid N)\le1/q\) for each prime
\(q>B\). This is a rough-factor heuristic for the campaign. The actual
finite list of multipliers need not have those marginal probabilities.

Write \(q=1+2^s h\) with \(h\) odd. For two independent uniform unit
bases the local collision probability is \(1/H\le1/h\) for any depth.
A comparison to a fixed constant or to a fixed unit times another
independent output also costs at most \(1/h\). A union bound on the
probability of a nonunit difference gives
\[
 \sum_{q>B}\frac1{qh}
 \le \frac{(b-1)/2+\pi^2/4}{2^b}.
\]
To see this, replace \(1/q\) by \(2^{-s}/h\) and allow every odd
\(h\) satisfying the size restriction. For \(1\le s<b\), convexity
of \(x^{-2}\) bounds the sum of \(h^{-2}\) over odd \(h>2^{b-s}\)
by half the integral from \(2^{b-s}\) to infinity. Each such \(s\)
contributes at most \(1/(2B)\). For \(s\ge b\) use
\(\sum_{h\ \mathrm{odd}}h^{-2}=\pi^2/8\) and sum the geometric tail.

At \(b=34\) a single comparison costs less than \(1.10405\cdot10^{-9}\)
in probability. Multiplying by \(\binom{3019}2\) gives less than
0.00503. The replay checks both estimates using \(\pi<355/113\)
and the sign bounds using exact rational arithmetic. Collisions between
related bases or after adding odd factors to the powering exponent,
as in Pollard's \(p-1\) method, require a separate analysis.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B principal_power_signs.py
~~~
