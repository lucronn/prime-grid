# Sharing a square with a freely chosen second candidate

## Result · December 23, 2026

Fix a pair of bases from the same five-field core, a signed relative
rotation and a common operation \(x\mapsto ax^2,\ a\in\{1,3\}\).
Fewer than **\(2^{96N+1}\)** full input arrays admit both a shared
input and a shared output under these conditions. At alignment the
bound is **\(2^{40N}\)**. A single candidate has more than
\(2^{158N}\) possible residue values. The second residue may be
chosen after seeing the first.

This gives a probability bound under the
[randomized endpoint control](gfn_family_power.md#what-follows-from-preserving-the-endpoint-alone).
The actual computation uses literal three and its later deterministic
states could occupy an exceptional set. A second result below bounds
certain consecutive transitions on that actual path. The discovery
budget gets zero savings from these bounds.

## Eliminate both carries

Use the [same representation](gfn_family_triples.md#three-carry-equations).
In the cyclotomic integer ring \(R=\mathbb Z[J]/(J^N+1)\),
\(N=2^{21}\), write \(C_\ell=d_\ell S,\ D_\ell=J-C_\ell\),
\(P_\ell=C_\ell^N+1\). The common core \(S>2^{149}\) is the product
of five distinct primes greater than three. Distinct even multipliers
lie between 458 and 638, with \(2^{158}<C_\ell<2^{159}\).
The input X and output Z have coefficient sup norms at most
\(c=\min(C_i,C_j)\). In anchor lane j they represent
\(d_j X(C_j)\) and \(d_j Z(C_j)\) modulo \(P_j\).
Rotate the peer input by r and output by s, allowing signs. Put
\(b=J^{s-2r},\ \delta=d_i-d_j,\ \theta=bD_j-D_i\). Then

\[
 S bZ-aJX^2=D_iQ_i,\qquad SZ-aJX^2=D_jQ_j.
\]

Reducing modulo S gives \(Q_i\equiv Q_j\) since J is a unit.
Multiply the equations by \(D_j,D_i\) respectively and subtract.
With \(V=(Q_i-Q_j)/S\in R\) this gives

\[
                 D_iD_j V=\theta Z-a\delta JX^2.                 \tag{1}
\]

For every array U, multiplication by \(D_\ell\) increases its sup norm
by a factor at least \(C_\ell-1\). Multiplication by \(\theta\) gives
a factor at least \(|\delta|S-2\), by the reverse triangle inequality
on \((C_i-bC_j)U+(b-1)JU\). Consequently

\[
 \|V\|_\infty\le
 \frac{(C_i+C_j+2)c+3|\delta|Nc^2}{(C_i-1)(C_j-1)}
 <2^{31}.
\]

There are fewer than \(2^{32N}\) choices of V. Each conjugate of
\(\theta\) has magnitude below \(2^{160}\). Every class modulo
\((\theta)\) has fewer than \(2^{11N}\) lifts to the digit box.
Indeed differences within a class have the form \(\theta U\), with
\(\|U\|_\infty\le2c/(|\delta|S-2)<639\), giving at most 1,277
choices per coefficient relative to one lift.

The ideals \((D_i),(D_j)\) are coprime. Modulo \(D_j\), \(D_i\)
maps to \(-\delta S\), a unit modulo \(P_j\). Each prime divisor
of \(P_j\) is odd, coprime to S and at least \(2N+1\) by the order
of \(C_j\). It follows that \(\theta\) is coprime to \(D_iD_j\),
since b is a unit.

## Count possible inputs

Fix V. For a prime ideal over \((\theta)\), let e be its multiplicity,
q its residue field size, v its additive valuation and \(h=v(a\delta)\).
By (1) count solutions of \(a\delta JX^2\equiv-D_iD_jV\) modulo its
e-th power. Write \(\mathcal N\) for absolute norm.

**If V vanishes**, the condition is \(2v(X)+h\ge e\).
There are at most \(q^{(e+h)/2}\) classes locally. By the Chinese
remainder theorem the number of classes modulo \((\theta)\) is at most
\(\sqrt{\mathcal N(\theta)\mathcal N(a\delta)}<2^{85N}\), since
\(|a\delta|\le540<2^{10}\). Including all lifts gives fewer than
\(2^{96N}\) input arrays.

**If V is nonzero**, put \(w=v(V)\). When \(w\ge e\), the same
local bound is at most \(q^{(w+h)/2}\). Otherwise a solution y
requires \(h+2v(y)=w\). Every other solution x satisfies

\[
 v(x-y)+v(x+y)\ge e-h,\qquad
 \min(v(x-y),v(x+y))\le v(2)+v(y).
\]

Hence x lies in one of two classes centered on \(\pm y\) to
precision at least \(e-h-v(2)-v(y)\). Even if this is nonpositive,
the count is at most \(2q^{v(2)+(w+h)/2}\).

There is a single prime ideal over two, from
\(J^N+1=(J+1)^N\) modulo two. In any odd residue field J has order
\(2N\), so \(q\ge2N+1>2^{22}\). There are fewer than
\(1+160N/22\) distinct prime ideals dividing \((\theta)\).
Parseval and the arithmetic-geometric mean inequality give
\(\mathcal N(V)\le(\sqrt N\|V\|_\infty)^N<2^{41.5N}\).
Multiplying the local counts gives fewer than

\[
 2^{1+160N/22}\,2^N\sqrt{\mathcal N(V)\mathcal N(a\delta)}
 <2^{35N}
\]

classes for each V. Including the lifts and all nonzero V gives
fewer than \(2^{78N}\) inputs. Adding the zero case gives
\(2^{96N+1}\) as a strict upper bound.

**If \(b=1\)**, the common left side equals \(D_iD_j H\) for some
integral H by coprimality. Then \(V=\delta H\) and

\[
 \|H\|_\infty\le(Sc+3Nc^2)/(c-1)^2<3N+2,\qquad
 X^2\equiv-JH/a\pmod S .
\]

Each coefficient of H has fewer than \(2^{24}\) choices. Modulo each
prime in S the polynomial \(J^N+1\) is separable, giving at most N
field factors and at most \(2^N\) square roots. Each X coefficient
has at most 1,277 lifts from its class modulo S. This gives fewer
than \(2^{(24+5+11)N}\) possibilities. The
[known shared pair](gfn_family_triples.md#checks-and-the-two-lane-exception)
with \(d_i=500,\ d_j=490\) has \(H=-J^{-1}\)
and \(V=10J^{N-1}\). Even the aligned case permits nonzero V.

## Application to a randomized witness

Suppose an anchor on the [published core](gfn_family_power.py)
is prime.
At every positive strict binary prefix t of \(G=S^{N-2}\), the
endpoint-preserving witness \(z=3v^{2W_j}\) with uniform nonzero v
gives \(z^t\) uniform on more than \(2^{149(N-4)}\) values by the
[verified prefix bound](gfn_family_power.md#what-follows-from-preserving-the-endpoint-alone).
Inspect the pure square from \(z^t\) to \(z^{2t}\), prior to any
multiply by z. If the operations are fused, the claim covers steps
followed by bit zero. Every legal X determines one anchor value.
Allow fewer than \(2^{29}\) prefixes, at most 60 same-core peers,
all \(2N=2^{22}\) rotations b, and arbitrary peer residues. A union
bound on any shared full transition gives probability below

\[
  2^{96N+1+29+6+22-149(N-4)}=2^{-111\,148\,402}.
\]

This permits adaptive peer selection, arbitrary legal digit
encodings and dependence between prefixes.
Six identical field planes in the same orientation at each end
suffice to force equality of both arrays by the
[digit bound](gfn_family_power.md#when-can-the-actual-data-be-reused).
Partial planes and arithmetic acting on distinct inputs remain open.

## Four consecutive zero differences on the literal path

Suppose the anchor passes the full test, with literal-three positive
prefixes in the common power. Consider a run of transitions all having
\(V=0\). If the first has \(b=1\), or more generally if its fraction
\(\alpha=\delta JX/\theta\) lies in R, **every transition in that run
aligns and there are at most four**. The peer, rotations and legal
anchor encoding may change at each join. The condition on the first
fraction matters.

First, an aligned gate with \(V=0\) gives \(SZ=aJX^2\). Separability
at each prime dividing S forces \(S\mid X\), so \(\alpha=JX/S\)
is integral. Conversely if \(\alpha\) is integral, (1) gives
\(\delta JZ=\theta W\) with \(W=a\alpha^2\). Both \(\alpha,W\)
have coefficient bounds \( |\delta|c/(|\delta|S-2)<639\).
Modulo \(D_j\), \(\theta\equiv\delta S\), so the fractions represent
the anchor input and output.

To see why integrality forces alignment, write
\(\theta=\delta S+(b-1)D_j\). Since \(D_j\) is a unit modulo
\(\delta\), \(Y=(b-1)\alpha/\delta\) lies in R. Then

\[
 X=Y+S J^{-1}(\alpha-d_jY),\qquad
 \|\alpha-d_jY\|_\infty\le\min(d_i,d_j).
\]

The bound follows from \(\|Y\|_\infty\le638\), the digit cap
and integrality. At every coordinate with \(Y_k\ne0\) and
\(\delta>0\), \(\alpha_k\) is zero or has the sign of \(Y_k\).
Thus \(|\alpha_k+\delta Y_k|>|\alpha_k|\).
When \(\delta<0\), \(\alpha_k\) has that sign and
\(|\alpha_k|\ge|\delta Y_k|\), giving strict decrease.
Other coordinates stay fixed. Since \(b\alpha=\alpha+\delta Y\)
is a signed permutation, Y must vanish. The anchor is nonzero
and R is a domain, so \(b=1\).

Now take the next input \(X'\). Evaluation at \(C_j\) gives
\(X'=S J^{-1}W+D_j Q\) with \(\|Q\|_\infty\le2\), since
\((C_j+638S)/(C_j-1)<3\). Use primes on the symbols of the new
gate and put \(\Delta'=d_{i'}-b'd_j,\ \eta'=b'-1\). Then

\[
 \Delta'X'=\theta'(J^{-1}W-d_jQ)+L,\qquad
 L=-\eta'W+\delta'JQ.
\]

Since \(V'=0\), (1) implies \(\theta'\mid a'\delta'JL^2\).
But \(\|L\|_\infty\le2\cdot638+180\cdot2=1636\).
The multiple has sup norm below \(2^{52}<|\delta'|S-2\),
forcing \(L=0\). Thus \(\delta'JX'=\theta'W\), so the next
fraction is W. Integrality propagates and the alignment argument
applies again.

The [passing-lane order bound](gfn_family_power.md#how-much-can-a-branching-exponent-plan-save)
excludes zero and signed monomials. Under
\(\alpha\mapsto a\alpha^2\), Parseval gives
\(\|\alpha_{\rm next}\|_2\ge\|\alpha\|_2^2\).
If the initial squared norm is at least three then five updates
give norm at least \(3^{16}>638\sqrt N\). Otherwise the initial
array has two signed terms, so after five updates at most 33
terms occur, and \(2^{16}>638\sqrt{33}\) gives the contradiction.
This leaves open runs beginning with a nonintegral fraction and
runs involving nonzero V.

## Reproduction

Run [the replay](gfn_family_pairs_bound.py) with assertions enabled
in the pinned offline environment.

~~~sh
nice -n 19 python -B gfn_family_pairs_bound.py
~~~

The replay checked the physical inequalities and the sparse example.
For \(N=2,S=5\), it enumerated 63,280 Gaussian residue classes across
the chosen pairs, rotations and multipliers. Direct evaluations of
both individual updates gave 100 aligned and 164 rotated nonzero
input-output cases. Of those, 96 had zero V and 168 had nonzero V.
The carry equation held in all 264. The sign comparison also passed
5,650 coordinate checks. These small controls test the identities
and local counts. The physical size arguments use the stated
large N and S. The one low-priority M4 run used 1.05 CPU seconds,
1.31 seconds elapsed and 80,166,912 peak resident bytes, including
imports. A second check grouped physical pairs of residues
\((d_jZ(C_j),d_iZ(C_i))\) and looked up the squares of the two
physical inputs after undoing the output rotation. By inverse
rotation index 0 through 3 it gave 100, 64, 28 and 72 hits,
using 0.90 M4 CPU seconds including a constants check. No GPU,
Colab or reserved outcomes.
