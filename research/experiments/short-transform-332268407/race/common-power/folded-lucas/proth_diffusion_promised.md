# How much order can a short power certificate force?

Even granting arbitrary supplied intermediate residues and 64 low
bits of their discrete logarithms, a certificate using only the
cyclic group relations below needs **332,192,663 binary products**
to force the full Proth power of two. A more permissive version
with free shifts by powers of two marked bases needs at least
128,507,681. These count products on a successful transcript.
Early rejection of composites remains an opening.
[Replay](proth_diffusion_promised.py)

## What would fit in one year?

Use the [updated population and planning model](proth_diffusion_cm.md).
The candidate is \(N=1+h2^m,\ m=332192807,\ 0<h<2^{28}\).
At 2,256,001 seconds per 332,192,808 squarings, one 365-day T4
budget buys about 4,643,629,321 products at the same rate. The
3,802,347 modeled attempts for 50% would allow **1,221 products
each** before independent confirmation.

| Required order information | Ordinary product lower bound | With free shifts | T4-years if every attempt pays the shifted bound |
|---|---:|---:|---:|
| \(2^m\) divides the order | 332,192,663 | 128,507,681 | 105,226 |
| Order \(>\sqrt N\) | 166,096,246 | 64,253,748 | 52,613 |
| Order \(>N^{1/3}\) | 110,730,774 | 42,835,770 | 35,075 |

For the last two rows grant the whole odd part of \(N-1\) for free.
An order at most \(h2^J\) can exceed those thresholds only if
\(2J>m-\log_2 h\) or \(3J>m-2\log_2 h\), respectively. Thus the
required \(J\) values are at least 166,096,390 and 110,730,918.
The cube-root row allows methods with a separate split argument.
These cost extrapolations assume equal per-candidate chain length
and a separate calculation per candidate. The algebraic results
bound the information from relations alone.

### An operating target for a cheaper filter

Across all 4,798,585 eligible labels, a filter using **750 products
per candidate** at the planning rate would leave room for two full
Proth attempts, one independent replay and 326,741 seconds of
additional work. Including that slack the filter budget is 5.16
seconds per label. Here is a sufficient performance target.

* Assume independent retained-prime events across labels, each of
  probability at least \(0.81/5486000\). This corresponds to 81%
  retention at the rounded-down modeled prime rate.
* If \(F\) counts retained composites, require
  \(\mathbb E\binom F2\le1/200\). For example independent false
  positives of total mean at most 0.10 would suffice.

Uniformly shuffle the finalists with fresh randomness and test up
to two. If at least one prime survived, designate any one before the
shuffle. Each pair of composites precedes it with probability \(1/3\).
The union bound gives a modeled success floor
\[
 1-(1-0.81/5486000)^{4798585}-1/600>0.50595 .
\]
This is a target for a [partial-root screen](proth_root_budget.md)
or another filter. Finding a producer with those rates is open.

## The ordinary relation model

Fix a successful run on a prime. Write its unit group additively
as \(C_{h'}\times C_{2^M}\), where \(h'\) denotes the odd part of
\(h\), \(M=m+v_2(h)\), and \(C_a\) denotes a cyclic group of
order \(a\). Supply any number of labels in this group. The proof
can depend on the following evidence.

* Count one product for a relation \(xy=z\), allowing signs,
  inverses and repeated labels. This includes implicit equations
  between promised states and shared computations with many outputs.
* Identify equal labels for free, including inversions and
  multiplication by \(-1\). Allow up to \(2^{78}\) failed equality
  tests, even between signed products with up to three occurrences
  altogether.
* Supply each label's full odd component and its discrete logarithm
  modulo \(2^{64}\) on the power-of-two component. Normalize one
  distinguished nonsquare, such as 3, to have log 1 there. Allow
  adaptive choices based on all these observations.

For \(t\) products and \(M>J=t+144\), the same observations occur
in \(C_{h'}\times C_{2^J}\). In fact any intermediate size between
\(J\) and \(M\) works. This is an abstract cyclic-group realization.
It preserves the distinguished element, signs and order tests
expressible by those relations. It allows replacing the other
supplied residues by values with the same recorded observations.

Thus the transcript alone cannot force a larger order even by
combining many proposed elements. A proof exploiting actual residue
digits, field addition, additional fixed constants with externally
known arithmetic, relations among different prime factors or
restrictions on which factor sizes can occur has more information.
This argument supplies no composite divisor of a prime input.
It complements the [random-seed producer bound](construction_witness.md)
and the [3-primary class calculation](../class-build/proof.md).

## A determinant lemma at 2

Every nonsingular integer \(r\times r\) matrix with row absolute
sums at most three has
\[
                           v_2(\det A)\le r.                    \tag{1}
\]
A row with a lone entry of magnitude three can be divided by three.
For rows with entries of magnitudes two and one, join the corresponding
columns by an edge. Include isolated columns as vertices. A component
cannot have more edges than vertices by row independence.

A component with equally many edges and vertices is unicyclic.
Its rows involve only its own columns, hence its determinant factors
out. Leaf elimination leaves a cycle with at most two nonzero
permutation terms, also for a pair of parallel edges. Each term
has size at most \(2^e\) for \(e\) edges and at most one can reach
that value, since choosing every doubled entry fixes every choice.
The nonzero determinant has magnitude below \(2^{e+1}\), giving
valuation at most \(e\). Remove all these components.

Every remaining component is a tree. For a tree with \(e\) edges,
the signed maximal minors of its \(e\) rows form a column vector
indexed by the omitted vertex. Each minor is a single product
as leaf elimination towards the omitted vertex forces every choice.
After scaling by \(2^{-e}\), at most one coordinate has magnitude
one, and all others have magnitude at most \(1/2\). This holds
also for an isolated vertex, with empty minor one.

Expand the determinant along the tree rows. Exactly one column in
each tree must be left for the remaining rows. Equivalently contract
each remaining row against the signed minor vector of each tree,
then take the determinant of that smaller matrix, up to overall
sign. Using the scaled vectors pulls out \(2^{\sum e}\).
Every contracted row has Euclidean norm at most two. A singleton
entry has magnitude at most two. For three distinct unit entries
in one tree, the sum of absolute contributions is at most
\(1+1/2+1/2\). In two trees the squared norm is at most
\((1+1/2)^2+1\), and in three it is at most three. Fewer entries
satisfy the same bounds. Hadamard's inequality now gives at most
one further bit per remaining row, proving (1).
The signed triangle with determinant nine illustrates why absolute
determinant and its 2-part need separate arguments.

## Preserving failed equalities as well as successes

Keep the odd component unchanged. Use additive logs on \(C_{2^M}\),
with \(-1\) represented by \(H=2^{M-1}\). Collapse free signed
identifications by substitution along a spanning forest. A cycle
that forces twice its representative to equal 0 or \(H\) fixes
that representative to one of four quarter-period values on the
actual run. Transfer this choice by replacing \(2^M\) with \(2^J\).
The remaining equalities have the form
\[
                  R X=c2^{M-s}\pmod {2^M},\qquad s=2 .
\]
The rank is at most \(t\), and every row has absolute sum at most
three. An inequality whose odd components already differ is
automatically preserved. Each other inequality has a similar row
with a different right side allowed.

The following transfer works more generally. Suppose every
nonzero full-rank minor of \(R\), and of \(R\) with any one
inequality row appended, has valuation at most \(D\). Preserve
\(b\) low bits and at most \(B\) inequalities. It suffices that
\[
 J\ge D+b+\max\bigl(s,\lceil\log_2(B+1)\rceil\bigr).           \tag{2}
\]

Take integral Smith form \(URV\) and put \(X=VY\). Each nonzero
diagonal entry has valuation at most \(D\), since their product
divides every nonzero maximal minor. Thus the pivot coordinates
of \(Y\) are divisible by \(2^{M-s-D}\). Divide them by
\(2^{M-J}\). This transfers their equations to modulus \(2^J\)
and preserves the low \(b\) bits, all zero on these coordinates.
A zero row stays valid. Inequalities with zero free part transfer
by the same exact scaling.

For the free coordinates choose independent uniform lifts of their
old low \(b\) bits to the smaller modulus. An inequality row with
nonzero free part has some free coefficient of valuation at most
\(D\) after multiplication by \(V\). Otherwise each augmented
maximal minor would be divisible by \(2^{D+1}\), since every such
minor must use a free column. Unimodular column changes preserve
the ideal generated by minors, giving a contradiction. Conditioning
on the other coordinates, the chance of this inequality becoming
an equality is at most \(2^{D+b-J}\). By (2) a simultaneous choice
exists. Undo the coordinate change. The marked nonsquare has
log \(w=1\bmod 2^b\), so multiply all new logs by \(w^{-1}\)
modulo \(2^J\) to restore log 1. This automorphism preserves the
sign and low bits for \(b\ge1\).

In the ordinary model (1) gives \(D=t+1\) including the appended
row. Taking \(b=64,\ B=2^{78}\) yields \(J=t+144\).

## Free shifts by powers of two marked bases

Allow two extra symbolic base logs \(y\), for instance those of
2 and 3. Grant a factor formed from their powers, with each
exponent of magnitude at most \(2^{40}\), on every product,
comparison and free identification. Count at most \(2^{78}\)
free identifications and \(2^{78}\) inequalities separately.
The marked nonsquare is normalized as before. The other base
retains its recorded observations, including its low log bits.
A field identity such as \(2=1+1\) uses additional information.

Signed free identifications now have the form
\(x_i=\pm x_j+c y+\epsilon H\), with a zero vertex for constants.
Substitution along a forest accumulates shift coefficients of
magnitude at most \(2^{118}\). After substitution in any row,
their magnitudes are below \(2^{120}\). Each residual free
identification involves either no ordinary representative or
twice one representative.

For each doubled representative \(v_i\) keep one such relation.
Lift the remaining logs to integers modulo \(2^{M+1}\) and pick
\(\sigma_i\bmod4\) from the original solution so that
\[
             2v_i=\sigma_i H-D_i y\pmod {2^{M+1}} .
\]
Let \(z\) contain the other ordinary representatives. Doubling
a remaining test \(r z+u v+c y=\delta H\) and substituting gives
the equivalent test
\[
       2r z+(2c-uD)y=(2\delta-u\sigma)H\pmod {2^{M+1}}.
\]
The same equivalence holds for inequalities. The ordinary row
has absolute sum at most six, or zero on residual free equations.
Each marked coefficient is below \(2^{123}\) in magnitude.

The augmented rank is at most \(t+3\). For \(t\le2^{29}\),
expand a maximal minor along the at most two marked columns.
There are at most \((t+3)^2\le2^{60}\) terms, each using marked
coefficients with product at most \(2^{246}\). At most \(t+1\)
ordinary rows remain in a nonzero term. Hadamard bounds their
contribution by \(6^{t+1}\). Since \(6^{200}<2^{517}\), use
\[
       D=306+\lceil517(t+1)/200\rceil .
\]
Apply (2) to transfer \(M+1\) bits to \(J+1\) bits with 65 low
bits preserved and \(s=2\). This gives
\(J=449+\lceil517(t+1)/200\rceil\). Recover each \(v_i\) by
dividing the lifted formula by two, retaining 64 low bits.
Restore the forest and then normalize the marked nonsquare.
For \(t=3020\) the ordinary and shifted realizations have
power-of-two components of orders \(2^{3164}\) and \(2^{8259}\),
respectively.

## Checks

The [script](proth_diffusion_promised.py) exhausts the square
matrices through size four up to row signs and permutations,
omitting zero and repeated rows which are singular. Among 639,940
matrices, the counts attaining (1) at sizes one through four are
1, 7, 91 and 1,617. Four tree examples of sizes 3 through 39 attain
equality too. The lift checks cover 78,400 signed comparisons.

Both \(575489=1+281\cdot2^{11}\) and \(143873=1+281\cdot2^9\)
are prime with literal primitive root 3. For that generator and
one other element, take all 12 nonzero signed rows up to overall
sign with absolute sum at most three. Test against both signs
and retain the other element's parity. Both fields realize the
same 13 signatures on the power-of-two components. The replay
matches all 2,048 source components into the smaller field and
also checks all 24 comparisons by ordinary field powering with
a matched odd component for each source. Here (2) gives nine
bits using rank at most two, \(D=3,\ b=1,\ B=24\).

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_promised.py
~~~

The replay used 1.3278 CPU seconds inside the script, 1.64 seconds
elapsed and 28,868,608 bytes peak resident memory on one
low-priority CPU thread. GPU and Colab use was zero.
