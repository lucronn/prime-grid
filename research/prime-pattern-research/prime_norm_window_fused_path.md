# Fusing the inverse-binomial reader with the finite high path

## Protocol · 2026-12-20

Continue the [finite sparse path](prime_norm_window_sparse_path.md).
Act on the four \(G_d\) inputs and then on their common
source \(H\), charging all carries, clipped intervals and
cancellations before pricing access. Keep the original
guarded panel, timings, proof and independent verification
costs. No production positions, training, holdout, GPU,
cloud or predictive inference.

1. For the inverse of \(x=R(1+R)^3\), derive the
   complete dyadic block of
   \((1+R)^v G(R)\) via one binary transform. Require
   a single carry for a wrapped submask. Compare direct
   binomial weights, a low-bit recursion and independent
   substitution. For \(v=0\) predict just three states
   and \((D/2)\log_2 D\) additions for the whole block.
2. At \(j=L(8w+r)\) predict at most four length-\(L\)
   intervals per high block of \(G_d\), or eight endpoints
   of the common prefix. Try the raw and prefix inputs of
   \(H\) after restoring the common high multiplier. Test
   unshifted and wrapped intervals, omitted Jacobian,
   wrong sign on a shift, missing carry, missing common
   multiplier and union in place of XOR.
3. For the masked coefficient prove a finite first-hit
   bound on each live source residue. Predict exact
   support by a union of low-bit submask tests if targets
   are well separated. Inject individual source monomials,
   including prefix differences, and verify against the
   actual finite coefficient. Seek counterexamples without
   the gap. Charge this as a bound on expanding the
   functional on its indicated inputs.

Use exact binary arithmetic and an offline low-priority
M4 thread. Check the width-4,096 signed example at \(M=4\),
all high addresses with even \(i\), the earlier tagged
panels including duplicate requests, and artificial masks
through degree 4,095 on dyadic blocks through 64 where
possible. Check low transforms for all dyadic sizes through
64 with the integer powers in a full residue system.
Reject a failed identity or missed negative control.

## Result

The inverse-binomial factor and the sparse path can be
evaluated together. A block of \(D\) sections uses
\((D/2)\log_2D\) word additions and at most \(D-1\)
unit shifts before the output factors. A single sparse
step needs at most four intervals per block, independent
of the number of trailing zero bits in the target.

I also get the exact set of live residue classes after
every requested slot is added. On the guarded draw,
except with probability below \(2^{-171999938}\),
every nonempty merged binary query has at least
\(2^{16038682}\) distinct point weights on the original
common input \(H\). An interval reader valid on arbitrary
\(H\) needs at least \(2^{16038680}\) interval parities.
Both statements concern the finite requested coefficient.
The cost of exploiting the special dependencies among
coefficients of the actual \(H\) is still open.

## The block transform

Write \(x=R(1+R)^3=qA(q)^8\) with \(A\) the
triangular series. The [previous inverse](prime_norm_window_sparse_path.md)
gives
\[
 [x^n](1+R(x))^v G(R(x))=
       [R^n](1+R)^{v-3n-1}G(R).
\]
Take \(D\) dyadic and \(0\le a<D\). Here \(v\) can
be any integer. Write
\[
 v-3a-1=D f_a+\rho_a,\qquad 0\le\rho_a<D,\qquad
 V_e(R)=(\Lambda_{D,e}G)(R),\quad 0\le e<D .
\]
The section \(\Lambda_{D,e}\) sends coefficient \(Dj+e\)
to \(j\). For negative subscripts in \((-D,0)\)
use \(V_{e-D}=R V_e\) when \(0<e<D\). The exact
answer at \(R=R(x)\) is
\[
 \Lambda_{D,a}\big((1+R(x))^vG(R(x))\big)
    =(1+R)^{1+f_a}\sum_{b\subseteq\rho_a} V_{a-b}(R).      \tag{1}
\]
The subset relation is on binary digits. At \(n=Dk+a\)
the low terms of the binomial are the \(R^b\) with
\(b\subseteq\rho_a\). Their high factor is
\((1+R^D)^{f_a-3k}\). For \(b>a\) the matching
coefficient of \(G\) belongs to the preceding block.
This gives the single factor \(R\) in the wrap rule.
Apply the inverse formula to the high coefficient at
\(k\), accounting for the one in \(1+f_a\).

### Three states

For the low sum start in state \(c=v-1\), so
\(\rho_a=(c-3a)\bmod D\). To obtain all outputs
with low digit \(\delta\in\{0,1\}\), write
\(c-3\delta=2c'+\eta\) with \(\eta=0,1\). Recurse in
state \(c'\) at size \(D/2\) on the vector
\[
             V'_{k}=V_{2k+\delta}+\eta V_{2k+\delta-1}.
\]
This separates the low digit of the submask in (1).
The same boundary law \(V'_{k-D/2}=R V'_k\) holds
where needed. For \(v=0\) only \(-1,-2,-3\) are
reachable. At each node exactly one child uses the
extra addition. Across a level this takes \(D/2\)
additions, and a node needs at most one shifted
boundary word. The direct list has
\(\sum_a2^{\operatorname{popcount}\rho_a}
 =3^{\log_2 D}\) entries since three is odd. These
counts concern the block on its coefficient words.
They still charge the word lengths, the multipliers
in (1) and acquiring the input in a scalar implementation.

## One high index from at most four intervals

Use \(B_d(q)=G_d(R(q))\) as in the
[four-series calculation](prime_norm_window_high_sections.md).
For \(j>0\) put \(L=2^{\nu_2(j)},\ B=8L\) and
\(j=L(8w+r)\), \(r=1,3,5,7\). Let \(m=(-3r)\bmod8\)
in \(1,3,5,7\). At \(a=Lr,\ D=B,\ v=0\),
\(\rho_a=mL-1\). Its submasks split into
\[
 b=hL+v',\qquad h\subseteq m-1,\quad 0\le v'<L.
\]
The at most four values of \(h\) are even. Thus
each interval either wraps in its entirety or stays
in the same block. Put \(k_h=L((r-h)\bmod8)\).
It lies between \(L\) and \(7L\), so both endpoints
below are valid. With \(P_d=G_d/(1+R)\), define
\[
 I(R)=\sum_{h\subseteq m-1}R^{[h>r]}
       (\Lambda_{B,k_h}P_d+\Lambda_{B,k_h-L}P_d)(R).
\]
Subtracting the two prefix values gives a length-\(L\)
interval of the original \(G_d\). By (1) and the
earlier sparse fold,
\[
 [q^j]B_d=[q^w]A(q)^r
                   (1+R(q))^{-\lfloor3r/8\rfloor}I(R(q)).
                                                               \tag{2}
\]
For \(j=0\) use the constant. This avoids moving through
the inverse-binomial weights individually. The output
index \(w\) and the cost of the prefix remain large.

## Exact finite support after summing the mask

For point access to \(H\), retain the unsplit
[high substitution](prime_norm_window_high_sections.md)
\[
 [q^i]A^{40/9}(1+R)^{-2/3}H(R),\qquad i=8j+d .
\]
Prefix access replaces \(H\) by \((1+R)\widetilde H\)
with \(\widetilde H=H/(1+R)\). Make the same substitution
for the separate \(G_d\) sources. Let \(p=0\) denote
point input, \(p=1\) prefix input. For a source position
\(e+Dk,\ 0\le e<D\), the response is the response at
\(e\) multiplied by \(R(q^D)^k\).

For each target \(n\) (either \(i\) or \(j\)), the
following table gives the exact test for the residue
\(e\) to have any response in \(q\)-class \(n\bmod D\).
Choose \(D\ge16\) dyadic, and \(8L\mid D\) for the
\(G_d\) test. Take \(d=i\bmod8\).

| Source | Modulus \(B\) | \(a\) | Low weight \(\rho\) |
|---|---:|---:|---:|
| \(G_d\), \(j=L(8w+r)\) | \(8L\) | \(Lr\) | \((p-3Lr-1)\bmod8L\) |
| \(H\), \(i\) even | 8 | \(d\) | \((d+1+p)\bmod8\) |

The test is
\[
                  (a-e)\bmod B\ \subseteq\ \rho .            \tag{3}
\]
For \(G_d\) the raw fractions of active residues for
\(r=1,3,5,7\) are \(1/4,1/2,1/8,1/4\). The prefix
counts are the corresponding fractions times \(D\)
multiplied by \(2/L\). For \(H\), in order
\(d=0,2,4,6\), the raw fractions are \(1/4,1/2,1/2,1\)
and the prefix fractions \(1/4,1/4,1/2,1/8\).

### Proof of the low test

Use integer residues \(b,v\) in \([0,D)\). For \(G_d\)
take \(b=0,\ v=p\). For \(H\) take
\(b=5/9\bmod D,\ v=p-2/3\bmod D\). After multiplying
the response at \(e\) by \(q^b\) and removing a unit
in \(q^D\), the series is
\[
                 x^b(1+R)^v R^e.                            \tag{4}
\]
For \(H\) this uses \(q^b A^{8b}=x^b\). The removed
unit has constant one, so first hits in each residue
are preserved after the index shift by \(b\).

The [theta action](prime_norm_window_joint_sections.md)
on the terms of (4) permutes the \(q\)-residue
projections modulo \(D\) by multiplication by
\(1+8u\bmod D\). To see it, use (1) for \(G(R)=R^e\)
at size \(D\). Each term before taking the \(q\)
projection is
\[
       x^{a'+b}R^{D[e>a']}(1+R)^{D(1+f_{a'})}            \tag{5}
\]
if its low submask passes, and zero otherwise.
The last two factors have only multiples of \(D\)
as \(q\)-degrees and are fixed by the action. Split
the first into its odd-square components at the
appropriate dyadic levels. Each contributing square
is multiplied by the same unit, proving the permutation.

For \(H\) the shifted target \(i+b\) is odd, so
its orbit consists of all residues equal to \(i+b\)
modulo eight. For \(G_d\) the orbit of \(j\) consists
of all residues equal to \(Lr\bmod8L\). The orbit
projection is nonzero if any one member is nonzero,
since the members have disjoint support. Transitivity
then makes every member nonzero. To check this orbit,
use that each \(x^u\) with \(u>0\) has \(q\)-indices
congruent to \(u\bmod8\cdot2^{\nu_2(u)}\). Thus
the orbit restricts the \(x\)-degree to the same
class modulo \(B\). Strip \(x^b\) and apply (1)
at size \(B\) to the single monomial \(R^e\). Its
section is either zero or one power of \(R\) times
a unit. The criterion is precisely (3), using
\(p-2/3-3d-1\equiv d+1+p\bmod 8\) for even \(d\).

### How early the first hit must be

Let \(\Pi_{D,c}\) retain indices equal to \(c\bmod D\)
without dividing the indices. In (5) the possible
\(f_{a'}\) lie between \(-3\) and 0. Consequently
\[
   (1+R)^{2D}\Pi_{D,n+b}\big(x^b(1+R)^v R^e\big)
\]
is integral over the polynomial ring in \(R\).
The displayed multiplier is another unit in \(q^D\).
To bound its pole at infinity, the explicit powers
of \(R,1+R\) in each term cost at most \(4D\).
For a bit \(h\) of \(a'+b<2D\) the projection
of the factor \(x^h\) uses the theta level
\(E=\max(1,D/(8h))\). For \(h\ge D/8\)
the odd-square series has just one residue.
For smaller \(h\) use the integral generators and
the [pole bound](prime_norm_window_sparse_path.md)
\((4E^2-1)/3\) over \(x\). Since \(x=R(1+R)^3\)
the pole scales by four over \(R\). The smaller
bits together cost less than \(D^2/6\) by summing
\(4h\cdot4(D/(8h))^2/3\) over powers of two.
The four possible larger bits cost at most
\(4(D/8+D/4+D/2+D)=15D/2\).
Thus the pole is below \(D^2\) for \(D\ge16\).

There are \(D/8\) elements in the theta action at
this level. The product of the conjugates is a
nonzero polynomial in \(R\) when (3) holds. Its
degree is below \(D^3/8\), and all factors have
nonnegative order at \(q=0\). As \(R(q)\) has
order one, the first exponent \(m_e\) of the
original response at \(e\) in residue \(n\bmod D\)
therefore satisfies \(m_e+b<D^3/8\).

### A finite witness in every active residue

For a fixed source and \(e\), choose the highest
surviving target \(n_*\) satisfying (3). If none
exists, the entire column is zero. Suppose all
targets are larger than \(D^3/8\) and their mutual
gaps exceed \(D^3/8\). Put
\[
                  k=(n_*-m_e)/D .
\]
Injecting the source monomial at \(e+Dk\) gives
one at \(n_*\) by the leading term of \(R(q^D)^k\).
Every later term would require an earlier hit in
the same residue. Lower targets are below \(Dk\)
and higher ones fail (3). Thus the set of live
residues after all cancellations is exactly the
**union** of the low tests for the remaining
targets. Duplicate requests must first cancel.
This argument works separately on each \(G_d\)
or directly on the common \(H\) across all lanes.

### The actual scale

By the [panel separation](prime_norm_window_sparse_path.md),
except on an event of probability below
\(2^{62-172000000}\), gaps in \(i\) exceed
\(2^{48116051}\) on the whole draw. The event
precedes all mask choices. For \(H\) take
\(D=2^{16038684}\), so \(D^3/8=2^{48116049}\).
The physical \(i\)'s also exceed this threshold.
Each nonempty mask has at least \(D/4\) active
point residues and \(D/8\) active prefix residues.
An interval parity uses at most two prefix endpoints,
so at least \(D/16\) intervals are required for a
universal linear reader. This also applies to adaptive
interval queries on arbitrary source words, by following
the all-zero path. The requested linear form must be
in the span of the queries on that path.

For each \(G_d\) use \(D=2^{16038683}\), since
\(j\)-gaps within the lane are one eighth of the
corresponding \(i\)-gaps. Include the earlier
\(L\le2^{199}\) condition, giving total exceptional
probability below \(2^{-168}\). Each nonempty lane
has at least \(D/8\) active point residues and
\(D/(4L)\) active prefix residues for any one of
its surviving targets with two-part \(L\).

## Replay and costs

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B prime_norm_window_fused_path.py
~~~

The [replay](prime_norm_window_fused_path.py)
checked 32,760 independent Pascal coefficients and
all 512 signed outputs. The low transform used
15,474 additions against 55,986 direct taps.
Equation (2) used 212 interval expressions for 508
nonconstant indices. Missing the carry changed
2,634 low words. Omitting the Jacobian changed
16,192 coefficients, reversing the wrap shift
changed 103 outputs, and dropping the common
multiplier changed 500 of the 1,024 high coefficients.

Of 252 weighted bits 28 were empty. Replacing XOR
by set union changed 111. Across the masks the
directly transposed point and prefix weights totaled
68,926 and 33,828 for \(H\), and 20,627 and
22,698 across the \(G_d\)'s. The finite checks
covered 15,360 residue tests and 3,840 combined
columns with 2,744 surviving monomial witnesses.
The first run put the smallest target near zero
and failed the claimed union test there. Such a
target can precede the first hit. Keeping that
case as a control gave 3,502 early-boundary failures
and 9,288 cancellations without separation. At
block size 64 the latest first hits were 849 for
both \(G_d\) inputs and 884 for both \(H\) inputs.
The corrected three-target tests started at 1,024,
with gaps larger than the measured first hits.

The first, support-only and complete M4 runs used
1.19, 1.17 and 2.02 CPU seconds, 1.21, 1.18 and
2.06 wall seconds, and 24,985,600, 27,705,344 and
29,278,208 bytes peak RSS. The explicit source
counts exceed the annual \(2^{67}\)-bit transfer
allowance even at one bit per read. For the fixed
[one-attempt calendar](prime_norm_window_address_cost.md),
the conditional .500027405556 floor still requires
all acquisition, preparation, transfer, decoding and
overruns in 19,018,314.47 seconds after reserve,
primary proof and independent replay. Two attempts
leave 16,574,187.53 seconds. The [direct projection](prime_norm_window_reciprocal.md)
remains about 138,222 years for half odds on one
T4 with one concurrent M4 thread. No candidate,
training, inference, holdout, GPU or cloud use.

The next test should combine the low transform
with the source identity \(H=\Lambda_{M,t_0}(ZU)\)
before treating any \(H\) coefficient as an
independent input. A recurrence that produces a
whole weighted block of this specific series could
avoid universal point and interval access.
