# Three-term signs between separated generalized Fermat checkpoints

## Protocol · December 21, 2026

The [mixed chain](gfn_mixed_checkpoint.md) covered
binomial observations between powers. Now use actual
sums \(1+B^b X_i+B^c X_j\) across different stages.
Such a sum can have a new sign even when every
binomial sign is known. The first two checkpoints
together need only about half of the mixed steps.

### Actual arithmetic and decision rule

Use two new progressions, with \(B=2^s r u,\ u=1\bmod6\)
and \(r\nmid u\), \(N=B^L+1\). Use
\((s,r,L,u_{\min})=(1,7,16,350005)\) and
\((4,11,8,2550001)\). Keep only survivors of all
primes below \(2^{20}\), the depth that left one
zero in the previous two samples. Reserve the first
256 per arm for independent code checks. The pilot
recorded 19 and 34 primes and no zeros in these
slices, and supplied ordered digests. Exclude those
rows from fitting and scoring.

Take the next 3,072 survivors for selection and the
following 3,072 for confirmation in each arm. Preserve
the subsequent interval unused. Use complete predecessor
witnesses for every positive. Write
\(W=\operatorname{rad}(ru),\ H=(ru)^L/W\),
\(m=\lfloor\operatorname{bits}(H)/4\rfloor\) and
\(k=\lfloor(sL-\log_2(2L))/2\rfloor\). Form
\(X_i=3^{e_i}\bmod N\) for i from zero to four with
\[
 e=(\lfloor H/2^{3m}\rfloor,\lfloor H/2^{2m}\rfloor,
    \lfloor H/2^m\rfloor,H,2^k H).
\]
In increasing j from one through four, then i from
zero through \(j-1\), then b and c each zero and one,
compute the 40 Jacobi signs. Repeat the pilot by
a different powering path. Check every zero directly
and test 22-bit screening on any surviving zero row.

* On nonzero rows score every cell on one, two
  or three signs, including different stages.
  Charge a full normalized unit for an accepted
  candidate. Even with free signs, allow discards
  to save at most 64%, 46%, 27%, 14% in stage
  order. These are generous physical fractions of
  the remaining long-chain bits. Count all cells
  whose rejection improves discoveries per unit
  work and report the minimum relative prime rate
  by latest stage. Inspect the binary linear,
  affine and quadratic ranks of all prime rows.
* For each latest stage and arm freeze the one cell
  giving the highest training yield per unit work
  if rejected. Break ties by first encounter in
  increasing width, lexicographic index order and
  binary word, positive sign first. On the disjoint
  confirmation interval compute the lost prime count,
  recall, enrichment, charged yield ratio and exact
  random-label comparison at the same discarded
  count. Form a central 95% interval over all label
  shuffles conditional on the observed totals. Use
  the one-sided lower tail for primes in the rejected
  cell, with threshold .05/8 across the eight tests.
  Require improvement on both intervals and passage
  of that gate for any ranking credit. This is a
  test on scaled inputs only. No heuristic is used
  for guaranteed exclusion.
* After the selection test, check the same finite
  leaf inequalities and ranks on each combined arm.
  This diagnostic estimates the best empirical
  opportunity given those rows. It does not create
  another confirmation set. No target verdicts,
  GPU or cloud search.

### Mathematical control

At physical order \(A=2^{24}\), attempt to grant
all F-th symbols of binomials and of real elements
at the comparison primes of the mixed-chain theorem.
Test whether a derivative modulo two can still
separate many new three-term symbols simultaneously.
Use an odd exponent in each pair or divide out the
common dyadic valuation when permitted. Distinguish
the rank of this particular obstruction, actual
square relations and observations on a fixed N.

Independent pilots suggested the phase rank formula
\(\sum_{n<Q}\max(0,Q-\sum_{i=1}^n2^{v_2(i)})\)
at \(Q=A/2\). Check it by direct binary elimination,
including reflected factors, the odd-odd change
of variables, and a deliberately wrong basis. Check
the low phases and a vanishing derivative without
assuming squareness. Reproduce the physical count
and field bounds without constructing M. Test a
large collection of well-separated prefixes with
an explicit count and the exact original schedule
where the parity hypotheses hold. Stop on any
contradiction and retain the failure.

### Further controls after the literal scan

None of the selected rejection cells improved charged
yield on either confirmation interval. A real-valued
norm and a second derivative test were then proposed
to account for all binomial information, three signed
variants and longer collections of separated powers.
Check the following claims without further input labels.

* Over the two-variable polynomial ring compute the
  numerator of the logarithmic derivative including
  its reflected partner. Compare the kernel with the
  finite phase projections for both odd-even and
  odd-odd endpoint parities for \(Q=2,4,8,16\).
  Verify the triangular bases, the ordinary four
  low phases when supported, and the effect of
  omitting the odd-odd change of variables. For the
  second test verify the two additional parity
  directions directly from lifted integer products
  and compare to both projected ranks. Independently
  reproduce the physical ranks without large tables.
* As a separate check handle arbitrary signed phases,
  including the fourth sign variant, using a
  characteristic-zero lift. Use exact polynomial
  and cyclic convolution on small cases, require the
  derivative residues and component argument to hold
  at every applicable input, test a deliberate failure
  of separation, and certify the physical budgets
  by interval arithmetic. Distinguish the two
  proofs and their restrictions.

## Results on the actual inputs

The [literal replay](gfn_additive_inputs.py) factors the
small base and uses the full
[predecessor witness check](gfn_base_twists.py) after
a compositeness screen. Any odd prime dividing N has
order \(2L\) for B, so above 4,095 the ordinary sieve
need only consider primes equal to one modulo \(2L\).
The search for survivors inspected 21,454 and 38,090
eligible u values. An independent implementation matched
both pilot digests, 53 primes and 20,480 signs. No
zero occurred in the 512 pilots or the 12,288 main rows.

| Shift | Last pilot u | Selection ends | Confirmation ends | Selection primes | Confirmation primes |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 355,783 | 429,061 | 500,173 | 314 | 311 |
| 4 | 2,559,445 | 2,680,621 | 2,801,389 | 481 | 476 |

The digest feeds each unsigned u as eight little-endian
bytes followed by one byte per sign plus one. Including
the pilot, the two final SHA-256 values in shift order are

~~~text
f0584faf3db65ef9e3ec3a08c17cb2f633f6ddbd6fbbfd2cd42c82b61ad7360c
468611972de78a379aa769c4876e75f654a5abbd1ed30f3fcee6544aad0adba3
~~~

For a cell with h positives among w of the n inputs,
P total positives and saving s per rejected row, the
charged yield ratio is
\[
 \frac{1-h/P}{1-sw/n}.
\]
Consequently a strict gain requires \(nh/(Pw)<s\).
For the physical comparison take a lower bound
\(b=332192804-372-s_B L-2\) on mixed steps at
base shift \(s_B\). Count at least
\(\lfloor b/2\rfloor-1,\lfloor3b/4\rfloor-1,b,b+k\)
steps through the four stages, respectively.
Divide by 333,192,839 as in the
[mixed step model](gfn_mixed_checkpoint.md).
Across shifts one through ten the maximum remaining
fractions are bounded by .627384, .441076, .254767
and .128885. The experiment rounds all four up further.

| Stage | Cells | Grant | Min. selection 1 | Min. selection 4 | Min. combined 1 | Min. combined 4 |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 64 | .64 | .65587 | .83989 | .71639 | .88003 |
| 2 | 1,984 | .46 | .49835 | .68014 | .68762 | .76334 |
| 3 | 15,296 | .27 | .53903 | .64050 | .64508 | .70672 |
| 4 | 64,896 | .14 | .47492 | .56549 | .63068 | .72116 |

In each arm, **all 82,240 cells** had relative prime
rate above the allowed saving on selection and again
on the combined data. Any tree asking at most three
of these signs per path rejects a disjoint union of
such cells, after removing repeated queries. Sum
\(h/P\ge sw/n\) over those leaves. Empty paths and
randomization give no gain either. This result assumes
the specified stages and a common initial job cost.
It estimates no population parameter.

### Frozen choices on the following intervals

Indices start at zero. The word gives one bit per
specified index from left to right, one for a negative
sign. The null column is the central 95% interval
for the lost count under uniform shuffling of the
labels within that confirmation block.

| Shift, stage | Indices, word | Lost / discarded | Recall | Enrichment | Charged yield | Null | Lower tail |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 1, 1 | 0 1 2, 110 | 39 / 367 | .87460 | .99326 | .94700 | 27–48 | .67281 |
| 1, 2 | 6 7 9, 111 | 38 / 396 | .87781 | 1.00771 | .93315 | 29–51 | .39460 |
| 1, 3 | 9 11 21, 101 | 49 / 374 | .84244 | .95922 | .87108 | 27–49 | .98089 |
| 1, 4 | 16 23 28, 101 | 34 / 356 | .89068 | 1.00742 | .90536 | 26–47 | .39355 |
| 4, 1 | 0 1 3, 010 | 60 / 357 | .87395 | .98887 | .94417 | 43–68 | .79141 |
| 4, 2 | 2 7 10, 010 | 68 / 386 | .85714 | .98032 | .90972 | 47–73 | .90302 |
| 4, 3 | 7 10 15, 101 | 51 / 358 | .89286 | 1.01063 | .92186 | 43–68 | .27144 |
| 4, 4 | 0 15 35, 110 | 60 / 387 | .87395 | .99992 | .88964 | 47–73 | .53715 |

None passed .00625. These exact hypergeometric
comparisons use exchangeable labels as a control.
Related arithmetic inputs could violate that null.
The combined prime-row ranks over the binary field,
using linear, affine and then multilinear quadratic
columns, were 40, 41, 625 and 40, 41, 821. The
first quadratic calculation exhausted its rows.
No unseen interval was used to replace a failed test.

## A common comparison model

Use the physical parameters \(A=2L=2^{24}\),
\(B=2^s d,\ M=B^L=FD,\ F=2^{sL},\ D=d^L\),
\(N=M+1\), with d odd and coprime to three. Here
\(2^{39}<B<2^{40}\). The physical checkpoint definition
uses \(H=D/W\) with the retained
[proof multiplier](gfn_order_remainders.md) W,
\(\log_2 W<372\). The scaled input test used its own
radical W above.

Adopt the [marked comparison primes](gfn_mixed_checkpoint.md#simultaneous-result-for-the-whole-chain).
Write \(K_0=\mathbb Q(\mu_A), K_1=\mathbb Q(\mu_{2A})\),
\(H_0=\mathbb Q(\mu_M),\ R=\zeta_A^{-1}\). The ideal
\(I=(1-B\zeta_A)\) marks R as B. Fix the Artin
action of I in a finite abelian extension E of
\(K_0\), unramified at I and containing
\(\mu_{FM},3^{1/A}\). Put \(T=E(3^{1/M})\).
At a degree-one prime of \(H_0\) with rational norm
\(p=1+cM,\ c=1\bmod F\), require \(y=3^c\) to be
the reduction of a fixed primitive \(\eta\in\mu_M\)
satisfying \(\eta^{M/A}=R^{-e}\), with the known
odd e of the marked symbol on three. The prior
intersection calculation permits this choice.

Grant any finite list of compatible F-th symbols
\(\chi_F(z)=z^{(p-1)/F}\) on nonzero real elements
of \(H_0\) and nonzero binomials \(1-\eta^j\),
including rotations. Compatibility means the old
symbols occur with the specified action on T.
The results below allow **arbitrary simultaneous
F-th symbols** on the indicated new terms in
addition to these data. For every assignment there
are infinitely many comparison primes. This quantifier
allows c to vary. At the literal prime N one has
\(c=1,\ y=3,\ R=B\), and three may also lack full
odd order. The theorem gives no frequency estimate
at those special values.

### Removing all the old observations

For independence only enlarge E by its complex
conjugate, and write \(T^+\) for the corresponding
enlargement of T. This field is stable under
conjugation. Each old element divided by its
conjugate lies in \(\mu_M\subset(T^+)^{\times F}\).
Divide any putative multiplicative relation modulo
F-th powers by its conjugate. It suffices that the
new \(f/\bar f\) be independent modulo squares in
\(T^+\). Indeed, if their product with chosen
exponents is an F-th power, all exponents are even.
Taking square roots gives the next power relation,
absorbing the possible sign using \(\mu_F\).
Iteration forces every exponent to vanish modulo F.

Kummer duality therefore gives all independent
assignments over T while fixing the old radicals.
Extend the prescribed old Frobenius and adjust by
these automorphisms. Apply Chebotarev over \(H_0\)
to the finite abelian extension formed from T and
the radicals of elements of \(H_0\). Primes of
higher residue degree have density zero. The enlarged
field used for independence adds no local condition
to this selection.

Modulo squares we can replace each ratio by
\(f\bar f\). Write the argument of the terms as
X and replace \(\bar f\) by the conjugate polynomial
at \(X^{-1}\). Clear the lowest Laurent monomial
and its unit coefficient to make each product an
ordinary polynomial of constant one. These factors
are squares at \(\eta\) since \(\mu_{4M}\subset T^+\).
Call the normalized product P. For example if
\(f=1+aX^m+bX^{m+n}\), the normalized conjugate
reversal is
\(f^*=1+(b/a)X^n+bX^{m+n}\), so the contribution
is \(ff^*\). The small degrees below the relative
cyclotomic degree ensure all evaluations are nonzero.

### Descent and two tests for a square

Put \(u=1+2A\operatorname{rad}(d)\).
Then \(u+1<2^{64}\), u is prime to M and
\(\tau(\eta)=\eta^u\) fixes \(K_1\). If \(P(\eta)\)
is square in \(T^+\), its root belongs to
\(E\bar E(3^{1/(2A)})\), abelian over \(K_1\),
by the [unique quadratic subextension](gfn_mixed_checkpoint.md#the-common-radical-and-the-ground-field).
Automorphisms over \(H_0\) act on the root by a sign
and commute with a lift of \(\tau\). Thus the product
of the root and its translate is fixed over \(H_0\).
In particular
\[
 G(\eta)\text{ is square in }H_0,\qquad
 G(X)=P(X)P(X^u).
\]
Only this product needs to descend. Below we use a
derivative test with a very large phase set and an
integral lifting test with unrestricted phases.

## Many phases on widely separated powers

Write \(Z_i=X^{e_i}\) for positive exponents with
\(e_{i+1}\ge2^{79}e_i\). Use at most \(2^{22}\)
vertices with \(e_{\max}\le M/2^{4194316}\).
First assume at most one exponent is even. On each
edge take the terms \(1+R^b Z_i+R^c Z_j\)
described below, including specified sign changes.
There are **4,523,942,739,968 independent symbols
per edge**, simultaneously across the entire system.

### First obstruction

The relative degree is
\[
 [H_0:K_0]=(F/A)\varphi(D)>M/2^{27}.
\]
Indeed there are at most nine distinct odd prime
divisors, all at least five, and \((4/5)^9>1/8\).
The minimal polynomial of \(\eta\) over \(K_0\)
is the minimal polynomial of \(\eta^{F/A}\)
evaluated at \(X^{F/A}\), by the degree calculation.
Also \(\mathcal O_{H_0}=\mathcal O_{K_0}[\eta]\)
by cyclotomic integrality. Hence
\(\delta=X\,d/dX\) descends modulo two, since
the derivative of the modulus vanishes there.

For t terms \(\deg G\le2t(u+1)e_{\max}\).
Even at \(A^2\) choices per edge there are fewer
than \(2^{91}\) terms, so \(\deg G<[H_0:K_0]\).
An integral square root at \(\eta\) implies that
\(\delta G=0\bmod2\) as a polynomial. Since u is
odd, \(\delta P/P\) then equals its own substitution
at \(X^u\). Its constant term is zero. Comparing
the least nonzero term of its series forces it to
vanish, including over this nonreduced ring.

In the Laurent product before substitution the span
in any coordinate is at most \(2(2^{22}-1)A^2<2^{71}\).
Thus distinct vectors in the box give distinct powers
of X, by comparing the last differing coordinate
to the geometric sum of all earlier ones. We can
therefore work in independent variables with
\(\delta Z_i=e_i Z_i\). Normalizing by a Laurent
monomial adds only a constant to a logarithmic
derivative.

Write \(Q=A/2\). The coefficient ring modulo two is
\(C_Q=\mathbb F_2[R]/(R^Q-1)\). For a term f its
Q-th power is \(1+Z_i^Q+Z_j^Q\), independent of
the phase. The reflected denominator uses the Q-th
power of \(Z_iZ_j+Z_i+Z_j\) up to a monomial.
The base polynomials are distinct coprime irreducibles
across orientations and edges, as seen by treating
them as primitive linear polynomials in one endpoint.
After clearing denominators, split into a binary
basis of \(C_Q\). Each local numerator is divisible
by its own denominator by coprimality, even in the
Laurent ring. In the original two variables its
total degree is at most Q with zero constant term.
It therefore vanishes separately. The same argument
works below with Q replaced by a smaller power of two.

Arrange each edge so its first endpoint is odd.
For an odd-even pair put \(U=R^b Z_i,\ V=R^c Z_j\).
For two odd endpoints divide through by \(R^b Z_i\)
and use the two coordinates \(Z_i^{-1}, Z_j/Z_i\),
with phases \((-b,c-b)\). This unimodular change
makes their derivative weights odd and even. It
introduces a constant in the logarithmic derivative,
removed by evaluating at the new origin. Hereafter
b and c denote the **transformed** phases. The
single numerator becomes
\[
                   U(1+U+V)^{Q-1}.
\]
For inclusion bits \(x_{bc}\) this numerator sums
to zero precisely when
\[
             \sum_{b,c}x_{bc}R^{b+hc}=0
             \quad(0\le h<Q).
\]
In fact the powers \(U^p V^j\) occurring have
\(p=i+1\) where i and j have disjoint binary bits,
by expanding the Q−1 power as a product over bits.
Thus \(2^{v_2(p)}\mid j\). Solve \(ph=j\bmod Q\)
and substitute \(R\mapsto R^p\) in the displayed
condition. Conversely \(p=1\) sees every j from
zero to Q−1.

### Counting the independent phases

Consider the polynomial in W with coefficients
\(\sum_b x_{bc}R^b\) at \(W^c\). Evaluate at
\(W=R^h\) in \(C_Q\). Use the monic Newton basis
\(\prod_{i<c}(W-R^i)\), and \(t=R-1,\ t^Q=0\).
The c-th diagonal has truncated t-valuation
\[
 \min(Q,\nu_c),\qquad \nu_c=\sum_{j=1}^c 2^{v_2(j)}.
\]
Indeed \(R^j-1\) has that individual valuation
before truncation. Any c consecutive positive
integers contain at least as many multiples of
each power of two as \(1,\ldots,c\). Writing each
low bit as one plus the successive increments for
dividing powers of two shows all later entries in
the column have at least the diagonal valuation.
Triangular row elimination therefore gives binary
rank \(\sum_{c<Q}(Q-\nu_c)_+\).
For a concrete independent set take
\(0\le b<Q-\nu_c\). In a nonzero combination the
last occupied c has the same leading Newton
coefficient. Its polynomial in R has degree below
\(Q-\nu_c\), so its diagonal image cannot vanish.
Translating both phase coordinates multiplies each
projection by a unit. This covers the four original
low phases too, including their odd-odd transforms
after translation. The four corners
\(\{0,Q/2\}^2\) together have zero projection
because for each slope their images occur in pairs.
This only defeats this first obstruction.

### Two more signed directions

Put \(q=Q/2\). Use the full primary basis for
\(1+U+V\). On the nested set
\(0\le b<q-2\nu_c\) also take
\(1-U-V,\ 1+U-V\) in the transformed coordinates.
Undo the change of coordinates and normalize the
constant term to one for the actual terms.
If the first obstruction vanishes, an even number
of the three variants occurs at each phase, since
their signs agree modulo two. Form \(V_0\) by
taking one unsigned normalized factor and its
normalized reversal per retained pair. Then
\(P\equiv V_0^2\bmod2\) and \(V_0(0)=1\).

Let \(U_0=V_0(X)V_0(X^u)\) and take an integral
root w of \(G(\eta)\). Since
\((w-U_0(\eta))^2\in2\mathcal O_{H_0}\), we have
\(w-U_0(\eta)=(1+\mathrm i)z\) with z integral,
by integral closedness and \(\mathrm i^2=-1\).
Thus \((G-U_0^2)/2\) evaluates to
\(\mathrm i z^2\bmod(1+\mathrm i)\).
The degree test again makes the formal derivative
zero. On dividing by G and using the same lowest
term argument this forces
\[
 \mathcal D(P)=\frac{\delta((P-V_0^2)/2)}{P}
 =\frac{\delta P}{2P}-\frac{\delta V_0}{V_0}
 =0 \pmod{1+\mathrm i}.
\]
Here \(\delta P\) has even coefficients. The test
is additive on products of pairs. A square monomial
normalization cancels, and constant unit sign changes
make no contribution. The coefficient ring now is
\(C_q\) since \(1+\mathrm i\) has half the valuation
of two.

Pairing the unsigned form with the two extra
variants gives \(U/(1+U+V)^2\) and
\(UV/(1+U+V)^2\) respectively by direct integer
expansion before reduction. Pairing the two extra
variants adds these. Apply the same denominator
separation, which can first be done in the original
coordinates using a numerator of degree at most q
and zero constant. In transformed coordinates the
numerators are
\[
      U(1+U+V)^{q-2},\qquad UV(1+U+V)^{q-2}.
\]
The V exponents are even and odd respectively,
and all U exponents are odd. For each part the
terms of U degree one give every slope of the
corresponding parity. Higher odd U powers follow
by invertible substitution as before. Newton
evaluation at \(R^{2h}\) or \(R^{2h+1}\) has
diagonal valuations \(2\nu_c\) before truncation.
This proves independence for both extra directions.

### Scope, counts and finite checks

The [phase replay](gfn_additive_prefix.py) gives
the following ranks, including normalization and
reflected denominators. The last line counts both
secondary directions.

| Calculation | Order 2 | 4 | 8 | 16 | Physical |
| --- | ---: | ---: | ---: | ---: | ---: |
| First, either parity | 3 | 8 | 24 | 80 | 3,543,616,454,656 |
| Odd-odd, wrong basis | 3 | 7 | 20 | 68 | — |
| Second, both | 4 | 12 | 32 | 96 | 980,326,285,312 |

Projection, reflected numerator, stacked map and
correct basis agreed in every small case. The last
nonzero c is 819,199 for the primary basis and
229,375 for each secondary basis. A separate
implementation checked the valuation sum and
12,285 masks in small polynomial arithmetic.

Five vertices give **45,239,427,399,680** symbols.
For a schedule obeying the parity premise, round
each even prefix among the first four up to odd
by one extra multiplication by three, keeping the
original state for later work. The final exponent
is even. Alternatively, in a proposed relation take
the least dyadic valuation v of any incident exponent
and replace \(\eta\) by \(\eta^{2^v}\) and M by
\(M/2^v\) in the descent and derivative arguments.
This works when \(2A\mid F/2^v\), with exponent
and degree bounds both divided by \(2^v\).
At that layer the first obstruction sees the edges
incident to an odd endpoint. To avoid any secondary
assumption about invisible edges, the stated joint
signed count uses the odd-rounded schedule. The next
theorem covers the literal five exponents at every
parity for smaller collections.

Taking an odd-rounded prefix at lengths \(1+80j\)
gives at least 3,040,866 vertices since H has at
least \(29L-372\) bits, and at most 4,164,911.
Even rounding the shorter prefix up preserves the
required ratio. There are at least
**20,916,139,343,486,252,545,474,560** independent
symbols in this construction. The count describes
the possible replies to formal queries. Computing
or storing this many observations would be prohibitive.

## Arbitrary phases, signs and exponent gaps

There is also a bound for any small enough collection
of three-term polynomials with coefficients in
\(\mu_A\), normalized to constant one. This includes
even-even pairs and all four sign choices. Here
the only exceptions needed for the square test are
explicit polynomial identities. The argument uses
characteristic zero throughout.

### Lifting a cyclic square

Put \(C=\mathbb Q(\mu_{A\operatorname{rad}(d)})\),
\(K=M/(A\operatorname{rad}(d)),\ \rho=\eta^K\).
The relative degree is K since both conductors have
the same prime support. Thus \(X^K-\rho\) is the
minimal polynomial of \(\eta\) over C and its powers
through degree K−1 give a relative integral basis.
The action used to descend G above fixes \(K_1\).
This step uses C only to represent the descended
square root.

**Lemma.** Let \(G\in\mathcal O_C[X]\) have constant
one, degree \(d'>0\) and sum of absolute coefficients
at most h under every embedding, with \(h\ge1\).
If \(K>2d'h^2\) and \(G(\eta)\) is square in
\(H_0\), G is a polynomial square over C.

Write the integral root as \(W(\eta)\) with
\(W=\sum_{j<K}w_j X^j\) in the indicated basis.
For each embedding of C, average over its K lifts.
They evaluate X on a rotation of the K equally
spaced points of the unit circle. Parseval gives
\(\sum_j|w_j|^2\le h\) under that embedding
since \(|W(\eta)|^2=|G(\eta)|\).
Every nonzero integral coefficient contributes
at least one on averaging the squared sizes over
embeddings, by its norm and AM–GM. Thus W has at
most h occupied positions.

Differentiate \(W^2-G=(X^K-\rho)J_0\), multiply
by W and reduce. This gives
\[
       2G\delta W-(\delta G)W=0\bmod(K,X^K-\rho).
\]
Split the occupied circle into clusters at gaps
strictly exceeding \(d'\). At least one such gap
exists by the size bound. Start a cluster at i,
write its terms as \(X^i V(X)\) cyclically, and
incorporate a factor of \(\rho^{-1}\) on unwrapping
a wrapped term. Then \(\deg V\le d'(h-1)\).
The forward intervals of length \(d'+1\) from
different clusters do not meet. Unwrapping changes
a derivative weight only by K. Coefficientwise,
\[
 D_V+2iGV=0\bmod K,\qquad D_V=2G\delta V-(\delta G)V .
\]
In particular \(K\mid2iV(0)\), hence \(K\mid V(0)D_V\).

The following strengthening came from an independent
prime-researcher audit. Put \(J=V^2-V(0)^2G\).
If j is its first nonzero index then \(j>0\) and
\[
          G\delta J-(\delta G)J=VD_V
       \quad\Longrightarrow\quad
          jJ_j=V(0)(D_V)_j=0\bmod K.
\]
Indeed all lower coefficients of \(D_V\) vanish
by triangular comparison in characteristic zero.
For each embedding Cauchy–Schwarz gives
\(|[X^j]V^2|\le h\). For \(j\le d'\) this yields
\(|jJ_j|\le d'(h+h^2)\). For \(j>d'\) the G term
vanishes and \(j\le2d'h\), so
\(|jJ_j|\le2d'h^2\) again. A nonzero multiple of K
cannot have every absolute value below K by the
integral norm. Thus \(J=0\), proving the lemma.

If G is \(P(X)P(X^u)\), P itself is square. The
nonzero roots of odd multiplicity in \(P(X^u)\)
are u times as numerous as in P. They would have
to be the same set to cancel, and \(u>1\).
The constant term one fixes the square unit. This
argument also descends the polynomial square to
\(K_0\) by uniqueness of the root with constant one.

### Why reversal gives a complete test for three terms

Work over the dyadic field \(K_0\). Write
\[
 f=1+aX^m+acX^{m+n},\qquad
 f^*=1+cX^n+acX^{m+n},\qquad a,c\in\mu_A.
\]
The star denotes conjugate reversal normalized
to constant one. For \(m=n,\ a=c\) this is the
geometric sum \(1+t+t^2=(1-t^3)/(1-t)\) with
\(t=aX^m\), already covered by binomials.

Every other f has exactly one irreducible factor
that differs from its star, with multiplicity one.
To see this, factor f into polynomials normalized
at zero. Their coefficients are integral and
leading terms units, by monicity after division
by a unit and the unit constant. Replace one factor
by its **unnormalized** conjugate reversal. Under
every embedding this preserves the absolute value
on the unit circle, since conjugation commutes
with the embeddings. The sum of the mean square
sizes of the coefficients is therefore three by
Parseval. In the integral power basis of the dyadic
field each such mean square is the sum of squares
of integer coordinates, by orthogonality. In
particular a mean square of one implies a root
of unity.

The two endpoints are nonzero and their outer
autocorrelation is a root of unity. A binomial
result would have endpoint energies one and two.
The first endpoint of energy one and their outer
product force the other endpoint to be a root of
unity too, a contradiction. Hence there are three
terms and all coefficients are roots of unity.
Normalize the constant again. The largest lag fixes
the leading coefficient ac. If \(m<n\), the two
interior lags m and n determine the middle location
up to reflection and its coefficient for each choice.
If \(m=n\), a different location would create two
distinct nonzero interior lags, even when the original
middle lag cancels. At the same location the new
coefficient b satisfies \(b+ac/b=a+c\).
In every case the normalized result is f or \(f^*\).

If a non-self-star irreducible U occurs in \(f=UV\),
swapping it cannot leave f fixed. Hence
\(U^*V=f^*=U^*V^*\) and \(V=V^*\).
The imbalance in every pair of conjugate-reversed
irreducible factors must therefore equal the
imbalance for U alone. Applying this reasoning to
every non-self-star occurrence forces exactly one
such occurrence, since \(f\ne f^*\).
In particular \(ff^*\) has precisely that pair
with odd multiplicity. Two forms have the same
pair if and only if their reduced ratios \(f/f^*\)
are equal or inverse. A product of normalized
\(ff^*\) is a square exactly when each such class
has even size, ignoring geometric sums.

### Classifying the equal and inverse ratios

Orient the gaps so \(m<n\) by applying star if
needed. The first two nonconstant terms of \(f/f^*\)
are \(aX^m,-cX^n\), so equal oriented ratios
give identical forms. At the midpoint \(m=n\)
the first nonconstant coefficient is \(a-c\),
a nonunit when nonzero because all dyadic roots
reduce to one above two. It cannot match the generic
case in either orientation. Midpoint f and \(f^*\)
differ by a nonzero monomial unless geometric,
so their ratios are already reduced.

For inverse oriented ratios the other polynomial
must be \(g=1-aX^m-adX^{m+k}\), \(k>m\). The
identity \(fg=f^*g^*\) is precisely
\[
 U+V+W+UV+UW+VW=0,\qquad
 U=a^2 X^{2m},\quad V=cX^n,\quad W=dX^k.
\]
The least of the three orders must occur twice.
Three equal orders would give a vanishing sum of
three dyadic roots, impossible modulo a prime above
two. The two coefficients cancel. The remaining
monomial must then be the square of either one
of the cancelling monomials. The case \(n=k<2m\)
would give \(n=m\). Up to interchange this leaves
\(n=2m,\ k=4m,\ c=-a^2,\ d=a^4\).
With \(t=aX^m\) the sole extra collision is
\[
 f=1+t-t^3,\qquad
 g=1-t-t^5=(1-t+t^2)(1-t^2-t^3)=(1-t+t^2)f^* .
\]
The extra multiplier is a geometric sum.
Thus one can remove this duplication before
testing. In particular the two additive expressions
can look different while their symbols are related
after granting the real, monomial and binomial data.

### Physical consequence

For r trinomials of degree at most \(e_{\max}\),
the normalized product has coefficient sum at most
\(9^r\) at every embedding. Use \(h=81^r\) and
\(d'\le2r(u+1)e_{\max}\) for G.
Since \(K>M/2^{63}\) and \(u+1<2^{64}\),
a sufficient condition when \(e_{\max}\le M/2^\Delta\)
is
\[
              129+\log_2 r+2r\log_2 81<\Delta .
\]
Under this bound any list taking at most one
nongeometric term per reversal and exceptional
class admits arbitrary simultaneous new F-th
symbols at comparison primes. This permits nearby
exponents, any parity and any phases. For a product
whose square test fails to separate the terms,
the exact polynomial identity explains the failure.

| Last available stage | Guaranteed \(\Delta\) | Sufficient maximum r |
| ---: | ---: | ---: |
| 1 | 170,290,518 | 13,430,157 |
| 2 | 89,339,563 | 7,045,861 |
| 3 | 8,388,608 | 661,566 |
| 4 | 4,194,316 | 330,778 |

For the first three rows add \(2m,m,0\) dropped
bits respectively to \(sL\), using the conservative
mixed length above. For the fourth subtract k
from \(sL\). The four minima range across shifts
one through ten. The five physical exponents are
so widely separated that none is twice, three
times or five times an earlier one, and a reversed
middle power cannot be another vertex. Hence this
covers the literal exponent schedule for the 40
specified comparisons in the rescaled model.
At the fourth stage any new constraint on distinct
reduced terms in this model requires at least
330,779 observations. This is a lower bound on
the number of terms in a constraint, with no
assumption that each needs a separate expensive
operation.

### Finite challenges

The [lift replay](gfn_additive_lift.py) evaluates
the cyclic derivative on all 2,187 polynomials of
degree below eight with constant one and the other
coefficients in \(\{-1,0,1\}\), modulo \(X^8+1\).
Of these, 1,943 were outside the nonconstant
normalized test, 236 lacked a gap and eight gave
exact squares outside the sufficient bound. It
also checks 60 constructed cyclic squares satisfying
the bound, including the composition with \(X^5\).
The bound matters. Modulo \(X^4+1\), the square
of \(1+X^3\) reduces to \(1-X^2+2X^3\), of odd
degree and hence no polynomial square.

Exact integer factorization on all 1,104 signed
forms through degree 24 found 533 classes including
one for the 24 geometric rows and eight exceptional
classes of size four. Through degree nine, a
separate coefficient recurrence and multiplication
checked all 10,296 unordered pairs and found
104 square products, exactly as classified. An
independent signed cyclotomic calculation compared
444,160 possible inverse pairs after matching the
first coefficient. With (phase order, maximum degree)
equal to (4,18), (8,15), (16,10), enumerate
\(1\le m<n\le k\) with \(m+k\) in range and all
a,c,d in the phase group. It found 68 equalities,
all of the displayed exceptional form.

## Reproduction and decision

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_additive_inputs.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_additive_prefix.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_additive_lift.py
~~~

The three final low-priority M4 replays used 2.88,
.16 and .36 CPU seconds respectively. Including an
earlier factorization replay and a search for wrapped
counterexamples the parent used 5.59 CPU / 5.80 wall
seconds, peak RSS 72,024,064 bytes. The independent
pilots and algebra checks used .64, .41 and 3.99
CPU seconds. A separate proof audit tightened the
cyclic bound from \(3d'h^3\) to \(2d'h^2\).
No GPU, cloud expense or target-sized verdict.

Retire the tested ranking rules. Credited time
saving **0%**, speedup **1.0000×**. Retain the
[shift-one](gfn_disjoint_grid.md) and
[shift-four](gfn_shift_four.md) inventories of
3,814,565 and 3,717,087 distinct 40-bit survivors
as separate alternatives. The full 79-bit supply,
hazard and completion assumptions are conditional.
The [50% campaign projections](gfn_order_remainders.md)
include screening, retries, recovery, proof,
independent replay and audit. Nominal and 99% of
modeled density give 99,994.99 / 100,986.46 T4-years
at archived rates, 114,396.70 / 115,537.09 at recent
peaks and 115,810.69 / 116,965.24 at adverse ratios.

An exploratory independent check used four-term
polynomials whose four exponents have six distinct
positive differences. Normalize the first coefficient
to one, choose all other signs, orient the first
gap shorter than the last, and limit degree to 41.
On 36,504 polynomials the reduced ratios at X = 17
had 336 direct and 772 inverse collision pairs. Every
collision matched a signed trinomial in that degree
range. Cross products have difference coefficients
of magnitude at most eight, making evaluation at 17
exact for equality. Omitting the leading sign in
the normalized reversal broke the control. These
pilot checks used another .20 CPU seconds and at
most 34,897,920 bytes. Next test the reduction by
polynomial gcd on fresh degrees and seek a proof
for inverse ratios before pricing any four-term rule.
