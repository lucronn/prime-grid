# A reciprocal that survives the cyclic reduction

## Protocol · 2026-12-19

Use the [shared rectangular design](prime_row_shared.md)
and compare a new reciprocal product with the ordinary
finite Euler and Jacobi products. Require equality at
the actual accepted residues and both public quotient
widths. Distinguish equality of low coefficients from
equality after cyclic reduction. Charge any high-degree
carry and any extra guard. A formula for the entire
product with an unpriced correction fails the acquisition
test.

Let \(R=s/96,\ l=2^{21}-1,\ L=lR=CM\) with \(C\)
odd and \(M=2^a\). Put
\[
 F(z)=\sum_j z^{j(3j-1)/2},\quad
 G(z)=\sum_j z^{8j^2+3j},\quad H_0=FG .
\]
Both indices are bilateral. Test whether \(D=1/H_0\)
is the binary product of \(1+z^n\) over
\[
 S=\{n>0:\ n=\pm1,\pm3,\pm7\bmod16
                     \ \text{or}\ n=16\bmod32\}.
\]
Use \(D_N\) for this product through \(n=N\).
Try deleting all indices divisible by \(l\), giving
\(Q_N\). Predict that \(D_L\) is supported only on
primitive odd-order components and eight dyadic
shifts, while \(Q_L=1\) in both public quotients.
Inspect the ordinary product \(Q_L H_0\) at all
requested indices below \(L\) and the entire high
carry after cyclic reduction. Verify the formal
identity also for proper odd divisors that stabilize
\(S\). Compare the projection at \(L/2\) and \(L/4\)
to the whole-period value.

### Replay plan

* For \(C=1,3,5,\ldots,31\) and \(M=32,64,128,256\)
  use direct binary cyclic products and compare the
  predicted primitive projector, support, rank and
  the two-term ambiguity of the reciprocal. Test
  the first-zero thresholds of both original finite
  products and their product before folding. Check
  the actual binary prefixes through 2,048 against
  an independent enumeration of the quadratic forms.
* Compare \(Q_N\) at \(N=L,L/2,L/4\) for
  \(l=31,63,127,255\) with \(C=l\) and
  \(M=32,64,128,256,512\). Use the exact quotient
  by the binary cyclotomic polynomial at order \(l\)
  with its full dyadic multiplicity. Also take
  \(l=31,\ C/l=3,5,31\) on reduced panels for the
  nonprimitive root issue. Try \(l=7\), which fails
  to preserve the odd classes in \(S\). Verify an
  actual high carry when the desired low coefficients
  vanish. Include separate checks for the periods
  and rank of the degree-21 and degree-42 symbols.
* Compare full unary clips to the original shared
  cuts on the small two-guard sample. Include the
  index \(2l-1\) as a third guard in a fresh sample
  with \(l=3,\ p_g=11,17,23\), estimating the
  updated price for one more physical guard by a
  certified small prime and directed arithmetic.
  Test the half-cut formula and its one-coordinate
  square-root version, Gaussian first corrections,
  and the \(R=6208\) repeated-squaring panel proposed
  by an independent reviewer. Use capped single-thread
  local arithmetic. No production coefficients.

### Additional controls before the second replay

For \(l=31,\ R=31\cdot64\), propagate the low block
and XOR of all overflow blocks separately, starting with
two full unary clips. Test every residue \(31\nmid r\).
Check the quarter-period involution prediction
\(Q_{L/4}^2=1\) at \(M=512\) separately from equality
to one. For the ordinary first tail band test both
series at every cut from 1 through 128 and all offsets
through the cut. Use Gaussian polynomials with
\(1\le N\le16\) on both sides and all pairs of those
cuts. Check every index below periods 64, 128, 256
and 512 for the half-cut sum. Compare omitting the
residue filter and dropping the correction. Repeat
the small extra-guard design on four slopes, checking
the new prime by trial division. Also test the option
of reassigning one existing inert prime \(2l/3<p<l\)
and sacrificing exactly one index. Use a toy
\(l=13,p=11\) over a complete period of quotient
residues to check the exceptions at that prime.

### Quarter projection test before taking a new panel

Use the independent [quarter identity](prime_shared_collapse.md),
equations (6)–(10). First compare the product, additive
base, full expansion, cubic omission and uniqueness
in the primitive binary component at every eligible
order for \(l=31,63,\ b=1,3,\ M=512\). Use at least
32 guard bits for poles. Next impose \(l\mid D=R/4\),
and use \(l=b=31,\ M=512\). With \(r=5\bmod16\)
coprime to \(l\), I predict that at each such residue
modulo \(R\) only the class \(n=1\bmod16\) is needed
in the sum over pairs
\[
          0\le n,v<D,\qquad nv=r\bmod D.
\]
Put \(a=(nv-r)/D,\ U=T^{1/4},\
\lambda(j)=U^j/(1+U^j)\). The proposed summand is
\[
 \frac{U^a\left((a\bmod2)+\lambda(n)+\lambda(v)\right)}
 {(1+U^n)(1+U^v)} .
\]
Compare every such address against a directly
multiplied quarter product at a degree-five root
and its third power. Test dropping the parity term
and using an already paired class. Include nonunit
pairs in the test by also taking \(b=3l\), with
one phase sufficient if a second full product would
be expensive. Reject on any discrepancy. Distinguish
the quarter factor from the original clipped norm.

For the physical post-symmetry count, test the
residues of \(-5/16\) at 337 and \(+5/16\) at
7 for square obstructions, and check the entire
public symbol order. These tests concern whether
an individual remaining summand is nonzero.

## A nonzero cyclic reciprocal

All coefficient operations below are binary. The
[ordinary products](prime_shared_collapse.md) vanish
on the cycle before their factor lengths reach the
required coefficient cut. Their reciprocal behaves
differently. Indeed the product over odd positive
indices is \(F(z)/F(z^2)=1/F(z)\). In the Jacobi
product for \(G\), invert the multiples of 16 by
the same identity at \(z^{16}\). The odd classes
5 and 11 cancel against the odd product. Thus
\[
           \frac{1}{H_0(z)}=\prod_{n\in S}(1+z^n).
\]
This is an ordinary formal power series identity.
The individual finite products need separate
analysis on the cycle.

Write \(R=Mb,\ C=lb\) with \(b\) odd, and let
\(\operatorname{rad}(C)\) be the product of its
distinct prime divisors. For \(M\ge32\) the finite
reciprocal satisfies
\[
 \begin{aligned}
 e_C(z)&=\sum_{\substack{0\le j<C\\
                 (j,C)=C/\operatorname{rad}(C)}}z^{jM},\\
 D_L(z)&=e_C(z)\sum_{i=0}^7 z^{(2i+1)L/16}
                           \pmod{1+z^L}.                 \tag{1}
 \end{aligned}
\]
Here \(e_C\) selects roots of exact odd order \(C\).
For example, take the product over primes \(p\mid C\)
of \(\sum_{i=1}^{p-1}z^{iL/p}\). Each sum is one
if the root order contains the full \(p\)-part of
\(C\) and zero otherwise. CRT expands the product
into the displayed sum. It is constant through each
root's full multiplicity because its exponents are
multiples of \(M\).

At an odd-order root \(\zeta\) of order \(q\mid C\)
write \(z=\zeta u,\ u=1+x,\ x^M=0\). For a fixed
\(\rho\in S\bmod M\) in \(0<\rho<M\), the \(C\)
indices \(n=\rho+jM\) visit every residue modulo
\(q\) exactly \(C/q\) times. Their product is
\((1+u^{q\rho})^{C/q}\). There are \(12M/32\)
odd classes counted with multiplicity and \(M/32\)
indices of valuation four. Total vanishing order
is \(7MC/(8q)\). For \(q<C\) this exceeds \(M\).

At \(q=C\) put \(v=u^C,\ N=M/32\). For each
\(e\in S\cap[1,31]\) put \(f=2^{v_2(e)}\).
After dividing each factor by \((1+v)^f\),
the product over \(e+32j,\ 0\le j<N\) agrees
with the first normalized factor to power \(N\)
through precision \((32-f)N/2\) in \(1+v\).
For \(N=1\) this is exact. Pair the two halves.
Corresponding units differ first at order
\(16N-f\), so one can square the half product
and double its induction precision. This gives
at least \(M/4\) relative precision, while only
\(M/8\) is needed after restoring the common
zeros. The 13 base factors modulo \(1+v^{32}\)
have bitmask 0x44444444, with exponents
\(2,6,\ldots,30\). Raising to power \(N\)
proves (1).

The binary weight is **\(8\varphi(\operatorname{rad} C)\)**.
I initially used \(8\varphi(C)\). The first test
caught this error at a repeated prime power.
The rank of multiplication is \(\varphi(C)M/8\),
from the vanishing order at each primitive root.
For a public symbol of degree \(d_*=21,42\) it is
\(d_*\varphi(C)M/(8\varphi(l))\), since the
primitive \(C\)-th roots map uniformly to primitive
\(l\)-th roots under the \(R\)-th power. In both
cases \(1+z^{L/8}\) annihilates the result. At any
sampled residue \(r<R/60\), the second monomial
of \(z^{r+iR}(1+z^{L/8})\) is outside the entire
sampling interval modulo \(R\). The first monomials
can change every bit of the word. Multiplication
by this reciprocal therefore loses the requested
information on arbitrary inputs. This argument
allows special relations on the actual theta inputs.

## Removing a complete subprogression

Let \(h\mid l\) preserve \(S\) under multiplication
modulo 32. This includes \(l,49,127,337\). Delete
multiples of \(h\) in \(D_L\), obtaining \(Q_L^{(h)}\).
Use \(Q_L=Q_L^{(l)}\). The ordinary prefix and
the public remainder obey different identities:
\[
 Q_L^{(h)} H_0(z)=H_0(z^h)\pmod{z^L},\qquad
 Q_L^{(h)}=1\pmod{g_*(z^R)}\quad(M\ge64).                 \tag{2}
\]
The first follows by deleting exactly the reciprocal
at \(z^h\). For the second, every public root has
order \(q\) with \(q/(q,R)=l\). In the grouping
by \(\rho\) used above, the excluded factors visit
the subgroup of order \(q/h\). With \(a_0=q/h\)
the remaining product at \(\rho\) is
\[
 \left(\frac{1+u^{a_0h\rho}}{1+u^{a_0\rho}}\right)^{C/q}.
\]
Cancel the polynomial ratio before reducing the
precision. Multiplication by \(h\) permutes the
allowed \(\rho\)'s. Write \(h\rho=\rho'+jM\)
and permute the denominators to \(\rho'\).
Since \(a_0\) is odd and \(f=2^{v_2(\rho)}=1,16\),
the resulting ratio before the outer power is
\[
  \frac{1+u^{a_0(\rho'+jM)}}{1+u^{a_0\rho'}}
         =1+(j\bmod2)x^{M-f}\pmod{x^M}.
\]
Indeed \(u^{a_0\rho'}/(1+u^{a_0\rho'})\) begins
with \(x^{-f}+O(1)\). Pair \(\rho,M-\rho\).
Their two floors sum to \(h-1\), even. There
is no fixed point in \(S\) for \(M\ge64\),
and the two corrections multiply to one.
The independent [half-period proof](prime_shared_collapse.md)
gives \(Q_{L/2}=1\) at \(M\ge256\) for the
physical \(l\).

At every actual requested index \(r+iR\), \(7\mid R\)
and \(7\nmid r\) since \(A=1\bmod7\). With \(h=l\),
the first identity makes all those low coefficients
zero, including when \(H_0\) is replaced by the
product of both full clips below \(L\). The second
identity gives exactly the original answer after
folding. **The entire word comes from the high carry.**
This holds for both quotients. With the full guard
below, the [shared nonzero-output bound](prime_row_shared.md)
still gives over \(2^{k+396}\) nonzero corrections
on more than .575 of slopes under Dirichlet GRH.
There is no need to materialize the carry for every
address if a direct scalar evaluation becomes available.

## Full clips with one further guard

For the original construction the [corner analysis](prime_shared_cut.md)
allows extending both clips through \(L-R/2\)
exactly. Taking both through \(L-1\) permits
one additional wrap, at \(2l-1\). A separate
corner product repairs it. Alternatively assign
the next inert prime 74,183,633 to \(2l-1\),
using the same CRT rule and accepting only
valuation one. In normalized exponents the full
product has degree at most \(2L-2\). Every
index \(r+iR\) therefore has \(0\le i\le2l-1\).
Each \(i\ge l\) has no representations and all
wanted representations fit in the two clips.
This makes the cyclic product exact at all
accepted anchors without an extra corner read.

The [census](prime_row_wheel.c) with the full
option and the [directed pricing code](prime_row_shared.py)
give the following extension of the [shared schedule](prime_row_shared.md).
The same \(H,k,K,J\), digit interval, anchor law,
slope law, prime supply proof and proof strategy
apply, with the new wheel and \(d\) substituted.

| Quantity | Full clips with the final guard |
|---|---:|
| Guards, bits of \(P\), bits of \(W\) | 2,097,151 · 52,002,530 · 55,025,892 |
| Lower and upper numerators of \(2W/\varphi(2W)\) | 2,084,512,095,583,978,506 · 2,084,512,095,586,322,913 |
| Upper reciprocal mass numerator | 7,894,099,124,832,308 |
| Lower survival numerator | 64,580,536,727,503,621 |
| \(\ell,d,3d-H\) | 55,026,349 · 111,070,071 · 1,017,373 |
| Acceptance lower | .8962349852 |
| Mean bracket | .26347452754–.26347458833 |
| Second factorial moment upper | .06941884851 |
| Extra ordinary mark allowance per read | .000000140181 |
| Four 21-bit or three 42-bit replies, net floors | .51778291 · .51935212 |
| Three 21-bit or two 42-bit replies, net floors | .44024951 · .39525413 |
| Squares and linear operations per proof path | 553,315,605 · 774,438,373 |

The four census numerators use denominator \(2^{56}\).
The prime lower count per position at fixed slope
exceeds \(2^{k+374}\) on accepted anchors. The
same inclusion and exclusion works because
\((l+1)^5=2^{105}\) and the gaps remain below
the base cutoff. Bounds assume Dirichlet GRH,
zero prior exclusions, exact acquisition and the
.002002 execution debit. The proof and independent
signed replay add at most .452 projected seconds
in total at .0066899224 seconds per square and
up to .001 per linear operation. With the 75-day
reserve, two hours for setup and 12–60 seconds
for proof inputs, **16,096,586–17,645,511 seconds**
remain for setup overruns, acquisition, validation,
retries and decoding. Packed random input caps
are 5,335,860,339 and 4,007,085,779 bytes. The
guard list still fits in 8 MiB and \(P^2\) uses
at most 104,005,060 bits. Actual CRT construction,
memory traffic and coefficient reads need pricing.

An alternative from independent review keeps the
old wheel length. Repurpose \(p=2097143\), the
largest inert prime below \(l\), assigning
\(A_0=2l-1,\ s=-1\bmod p\). This replaces the
conditions at \(p\) alone. The three multiples
occur at 4,194,301, 2,097,158 and 15. The middle
one already has its own old guard. Require
\((A+(2l-1)s)/p\ne0,-2\bmod p\), so the last
and first are representation-free. This costs
one interior position and two forbidden anchor
classes. It is unnecessary for the quoted schedule.

## Direct controls

The [inverse replay](prime_shared_inverse.py) checked
122,880 finite factor endpoints, 64 projector formulas
and ranks, and 15 direct matrix ranks. Twelve
cases distinguished the corrected weight from
the rank-based guess. At the actual public order
and multiplicity 32, the two lifted quotient ranks
were 84 and 168. At all 22 eligible full-period
panels with \(M\ge64\), and all eight half-period
panels with \(M\ge256\), the public unit formula
held. All seven \(M=32\) full panels failed it.
The nonpreserving class \(l=7\) failed all five
full panels. None of the 29 quarter products
was one. All four \(M=512\) quarters squared to
one. The raw degree-775,741 carry had weight
1,017 before the final reduction and 795 afterwards.
On \(R=31\cdot64\), all 1,920 tested nonmultiple
addresses had nonzero replies supplied entirely
by the propagated carry.

The [boundary replay](prime_shared_replay.py) found
nine wrong full-clip answers among 109 accepted
old-wheel toy reads. The corner repair fixed all
nine. All 27 accepted three-guard reads agreed
directly. Three of five rejected three-guard reads
would have been wrong. All 16,512 first-band
coefficients, 576 Gaussian weights, 32 finite
identities and 256 paired first errors agreed.
The half-cut formula agreed on 960 coefficients
and its square-root version on all 476 positive
prefixes. Omitting the correction changed 259 bits,
and omitting its residue filter changed 224.
On the [Frobenius panel](prime_shared_orbit.md)
217 actual preimages gave 55 ones, including
all 45 primes. All 35 guard strikes and 2,982
translated collisions agreed with the predicted
congruences. The physical preimage estimates
are conditional mathematical bounds.

The quarter projection, its controls and reproduction
commands are in [the scalar calculation](prime_shared_scalar.md).

### Follow-up control for nonunit pairs

For the nonunit panel \(D=3\cdot31\cdot128\) test
the geometric reduction to one term per admissible
first index. Take 16 residues \(r=5\bmod16\) coprime
to 31 and divisible by 3, with each of the four
\(D\)-shifts. Check all admissible first indices
in those rows. Count the direct terms and the
collapsed terms, require the totient formula and
compare the derivative contribution separately
for each first index. Use both phases on the same
rows. A negative control keeps the first partner
without changing the first index or the quotient.




