# Aggregating whole families of lifted low words

## Protocol · 2026-12-20

Use the [guarded progression](prime_norm_window_progressions.md)
with 32,768 ranks, all four translates, no prior exclusions and
the complete signed box. Fix only the low \(s\) bits of the free
coordinate, with \(S=2^s\) dividing \(A=2^{110730963}\).
Try one polynomial calculation in place of all
\(A/S\) fine-word lattice reductions. Use exact arithmetic and
a single low-priority local thread. Keep physical sizes symbolic.

* With \(x=x_0+Su,\ v=v_0+Sj,\ V=9j\), reduce powers of \(V\)
  using the exact equation. Test a triangular coefficient lattice
  from powers of the linear digit divided by \(S\). Predict an
  index gain of \(S^{k^2}\) through spatial degree \(k\) for each
  fixed pair of rank and translate powers. Require a strict
  weighted one-norm certificate, an exact determinant and
  unimodular reduction. Check the dependence on signed carries.
* Share one polynomial over **all ranks and translates**. Give
  rank weight one and translate weight two in the degree cutoff.
  Try removing exceptional translate and rank factors by a
  primitive integral representative. Check repeated factors,
  all four translate weights, multiple sites in one coarse word,
  both coordinate signs, and empty and excluded points. Compare
  with direct enumeration on small boxes and planted larger
  examples. Require a counterexample to dropping a zero
  specialization or the translate displacement. Reject a proposed
  identity on the first disagreement.
* Price all coarse addresses, reductions, final specializations,
  clipping and equality tests. Compare the dyadic family to the
  [real segment](prime_norm_window_hulls.md) and charge proof,
  independent replay and all acquisition in the current schedule.
  These are arithmetic identity tests, with no predictive fitting
  or use of a prime-label holdout.

### Refinement after the first miniature replay

The first determinant check failed on the mixed leading monomial.
In the homogeneous quotient \(V^2=-18u^2\) its multiplier needs
\(+18b u\), where \(b\) is the preceding mixed coefficient.
The corrected 75 families passed. In the degree sweep retain all
formal powers of the translate. The proof of integrality when
dividing out an exceptional band uses an identity in the formal
variable before specialization. Cross-check the power
sums through degree 32 and test the actual XOR of the address bits
after each of six translate masks.

## Result

For one quartet a single degree-four calculation with 35 columns
covers a supplied residue \(v\bmod 2^{96055763}\). It combines
**\(2^{14675200}\) fine words**, including every rank, all four
translates, both signs and the uncertain words of the earlier
[nearest-plane test](prime_norm_window_progressions.md). The
calculation produces an exact polynomial for the entire family.
It can require up to \(4n\) small-degree specializations to recover
the clipped sites. No short-row omission is needed.

This differs from the [real segment polynomial](prime_norm_window_hulls.md)
in the address, the divisibility used to obtain small coefficients
and the simultaneous translate variable. Each family is scattered
throughout the full signed box. Its low word is common to all four
bands. The first certified precision still exceeds 83 million bits
at every degree in this lattice. Explicit family traversal fails
the calendar.

## Integer-valued rows from the next lift

Use \(r=166096404,\ T=2^r,\ A=2^{110730963},\ K=AWJ\),
\(P=T^2/2^{18}\) and \(n=32768\) from the
[linear draw](prime_norm_window_strips.md). The wheel covers primes
5 through \(2^{25}\) and \(J\) is the guard product. For one
quartet with base \(t_0\) the tested equalities are
\[
 F(x,v)=2x^2+x+9v^2-2v=t_0+iK+dP,
 \quad 0\le i<n,\quad 0\le d<4 .
\]
The signed box \([-T/8,T/8)^2\) contains all physical sites.
Take \(S=2^s\mid A,\ H=T/(8S)\). Given \(0\le v_0<S\),
the odd difference quotient of \(2x^2+x\) gives a unique
\(0\le x_0<S\) with \(F(x_0,v_0)=t_0\bmod S\). Set
\[
\begin{aligned}
 x&=x_0+Su,\quad v=v_0+Sj,\quad V=9j,\qquad -H\le u,j<H,\\
 L&=4x_0+1,\quad D=18v_0-2,\quad
 \tau=(t_0-F(x_0,v_0))/S,\\
 Q&=9Lu+DV-9\tau-9(K/S)i .
\end{aligned}
\]
The ordinary equality is the primitive equation
\[
 G=S(18u^2+V^2)+Q-9(P/S)d=0 .                   \tag{1}
\]
Its coefficients include \(S\) and the odd integer \(9L\).
As \(S^2\mid P\), every site has
\[
 Q/S=-18u^2-V^2+9(P/S^2)d .
\]
This supplies an integral polynomial representative for every
power of the divided digit on the conic. Reduce powers of \(V\)
using (1), keeping only \(1,V\). This operation is over the
rationals. The coefficient of \(V^2\) in (1) is constant, so
taking normal forms commutes with specialization in \(i,d\).

Give \(u,V,i\) degree one and \(d\) degree two. At cutoff \(p\)
the column keys are
\[
 i^\alpha d^\beta u^{k-h}V^h,\quad
 \alpha+2\beta+k\le p,\qquad h=0,\ldots,\min(1,k).
\]
The coefficient weights are \(n^\alpha4^\beta H^k9^h\). The
relation preserves the cutoff. In *spatial* degree, the leading
rule is simply \(V^2=-18u^2\). Use the following rows, multiplied
by each allowed \(i^\alpha d^\beta\).

* At degree zero use one.
* At degree \(k\ge1\), the top coefficients of \(Q^k\) are the
  pair of \(u^k,u^{k-1}V\) obtained from \((9L+D\omega)^k\)
  with \(\omega^2=-18\). Its first coefficient is odd. Multiply
  \((Q/S)^k\) by an integer inverse of this coefficient modulo
  \(S^k\) and subtract integer monomials to make the first top
  coefficient \(S^{-k}\). The other is an integer multiple of
  \(S^{-k}\).
* Write \(a+b\omega=(9L+D\omega)^{k-1}\). The second row starts
  with \((aV+18bu)(Q/S)^{k-1}\). Its top pair is
  \((0,(a^2+18b^2)/S^{k-1})\). The numerator is odd. Normalize
  it as before, leaving \((0,S^{-(k-1)})\). At \(k=1\) take \(V\).

All these rows retain integral representatives modulo (1). The
top two-by-two determinant is \(S^{-(2k-1)}\). Lower spatial
degrees may change the rank or band but leave the full determinant
triangular in these blocks. The implementation uses common scale
\(S^{2p}\), since each multiplication by \(Q/S\) and subsequent
reduction costs at most two powers of \(S\).

## Size and exact decoding

Let \(k_{\alpha\beta}=p-\alpha-2\beta\) and sum only over
nonnegative cutoffs. Define
\[
\begin{aligned}
 m&=\sum(2k_{\alpha\beta}+1)=\binom{p+3}3,\quad
 a_*=\sum k_{\alpha\beta}^2=\binom{p+3}4,\\
 b_*&=\sum k_{\alpha\beta}=
       (m-\lfloor(p+2)^2/4\rfloor)/2,\\
 \sum\alpha(2k_{\alpha\beta}+1)&=a_*,\quad
 \sum\beta(2k_{\alpha\beta}+1)=(a_*-b_*)/2 .
\end{aligned}
\]
For example the generating function of \(m\) is
\((1+z)/((1-z)^3(1-z^2))=(1-z)^{-4}\). Replacing
\(2k+1\) by \(k^2\) or weighting by \(\alpha\) gives
\(z/(1-z)^5\). Direct summation gives the other two identities.
The weighted determinant before clearing denominators is
\[
 \mathcal D=S^{-a_*}H^{a_*+b_*}9^{b_*}
             n^{a_*}4^{(a_*-b_*)/2}.
\]
A sufficient LLL condition is
\(\sqrt m\,2^{(m-1)/4}\mathcal D^{1/m}<1\).
The replay upper bounds \(\log_2 9\) by four and rounds
\(\log_2 m\) up. The resulting nonzero normal form has weighted
one-norm below one and integral values at every true site.
It therefore vanishes there. A full basis of such rows proves
the whole family empty, since the evaluation vector contains one.

### Zero specializations

First remove every factor \(d-d_*\) common to the normal form
at a requested translate \(d_*\). To prove integrality survives,
choose an integral representative \(B\) of the current form.
At \(d_*\), \(B\) is divisible over the rationals by the
specialized \(G\). This polynomial is primitive by \(S\) and
\(9L\). Gauss's lemma gives an **integral** quotient \(C\).
Then \((B-CG)/(d-d_*)\) is an integral polynomial representing
the divided normal form. Multiplication by \(d-d_*\) increases
the weighted one-norm by at least \(4-|d_*|\ge1\), by the reverse
triangle inequality. Thus the divided form is still strictly
small. Repeat to full multiplicity before substituting \(d_*\).
Apply the same argument at the desired rank \(i_*\), with
\(n-|i_*|\ge1\). The replay computes the first nonzero Taylor
coefficient at each step. Keeping the formal translate powers
lets the argument reach even the exceptional translates.

Write the specialized relation as \(a(u)+Vb(u)\) and (1) as
\(SV^2+DV-Z(u)=0\). The nonzero eliminant is
\[
                 Sa(u)^2-Da(u)b(u)-Z(u)b(u)^2 .
\]
Its degree is at most \(2p\). If \(b\ne0\), identically zero
would give a real rational root in \(V\) for all sufficiently
large real \(u\), impossible since the conic is bounded.
When \(b=0\) the assertion follows from \(a\ne0\).
Isolate the integer roots, recover both possible \(V\)'s from
the quadratic and check \(9\mid V\), both half-open clips,
the specialized relation and the original equality. This also
handles common zeros of \(a,b\). Count every retained pair,
including repeats of a rank. The binary decision uses parity
and the terminal address uses the XOR of \(4i+d\).

## Physical comparison

| Degree | Columns | Low bits supplied | Fine bits combined |
| ---: | ---: | ---: | ---: |
| 2 | 10 | 102,213,180 | 8,517,783 |
| 3 | 20 | 98,760,034 | 11,970,929 |
| 4 | 35 | 96,055,763 | 14,675,200 |
| 8 | 165 | 91,011,745 | 19,719,218 |
| 16 | 969 | 87,547,189 | 23,183,774 |
| 128 | 366,145 | 83,686,041 | 27,044,922 |
| 789 | 82,485,480 | 83,205,340 | 27,525,623 |

The last row minimizes the sufficient cutoff over degrees one
through 65,536. Each row assumes a known quartet and needs no
rank, translate, sign or chart bits. The
[real cubic](prime_norm_window_hulls.md) used 97,703,799 address
bits including group and chart metadata, with dimension 16.
The higher-degree real methods also approach half the coordinate
length. These calculations concern different supplied families.

Even unrestricted basis selection in the displayed dyadic lattice
cannot achieve strict smallness for \(s\le83048200\). Take the
highest spatial degree \(k\) used in any nonzero integer row
combination. Its top blocks are invertible, and at least one
coefficient has magnitude at least \(S^{-k}\). The weighted
one-norm is at least \((H/S)^k\), including one at degree zero.
For \(2s\le r-3\) this is at least one. The obstruction concerns
this lattice and this certificate. Direct aggregation of its
outputs without visiting each family is still open.

At fixed degree the per-family work is polynomial in input
length for computing the modular root, building and reducing
the basis and each of at most \(4n\) specializations, including
integer-root recovery. An explicit quartic scan still requires
\(2^{96055763}\) family calculations per quartet, even charging
no cost for specializations. The [23-bit schedule](prime_norm_window_zero.md)
allows 19,018,314.47 seconds for acquisition and other work
after input and setup, positions, the 75-day reserve, projected
2,444,125.94 T4 seconds for a deterministic proof and 2,555,016.36
for independent replay. Its .500027405556 floor depends on timely
exact answers and the stated Dirichlet GRH model. The
[direct projection](prime_norm_window_reciprocal.md) remains
about 138,222 years for 50% with one T4 and a concurrent M4 thread.

## Replay

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_liftfamilies.py
~~~

The [replay](prime_norm_window_liftfamilies.py) uses seed 271.
On 72 small families direct clipped enumeration checked 68 sites.
Three 120-bit planted families used the sufficient cutoffs at
degrees two, three and four. Their expected planted lists matched
the recovered lists. The small examples use selected shifts and
rank strides to stress the algebra. Their frequencies do not
estimate physical success probabilities.

* The 75 families included six empty and two with multiple sites.
  In four cases every row was strictly short. All 1,033 short
  rows passed evaluation at the expected sites.
* The first row per family gave 71 sites across 1,248
  specializations, including 32 negative \(x\)'s and 35 negative
  \(v\)'s. Ignoring the translate displacement loses 50 of the
  sites. Six recovered roots failed an intentionally shortened
  clip. All 450 masked XOR comparisons passed.
* Multiplying the relation by repeated rank and translate
  factors at each of the 71 sites forced zero specializations.
  Removing the factors recovered all sites. The artificial
  products test extraction after division. Their own weighted
  norms need not be small.

The final run used .53 user and .02 system CPU seconds, .58 wall
seconds, and 37,535,744 bytes peak RSS. The initial failed
determinant check and two intermediate replays used .17, .58 and
.59 CPU seconds and .25, .60 and .69 wall seconds. The four
runs total 1.89 CPU and 2.12 summed wall seconds on one
low-priority M4 thread. No physical candidates, training,
inference, GPU or cloud work. The miniatures directly check
the formulas. Independent target-scale validation remains open.
The next test is to eliminate the low residue before constructing
the short relations, with both the integral certificate and the
rank/translate weights preserved.
