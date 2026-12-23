# One witness for every multiplication and the terminal proof

## Protocol · December 21, 2026

The [physical exponent check](gfn_prefix_physical.md) varies the
first entry, then uses literal three for all later products.
First quantify the loss when requiring the terminal tests
in that family. Then vary **one common witness** in place of
three throughout the entire computation, including every
multiply and terminal condition. Require every state to have
its original order on the full-side event. Predict that the
same pair-sign laws suffice at both ends of the mixed power.
At the late end allow windows continuing into the fixed plain
suffix. Count signs and digits involving fixed states carefully.

* A preliminary independent check through odd H below 1,024
  verified 13,949 strict windows. Extend to every odd H from
  3 through 2,047, every strict start, widths one through
  six including those crossing H. Compare the rank of the
  individual power differences and their doubles against
  the equal-bit laws with fixed pairs removed. Check the
  short suffix exponents, possible collisions and slope
  separation. Reject on any failed identity.
* At the [known reduced primes](gfn_transcript_order.md)
  take \((L,d,q)=(2,343,7),(4,71,71)\), \(W=W_*=q\).
  Compare literal updates after changing the initial entry
  versus changing every multiplier. Check terminal sign,
  all retained sides, order and equality counts exhaustively
  for the first family. Include the agent's counterexample
  with \(d=205,s=4,L=2,W=205\).
* For the common witness take 128 distinct variations per
  projection where available. Check the direct powers,
  terminal values, every strict order and the plain suffix
  through three steps. Under the full projection count all
  sign patterns at every two-step window over the complete
  witness coset of the smaller field. Track regular support,
  missed patterns and any extra identities. These reduced
  fields need not meet the large-prime margin. Independently
  compute the early and late position counts on the physical
  grid. Use no new target-sized power and assign no timing
  credit or exclusion based on this comparison.

## Why the terminal constraint matters

Write \(p=1+(2^s d)^L\) prime on the [physical grid](gfn_shift_four.md),
\(L=2^{23},\ 4\le s\le10,\ 2^{39}<2^s d<2^{40}\).
Use \(T=sL,\ F=2^T,\ M=p-1=FWH,\ \ell=\operatorname{bits}(H)\).
For every distinct prime q in d let \(w_q\) be the first
q-power at least \(2^{37}\). Their product \(W_*<2^{369}\)
includes all sides, while W is the retained subproduct.
On the [full-side event](gfn_transcript_order.md#which-witness-information-is-fixed)
write \(3=g^b\) for a generator g. Then b is odd and
\(\gcd(b,M)\mid W_*/\operatorname{rad}(d)\).

In the [previous family](gfn_prefix_lcm.md) start at \(3v\)
for \(v^U=1,\ U=M/m_{\rm all}\) odd. Subsequent multipliers
are literal three. At the exponent H the state is
\[
          y=3^H v^{2^{\ell-1}} .
\]
Taking a power of two permutes the U roots. The sign
\(y^{FW/2}=-1\) leaves exactly \(\gcd(U,W)\) choices.
At the [measured exponent](gfn_prefix_physical.md#results-at-the-timing-point)
\(W\mid U\). In that case the sign survivors have logarithms
\(H(b+Ft)\) for t ranging once over residues modulo W.
All retained side tests pass at exactly
\(\prod_{q\mid W}(w_q-1)\) choices, since each excludes
\(b+Ft=0\bmod w_q\). Exactly \(\varphi(W/\gcd(b,W))\)
have the literal terminal order, and one has the literal
terminal value. Even the sign survivors number at most W,
far below the square-root scale in the earlier comparison.

One cannot justify all strict orders just from
\(\gcd(e_i,H)^2<H\). For the variation over **all** W-th
roots of unity the log perturbation at prefix i ranges over
multiples of \(FH\) modulo M. For every retained q and i,
the exact requirement is \(v_q(be_i)<v_q(H)\). Otherwise
one can change the valuation truncated at \(v_q(M)\) by
adding such a multiple. At \(p=10,758,401,\ d=205,\ s=4\),
\(L=2,\ W=H=205\) in a reduced example, take
\(v=3^{M/W}=1,525,704\bmod p\). The fifth prefix 25 has
gcd 5 with H. Its original order 430,336 changes to
2,151,680, although the terminal order is correct.

## Changing the same witness throughout

Instead set \(X=3u^m\) for arbitrary nonzero field u and
use X at the leading one and every later one. Take either
\(m=2^{24}W_*\) or \(m=FW_*\). For each \(q\mid M\),
\(v_q(m)>v_q(b)\), so X has the same order as three.
**Every exponent** gives its original order, power status
and projection to order m simultaneously. In particular
\(X^{M/(2W)}=3^{M/(2W)}\) since \(2W\mid m\), fixing the
actual endpoint before the retained side checks. At the
larger m even \(X^H=3^H\). At the smaller m only the
specified dyadic projection is guaranteed along the way.
This is a family of valid common witnesses at the same
prime. A deduction requiring the specific multiplier three
can use information outside this family.

Take a window of n steps starting after i bits of H, with
\(1\le i<\ell,\ 1\le n\le2048\). Append zeros after H.
Let \(j=\ell-i,\ e_0=\lfloor H/2^j\rfloor\) and
\(e_a=2^a e_0+c_a\) with \(c_a\) the next a bits.
The states are \(z_a=X^{e_a}\). Use two descriptions.

* **Early.** Take \(m=2^{24}W_*,\ i+n<\ell\). The states
  are monomials in u of distinct degrees below \(m2^{i+n}\).
* **Late.** Take \(m=FW_*\). Because \(M/m\) is odd,
  \(X=3v^{-m2^j}\) gives exactly the same coset as \(3u^m\),
  with m preimages per X. Since \(M\mid mH\),
  \[
    z_a=3^{e_a}v^{m\delta_a},\qquad
    \delta_a=2^a H-2^j e_a
      =\begin{cases}
        2^a(H\bmod 2^{j-a}) & a<j,\\
        0 & a\ge j .
       \end{cases}
  \]
  The nonconstant degrees are distinct because
  \(v_2(\delta_a)=a\) for \(a<j\), and below \(m2^j\).
  The later values are fixed exactly. This replaces a long
  prefix by its short unread suffix within the *same* field.

### All regular signs in a window

For \(a<b'\) read the two quadratic signs of
\(z_{b'}-z_a\) and \(z_{b'}+z_a\). A pair is active if at
least one state varies. Fixed pairs take their known signs.
No two states in these windows agree up to sign. Indeed
the order of X is at least \(M/2^{333}\) and
\(2e_n\le 2^{n+1}H<M/2^{333}\).

Use negative-sign bits. As in the [local laws](gfn_prefix_relation.md#all-constraints-from-the-local-recurrence),
the next difference bit equals the sum of the two current
bits and the next multiplier bit modulo two whenever both
next bits are equal. If an active pair moves to a fixed
pair, the two next bits must differ, one ending H and the
other already in the zero suffix. Thus these laws among
active pairs are closed. Each uses its own plus variable.

**Claim.** These are all the sign laws under the size
conditions below. Write r for twice the number of active
pairs minus the number of active equal-bit laws. The support
has \(2^r\) assignments before imposing any selected output
coordinates. For a subset of signs use the rank of the
projection of this affine space.

To prove it, set \(E=e_{b'}-e_a,\ k=2^{b'}-2^a\).
Remove the known monomial signs. In rational square classes
the two factors \(X^E-1,\ X^E+1\) span precisely the classes
of \(X^E-1,\ X^{2E}-1\). The E are distinct. For an end
index \(b'\) their range lies in
\([\lceil e_{b'}/2\rceil,e_{b'})\), above all earlier
differences. If \(2E\) is another difference, its end must
be \(b'+1\), since \(e_{b'}\le 2E<2e_{b'}\). Its start
exponent must be \(2e_a\) plus the appended bit at \(b'+1\).
This forces start \(a+1\) and equal bits. The converse holds
directly. The label t runs over the union of E and \(2E\),
with one overlap for each law.

Early, the factors \(X^t-1\) are independent in square
classes. A primitive root of order the largest selected t
isolates a simple zero. Substitution of \(X=3u^m\)
preserves simplicity since \(p\nmid m\).

Late, give both labels from an edge the slope \(E/k\),
well defined by the overlap just proved. Write
\(\Delta=Hk-2^j E=\delta_{b'}-\delta_a\ne0\).
The undoubled factor becomes \(3^E v^{m\Delta}-1\),
possibly Laurent. A common nonzero root between different
slopes, allowing both labels to be doubled, would imply
\[
          3^{2H(E k'-E' k)}=1.
\]
Indeed each undoubled monomial at that root is a sign,
and raising to the other edge's signed difference eliminates
v. The contributions from \(e_0\) cancel in the determinant,
so \(0<|Ek'-E'k|<2^{2n}\). H is odd and the order of three
contains F, a contradiction.

Within a slope \(E/k=A/C\) in lowest terms a label t gives
\[
           \left(3^A v^{m(HC-2^j A)}\right)^{t/A}-1 .
\]
Distinct labels give distinct positive integers \(t/A\).
A primitive root of the largest selected order again isolates
a simple nonzero zero. The monomial has nonzero signed
degree of magnitude at most \(m|\Delta|<p\), and
\(t\le 2e_n<p\). No inseparability arises. This proves
independence of the labels, hence the claimed rank. Returning
to the original plus and minus factors keeps the degree
bound below without charging the artificial doubled labels.

## Quantitative guarantee

Let \(A_0=\tfrac12\log_2 M\) and set h to \(i+n\) early
or j late. Use only variable states in the
[digit conditions](gfn_prefix_digits.md#digits-that-can-be-fixed-simultaneously).
Any requested digits of a fixed state must match it.
Let \(\rho_a\) be each allowed density and \(L_a\) its
absolute Fourier sum. It suffices that
\[
 A_0-\log_2 m-h-r-\log_2(n(n+1))-4
           -\sum_a\log_2(L_a/\rho_a)>5000 .
\]
Indeed the total degree of the active sign polynomials is
below \(n(n+1)m2^h\), and nonzero additive frequencies use
distinct positive degrees below \(m2^h\). The
[Fourier proof](gfn_prefix_digits.md#proof-by-fourier-completion)
therefore gives
\[
  \frac{p}{m2^r}\prod_a\rho_a\,(1+\theta),
       \qquad |\theta|<2^{-5000},
\]
distinct common witnesses for each compatible pattern.
The same proof covers an arbitrary subset of sign coordinates
using the projected rank. Even after allowing up to \(2^h\)
witnesses per entering value, more than \(\sqrt p\) distinct
entries remain. This fiber bound follows directly from the
degree of the entering monomial in the parameter and its
m preimages per witness. The result is window by window.
It gives no independence between windows.

For reserve R use early starts satisfying
\(i+n\le A_0-24-R\) and late starts satisfying
\(\ell-i\le A_0-T-R\). The former stay strictly before H
on this grid. The gap has fewer than \(2R+n+25\) units
of length since \(\ell<2A_0-T-\log_2 W+1\).
There are at least \(29L-369\) strict starts, including
windows continuing into the suffix. For digits use
\(R=L\) and the previous digit budgets with the extra
degree allowance there. For signs only use
\(R=r_{\max}+5027+369\), since \(\log_2(n(n+1))<23\).
At n=2,048 the position bounds are

| Data | Reserve R | Starts outside guarantee at most | Fraction at most |
| --- | ---: | ---: | ---: |
| Digits and all pairs | 8,388,608 | 16,779,289 | 6.89742% |
| All pairs | 3,154,196 | 6,310,465 | 2.59403% |
| At most 128 signs | 5,524 | 13,121 | .005394% |

The bounds hold without computing H or its prefix gcds.
They preserve a common varying multiplier and the proof
endpoint. The [one-run bound](gfn_prefix_center.md) instead
keeps the exact multiplier three in the later updates and
varies the entering value. Neither supplies a probability
that a particular input is prime.

## Finite checks and cost

The [checker](gfn_prefix_common.py) passed 55,302 symbolic
windows, 21,384 reaching H including 15,303 continuing
past it. It checked 157,816 active pairs, 107,319 negative
degree differences and 1,187,086 nonzero determinants.
At the two primes 470,597 and 406,586,897 the literal-update
families had respectively 2,401 and 357,911 inputs. Only
7 and 71 passed the terminal sign, 6 and 70 passed the side
and exact order, and one per prime retained the literal value.
The 205 counterexample reproduced.

The common-witness tests passed 10,240 state checks and
16,384 evaluations of the late formula. The smaller
projection changed the H image in 64 and 112 of 128
variations, yet the final proof endpoint agreed every time.
The larger projection fixed H too. Enumerating all 16,807
full-projection witnesses at 470,597 filled every predicted
two-step sign cell. Eight windows had 32 patterns, five
had 64, and the final crossing had 16 with a fixed pair.
The earlier independent strict-window check covered 95,229
pairs, 27,582 doubled overlaps and 13,949 windows.
These are finite checks of the identities and support,
with no extrapolation of prime frequency.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_prefix_common.py
~~~

One low-priority M4 run took 2.30 CPU / 2.41 wall seconds,
peak 36,585,472 bytes. Independent symbolic and counterexample
checks used .37 CPU / .46 wall seconds, peak 16,728,064 bytes.
No new large power, GPU, cloud use or candidate test. Credit
0% time saved and retain the [matched prices](gfn_ring_sustained.md#combined-cost-at-matched-discovery-odds).
A new early screen would need some feature that distinguishes
the specific integer three from all these alternative witnesses,
or a relation beyond the local signs and permitted digits.
