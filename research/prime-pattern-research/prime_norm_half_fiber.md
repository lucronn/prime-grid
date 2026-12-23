# Binary sections after aligning all geometric rows

## Protocol · 2026-12-19

Test a sparse binary-section implementation for the
[one-batch reader](prime_norm_half_tags.md). Sum all
eight shifted series in each group before taking
sections. Permit every cancellation, all coordinates
of the extension field together and every denominator
phase. Ask whether an explicit list of the nonzero
coefficients remaining through the actual target can
fit the 365-day traffic allowance. Try to prove a
simultaneous bound at all depths by translating all
anchors by one common integer. Compare with the much
easier mask-only calculation. Keep the single desired
coefficient and the cost of representing a full section
distinct.

* At a binary step with denominator \(1+\alpha z^g\)
  test the even-gap rule and the odd-gap rule with
  phase squaring, the correct carry on a shift and
  the corresponding numerator update. Compare direct
  restricted coefficient lists with the recurrence
  on \(E^7\) over the binary field of dimension four.
  Try strides 1 through 12, both target parities,
  depths through seven with a common cutoff of 255.
  Force a wrong phase, a dropped carry and a missing
  term. Confirm the physical 22-element phase orbit.
* Take two and three small rows with
  \(N_i=127+480(a+i\Delta)\), \(0\le a<8\), four
  slots, fixed \(\Delta=9,10,11\) in order.
  Use the first 8 or 12 weights of the 16-element power
  list in reverse within each row. Align at the largest
  terminal index. Enumerate every anchor tuple, compare
  to positive norm counts and compute exact sparse
  prefix lengths after cancellation. Verify the fiber
  count, translation increment, target residues and
  nested bounds at all depths through 12 and limits
  1, 2 and 4. Require a counterexample to treating
  all translated targets as retaining the same residue
  after the common power of two is exhausted.
* At full size try \(2^{67}\) entries with a \(2^{-60}\)
  exceptional-draw allowance over both groups. Check
  the all-zero proposal separately and account for the
  true prime supply and proof costs as before. Test
  only this explicit acquisition route.

### Follow-up on numerator storage

The initial full-section replay passed. An independent
prime-researcher audit emphasized that a sparse
numerator can generate a dense prefix. Also clear
the updated geometric denominators for all rows
jointly. Check support amplification before and
after the last active shift and include a strict
amplification case. Price the early sections with
a bound on the product of the finite geometric
lengths. For later sections charge the rare event
of a slope divisible by \(2^{128}\).

## The phase is short, the surviving section is long

For the [two groups of eight rows](prime_norm_half_tags.md),
except on a set of probability below \(2^{-60}\), **every
nonzero group answer has more than \(2^{67}\) nonzero
coefficients in its target section through the desired
index at every depth from zero through 283,618,486**.
The same result holds after multiplying the section by
the product of the remaining geometric denominators.
This is a bound on the actual combined coefficients.
It allows all cancellations within each group. It
requires no assumption on the distribution of primes.

For a series \(P\) let \(C_e P\) keep coefficients
\(2i+e\) at new indices \(i\), \(e=0,1\). Apply the
binary section to \(P/(1+\alpha z^g)\). If \(g\) is
even the answer is \(C_e P/(1+\alpha z^{g/2})\).
For odd \(g\) multiply numerator and denominator by
\(1+\alpha z^g\) to obtain
\[
 \frac{C_eP+\alpha z^{(g+1)/2-e} C_{1-e}P}
      {1+\alpha^2 z^g}.
\]
Thus after \(b\) steps the gap is \(g/\gcd(g,2^b)\)
and the phase is \(\alpha^{2^b/\gcd(g,2^b)}\).
The phase of a primitive element in dimension 22
visits only 22 possibilities. The update is exact
also for an already shifted numerator.

### A bound from common translations

Fix the slopes in one group. Use the [original
progression](prime_norm_prefix.md) with
\(m=2^{d+1}W\), \(d\ge117521799\), and independently
uniform anchors \(a_i\) in \([0,K)\),
\(K=2^{166096820}\). Put \(a=d-2\), so
\(m/24=2^a W/3\) with \(W/3\) odd. Let \(I_i\)
be the terminal Euler index of row \(i\), \(F_i\)
its geometric series including the endpoint correction
or scalar multiplier. Align at \(I=\max I_i\).
The required word is
\[
             [z^I] F(z),\qquad F=\sum_i z^{I-I_i}F_i .
\]
Along a line obtained by translating every anchor by
the same amount, \(F\) is fixed. The row gaps,
multipliers and relative shifts all stay fixed.
The index \(I\) advances by \(m/24\).

In \(h\) rows there are exactly \(K^h-(K-1)^h\)
such lines, represented by tuples with minimum zero.
For depth \(b\) the possible \(I\bmod 2^b\) on a
line number at most \(2^{\max(0,b-a)}\). In each
residue order the nonzero coefficients of \(F\)
by increasing index. At most the first \(R\) can
be nonzero answers whose section through the target
has at most \(R\) nonzeros. Distinct translations
have distinct targets. Dividing by \(K^h\) gives
\[
 \Pr(\text{nonzero word and at most }R\text{ terms})
       \le h R\,2^{\max(0,b-a)}/K .
\]
At a fixed target all subsequent sections take subsets
of the earlier prefix support. The same bound therefore
holds for sparsity **at any depth up to** \(b\),
without summing over depths. This argument counts
output coefficients after merging the field coordinates
and shifted rows, even if computing the given sum
would otherwise involve large exact cancellations.

Take \(h=8,\ R=2^{67}\) and
\(b=117521797+166096820-67-4-60=283618486\).
Each group costs at most \(2^{-61}\). The two groups
are independent, so the union bound can be sharpened
to \(2^{-60}-2^{-122}\).

### Denominator-cleared sections

At depth \(j\) let \(g_i'=g_i/\gcd(g_i,2^j)\) and
\(H_j=\lfloor I/2^j\rfloor\). Multiplying the full
section by the product of its \(h\) residual denominators
gives the combined numerator. Reversing the multiplication
can increase its support through \(H_j\) by at most
\[
                  \prod_i (1+\lfloor H_j/g_i'\rfloor).
\]
Since \(I<X/24\) and \(g_i>X/(24\cdot2^{26})\),
each factor is below \(2^{27}\). Through depth \(a+155\)
a sparse numerator therefore implies full support
at most \(2^{67+216}\) at depth \(a+155\). Across both
groups its probability is at most
\(2^{4+67+216+155-166096820}<2^{-124}\).

Each \(g_i=2^a(W/3)\Delta_i\). The slope interval
has length \(J=2^{166096788}\). Except with probability
at most \(16\cdot2^{-128}=2^{-124}\), all
\(\nu_2(\Delta_i)<128\). For \(j\ge a+155\) this
implies \(H_j<g_i'\) for every row. The numerator
and full section then agree through the actual target.
The two additional probabilities fit in the earlier
\(2^{-122}\) slack. This treatment also bounds the
cost of listing the separate **full** row sections
before merging, since their total support is at least
that of the sum. A different numerator representation
needs a separate argument.

## Calendar and verification

Moving even one bit per nonzero term at 320 decimal
GB/s takes over **667 days** for \(2^{67}\) entries.
The [conditional .5020640268 selector](prime_norm_half_tags.md)
allows 16,181,565–17,718,301 seconds total for remaining
work on the M4 and T4 projection, with a deterministic
primary, signed replay and 75 days reserve. Thus
building one such complete sparse prefix for each
desired word within a year can succeed only on the
exceptional draws or when both answers are zero.
Then the output is the unique B slot with address
zero. Under the [Dirichlet GRH slot bound](prime_norm_split.md)
and zero prior exclusions, success in this restricted
model is bounded by
\[
                 2^{-60}+.2811039304/2^{21}
                       <1.341\cdot10^{-7}.
\]
Use the unconditional probability of that fixed slot,
without conditioning on the words. Short input masks,
direct coefficient access, compressed representations
and algorithms jumping over these depths have different
costs. This test specifically rejects materialization
of the stated support.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_half_fiber.py
~~~

The [replay](prime_norm_half_fiber.py) checked 3,048
section steps. A wrong phase, dropped carry and omitted
term failed 1,566, 1,104 and 1,980 times respectively.
The two- and three-row panels comprised 15 and 169
translation lines, 64 and 512 tuples and 59 and 464
nonzero words. Through depth eight neither panel had
a nonzero word with just one nonzero prefix coefficient.
At depth nine the counts were 21 and 45. The first
anchor on each line gave 251 instances of strict
support amplification after restoring denominators
and 1,457 inactive cases. A second prime-researcher
checked the translation proof, zero case, slope
tail and denominator extension. Two low-priority
runs used .33 M4 CPU seconds, .39 summed wall
seconds and 32,243,712 bytes peak RSS. No GPU, cloud
or production search.
