# Choosing absolute secant classes from low input bits

## Protocol · 2026-12-19

The [secant cover](prime_norm_half_jump.md) includes many
empty classes. Can a reader choose just the occupied
classes from partial input words? Use the [three-row
population](prime_norm_half_mix.md) and, separately, the
[shared random translation](prime_norm_half_bases.md).
Keep the true physical clipping and a common slope. Grant
arbitrary computation on the disclosed data, including
all smaller sieve information computable from those data.
A probe chooses an **absolute** first-coordinate class
modulo \(2^{k-3}\) and receives all its exact representations
in the specified slot. Also allow one probe of the same
class across every slot. Charge success at the first hit,
even if it is composite. Test the contribution of an
additional prime proposal on the all-empty path separately.

* For each slot grant all but the top \(t\) anchor bits
  in the fixed case. For the randomized translation,
  grant the individual anchors and the low \(H-t\)
  physical label bits. Reveal the slope in full. Predict
  at most one completion of the corresponding hidden
  word per absolute class at the final jump. Reject on
  any failure of uniqueness. Check the role of the
  last bit, the two sign conventions and a high-word
  dependent lower endpoint.
* Test whether different slots can secretly share the
  same useful class in one low transcript. Sum the
  congruence probabilities over pairs of signed norm
  points in the full rectangle and include coincidences
  between rows. Use both the unequal interval lengths
  and the accepted wheel residue distribution. Aim for
  sub-half capture with \(2^{67}\) global probes even
  at 69 and 75 hidden bits respectively. For adaptive
  queries use the all-negative path. For a final guess
  use a prime count on the lifts at 179 and 183 hidden
  bits. These are predictions from scalar bounds.
* For \(k=13,\ D=128,\ W'=7,\ m=26880\) test all
  labels \(127+3840j<2^{26}\), \(j\ge0\), that are
  units at seven. Verify signed representation counts
  by independent positive counts on a subset and prime
  inclusion by FLINT throughout. Take \(K=1024,\ J=256\),
  widths 4, 2, 2, slope multipliers 1, 3, 17 and 127,
  and low anchor patterns \((0,1,2),(3,3,4),(5,17,23)\).
  In the translated case take \(Z=509\) to expose
  clipping of the last residue period. Retain 16 low
  physical bits or eight low anchor bits. Exhaust
  completions on these panels and all modular outcomes
  for the same-row slope differences. Include genuinely
  coincident slots and compare the best per-probe
  capture with actual ordered replies. No training,
  full-size labels or accelerator work.

### One-bit control after the first check

The \(k=13\) replay stopped at the assertion requiring
a one-bit-short collision and prime coverage. Test
both counts independently and add \(k=12\) within
the same label census. Opposite lifts of \(x\) differ
by \(2^{k-1}\). If both give labels two modulo five
with the same \(y\), they require \(x^2=2^{2k-4}\)
modulo five. At odd \(k\) this is four, making
\(3y^2=1\) impossible. The physical \(k\) is even.
Check relative indices counted from the actual left
clip separately.

## Result and scope

Consider the [mixed selector](prime_norm_half_mix.md)
with 4,194,303 positions in A and 1,896,083 in
each of two B rows, for \(S=7,986,469\) slots.
There are \(2^{67}\) permitted queries in the following
comparison. Each query names an absolute residue of
the first signed coordinate and may ask about it on
**all slots at once**. Give the search credit at the
first occupied class. This overcounts discovery since
a composite can have a representation.

| Granted information | Hidden high bits | Upper probability of any hit |
|---|---:|---:|
| Fixed wheel, low bits of each anchor, full slope | 69 | \(.25+2^{-160}\) |
| Same | 128 | \(2^{-60}\) |
| Shared translation, full anchors and slope, low label bits | 75 | .497679 |
| Same | 134 | \(2^{-60}\) |

These hit bounds do not use GRH. With an arbitrary
fallback proposal on the all-empty path the upper
probability of choosing a prime is below **.497513**
at 179 and 183 hidden bits, respectively. All bounds
also apply with more hidden bits by granting extra
information. The population is sampled once.

An empty query returns only the empty result. The
selector may compute anything from its disclosed input
and independent coins. This includes all clipping and
sieve information implied by those bits. Releasing
further data such as the actual moving left endpoint,
the high word or divisibility information calculated
from it needs a new analysis. The claimed bounds
concern finding a witness by the specified probes,
or selecting a prime from their transcript. They
leave open algorithms with unrestricted input access.

## Unique completion in the signed rectangle

Write \(H=2k=332192840,\ X=2^H\) and use
the [signed jump coordinates](prime_norm_half_jump.md)
\[
 x=1+4r,\quad y=3+16s,\quad
 (N-31)/32=G(r)+F(s),\qquad
 G(r)=2r^2+r,\quad F(s)=24s^2+9s.
\]
Both polynomials permute every dyadic ring by odd
difference quotients. The final jump exponent is
\(2k-5\), so a secant class is \(r\bmod C\) with
\(C=2^{k-3}\). Every true pair lies in the fixed
rectangle \(|x|<2^{k-1},\ |y|<2^k\), which contains
exactly \(2C\) consecutive \(r\) and \(C\) consecutive
\(s\). This grants even the wasted region outside the
ellipse and removes any dependence on an unknown
endpoint.

Knowing the bottom \(k+3\) bits of \(N\) gives
\((N-31)/32\bmod 2C\). The chosen class determines
\(G(r)\bmod C\), hence \(F(s)\bmod C\) and the unique
possible \(s\) in the rectangle. The remaining equation
modulo \(2C\) determines \(r\) there as well. Thus a
class and slot determine **at most one possible exact
label**. The real clip can only remove solutions.
This argument uses the absolute class even when a
convenient secant implementation begins at the left
edge of its own box.

## Information laws and variable probe counts

Use \(D=2^d,\ d\ge117521799,\ W\) the odd primorial
through \(2^{25}\), \(m=2DW,\ K=2^{k+400}\),
\(J=2^{k+368}\), and
\(\rho=\varphi(m)/m>.03240017066179\).
Both laws use the same random common slope multiplier
\(\Delta\) on \(J\) consecutive integers, with a
different deterministic starting point as specified
in the respective construction. There are three
independent anchor words \(a_i\) uniform below \(K\).

* On the [fixed wheel](prime_norm_prefix.md) write
  \(N_{ij}=A_0+m(a_i+j\Delta)\). Reveal each \(a_i\)
  modulo \(2^v\) with \(v=k+400-t\). The known label
  residue includes \(d+1+v\ge k+3\) low bits at all
  tested thresholds. For each slot and class at most
  one value of that row's high \(t\) bits succeeds.
  The other hidden words need no restriction. Charge
  at most \(2^{-t}\) per slot and class.
* On the [shared translation](prime_norm_half_bases.md)
  write \(W'=W/15,\ Z=\lfloor .97X/m\rfloor\) and
  \(N_{ij}=A_0+m(a_i+j\Delta)+30D T\).
  The independent \(T\) is uniform on \(0\le T<ZW'\)
  with \(\gcd(A_0+30DT,W')=1\). The accepted count
  is \(Z\varphi(W')\), a fraction
  \(\eta=15\rho/4>.1215\). Reveal the full \(a_i\)
  and every label modulo \(2^B,\ B=H-t\).
  This is equivalent to \(T\bmod 2^u,\ u=B-d-1\).
  At fixed anchors and slope there are at most \(2^u\)
  transcripts. At each, every tested slot and class
  selects at most one actual \(T\). The average charge
  per slot and class is at most
  \[
          \frac{2^u}{Z\varphi(W')}
          =\frac{2^B}{\rho mZ/4}
          <\frac{2^{7-t}}{1.0046}.
  \]
  The calculation sums over all transcripts before
  division. Their numbers of accepted completions
  can differ.

Fix independent coins. Until the first hit all probes
follow the all-empty path. A cap \(Q\) on the number
of tested slot-class pairs on that path multiplies
the corresponding charge by at most \(Q\). The
allocation among slots can depend on the disclosed
input. This works without any cross-slot argument.
For example, allowing \(2^{67}\) different probes
**per slot** gives a sub-half upper .476031 at 91
hidden anchor bits or .473821 at 98 hidden physical
bits. The bounds drop below \(2^{-60}\) at 150 and
157 bits respectively. If using an average budget
for the translated law, weight the number of tested
pairs by uniform transcript counting in the numerator,
since an average under the actual accepted law need
not have that weight.

## Sharing each probe across every slot

Call a transcript bad if two distinct slots can have
the same occupied class, allowing **different hidden
completions** at the two slots. For a good transcript
each query of a single class across the whole population
can hit at most one slot and at most one value of its
hidden word. Use \(Q=2^{67}\) in the preceding bound
and add the probability of any bad transcript.

To count bad transcripts, first enumerate all pairs of
possible witnesses analytically. There are at most
\(4C=2^{k-1}\) ordered choices of \(r,r'\) in a
common class. Every label is \(D-1\bmod 2D\).
Hence for a fixed \(r\) the equation determines \(s\)
modulo \(2^{d-4}\). At most \(2^{k-d+1}\) candidates
remain for each of the two signed second coordinates.
This bound already includes both the low wheel and
the signed box in the sense that it grants every
pair respecting their shared dyadic restriction.
Ignoring other wheel restrictions only enlarges it.
Together with fewer than \(2^{46}\) ordered slot
pairs the number of specified comparisons is at most
\(2^{3k-2d+47}\).

On the fixed wheel, a specified witness fixes the
label \(N\), hence \(a_i+j\Delta\bmod 2^v\) if the
division by \(m\) is possible. For different rows
the two low anchor words cost \(2^{-2v}\) at fixed
slope. Within one row, subtracting the congruences
fixes \((j-j')\Delta\bmod 2^v\). Since
\(0<|j-j'|<2^{22}\) and \(v\le\log_2 J\) here,
the slope charge is at most \(2^{22-v}\) and the
anchor charge \(2^{-v}\). The total exception is below
\[
                       2^{3k-2d+69-2v}.
\]

On the translated wheel divide by \(2^{d+1}\)
after subtracting \(A_0\), obtaining the residue
\[
               W(a_i+j\Delta)+15T\bmod 2^u .
\]
The two specified witnesses must agree with the same
low \(T\). Subtract their equations. The within-row
case costs at most \(2^{22-\min(u,\log_2 J)}\):
the possible slopes form one residue class modulo
\(2^u/\gcd(j-j',2^u)\). For different rows fixing
the slope and one anchor leaves a condition on the
other anchor with probability at most
\(2^{-\min(u,\log_2 K)}\). The first equation then
fixes \(T\bmod 2^u\), costing at most
\[
  \frac{\lceil ZW'/2^u\rceil}{Z\varphi(W')}
  \le 2^{1-u}/\eta <2^{5-u}
\]
since \(ZW'/2^u>.969\cdot2^t/15>1\).
The total exception is bounded by
\[
                    2^{3k-2d+74-u-\min(u,\log_2 J)}.
\]
Both exponents are below \(-68000000\) throughout
the stated comparisons. The table uses \(2^{-160}\)
as a conservative allowance. The comparisons are
unconditional in the original random input words.
They do not require independence of primes.

## One all-empty proposal

Grant free success on every hit. On the all-empty
path the single proposed slot is fixed by the
transcript and coins. On the fixed wheel its possible
values form an arithmetic progression of length
\(2^t\) with step \(q=m2^v\). The [Brun–Titchmarsh
inequality](prime_norm_half_bases.md) gives an upper
\(2/(\rho t\log 2)\) for the prime fraction there.
This uses every high completion including those with
hits, so there is no conditioning on an actual miss.

For the translated case include the rejected \(T\)'s
temporarily. Each low class gives a progression of
length \(L\ge\lfloor ZW'/2^u\rfloor\ge2^{t-4}\)
and step \(q=15\cdot2^B\), with \(q/\varphi(q)=15/4\).
Its prime count is at most \(2L(15/4)/\log L\).
A class with nonunit step residue cannot contain a
physical prime. Sum over the low classes, then divide
by \(Z\varphi(W')\), charging the exact acceptance
fraction. The resulting upper is
\(2/(\rho(t-4)\log 2)\).
At 179 fixed or 183 translated hidden bits the
combined upper is below .497513 even allowing
\(S2^{67}\) tested pairs on the empty path.
The positive prime supply and planned proof costs
from the original selectors remain applicable.
The upper is already below half with free testing,
proof and independent replay.

## Replay and costs

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_half_preselect.py
~~~

The [replay](prime_norm_half_preselect.py) found 13,975
signed witnesses on 14,981 accepted labels, including
3,898 FLINT primes. All 110 independent positive counts
agreed. No absolute-class ambiguity remained at the
specified precision. One bit less gave zero aliases at
\(k=13\) and 158 at \(k=12\). Counting classes from the
actual moving left clip gave 540 collisions at \(k=13\).
This is why the absolute convention matters.

The fixed and translated panels contained 768 and
36,648 joint hidden inputs. The first three occupied
classes in sorted order across possible completions
gave 506 and 8,790 actual hits. There were 317 and
271,401 slot-class keys. None had two lifts of the
slot's own hidden word. The independence shortcut
of ignoring cross-slot collisions failed on these
small panels. Eight of 12 fixed and 3,071 of 3,072
translated contexts had shared classes. The
three-query shared-hit bound without its exception
failed four and 344 times. The 256 translated low
classes had 11 accepted completions in 18 cases and
12 in the remaining 238. These are overlapping
identity checks and adverse examples, without a
fitted model or a physical-scale rate estimate.

The two low-priority M4 runs, including the first
one-bit control failure, used .51 CPU seconds, .56
summed wall seconds and 42,876,928 bytes peak RSS.
At 320 decimal GB/s even a single bit for each of
\(2^{67}\) probes would exceed 667 days. The actual
[fixed](prime_norm_half_mix.md) and [translated](prime_norm_half_bases.md)
proof schedules leave at most 17,720,243 and
17,719,388 seconds respectively for all remaining
work after the primary, independent replay, input,
setup and reserve. Finding occupied absolute classes
using additional high-word arithmetic remains open.
