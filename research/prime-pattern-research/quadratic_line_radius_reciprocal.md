# How much of the high word determines a complete batch?

## Protocol · 2026-12-18

Keep the [complete radius](quadratic_line_radius.md) with
\(n=8192,\ C=4n^2,\ B=X/C,\ D=(Lu)^2=B+e\). For
a positive odd coordinate pair of norm below \(A^2\)
write \(j=(A^2-x^2-8y^2)/X\) when integral. Test three
ways to impose \(j=Dt^2\) for odd \(0<t<2n\).

* Determine the only possible \(t\) from \(\lfloor j/B\rfloor\)
  by integer square root. Recover the exact remainder and
  carry using \(e\). Compare with lifting the signed \(x\)
  root before expansion in its last two bits. Try a dyadic
  square test in the low word and a linear product split.
  Account for every retained point and every cancellation
  at an address. Charge the number of coordinate roots even
  when the output is one [32-bit word](quadratic_line_radius_code.md).
* Test the high-word requirement alone, retaining the known
  three low bits, and test the same requirement with the
  lowest half of the other bits retained. Then omit a
  single bit at each possible interior position separately.
  Keep \(L^2\mid j\) throughout. Predict exact recovery
  across any omitted consecutive block of length at most
  \(\lfloor\log_2 L^2\rfloor\). Require actual failures
  of truncated answers in the absence of this protection.
  Compare the carry-free approximation with the true carry.
* For a rigorous limit allow arbitrary adaptive interval
  and residue information on each multiplier. Try to exclude
  one output even when the total branch cost leaves only
  **320 bits** of the original seed. Count short leaves with
  their actual mass. Include arbitrary dependence across the
  1,024 draws in the choices of questions and final output.
  Use the [single-polynomial sieve](quadratic_line_triple_sum.md)
  with a variable level. Test whether *every* carry at once
  costs at most 36 branch bits. Compare with access to all
  raw seed bits outside one arbitrary contiguous unknown run.
* For \(k=5,\ldots,9,\ 1\le r\le k-2\) take every odd
  \(P=Lu\) with \(B<P^2,\ (P^2-B)(2n-1)<2B\)
  and positive last label. Use \(L=1\), also \(L=7\)
  whenever possible. Check exact coefficients by independent
  ideal enumeration. Check the reversed signed root lift
  at every relevant row, and compare the resulting histogram
  with all four positive lifts. Use exhaustive small interval
  and residue decision trees with noncoprime steps, variable
  depths and two interacting seeds. At full batch width check
  every slope at conservative rational endpoints for \(e/B\)
  without constructing \(X\). Use one low-priority CPU thread
  and no fresh predictor data, target powers or accelerators.

## Recovering a slope

Here \(X=2^{166096417},\ A=X-1,\ C=2^{28}\) and
\(B=2^{166096389}\). Put \(\epsilon=e/B\). Write
\(U=\sqrt{B}/L,\ u=u_0+2i,\ 0\le i<J=2^{82292722}\),
where \(u_0\) is the first odd integer above \(U\).
Then \(\epsilon=(u/U)^2-1\). The
[wheel bounds](quadratic_line_proth_density.md) and
\(2J-2<u_{\max}-U<2J\) give
\[
  138.87648354<C\epsilon_{\max}<138.87648356,
   \qquad 0<\epsilon<2^{-20}.
\]
In detail \(2J/U=2^{-21.5}L/2^{755450}\).
The interval computation lowers its lower endpoint
by a relative \(2^{-100}\) to include rounding.

Take a supplied pair with \(0<j<X\) integral.
For \(j=Dt^2\), division by \(B\) gives
\[
 H_j=\lfloor j/B\rfloor=t^2+\lfloor\epsilon t^2\rfloor,
 \qquad j\bmod B=et^2\bmod B .
\]
For \(0<t<2^{14}\) the extra term is below
\(t/64<2t+1\). Thus the only possible slope is
\(\lfloor\sqrt{H_j}\rfloor\), obtainable from **28 bits**.
Check oddness, the exact carry and the remainder.
Alternatively \(m=je^{-1}\bmod B\) must be an odd
square below \(C\), and the carry must agree.
The odd unit \(e\) equals one modulo eight. Once
\(j=1\bmod8\), the condition that \(j/e\) is a
dyadic square is automatic. The small *integer*
square condition is essential.

The dyadic root lift can precede both tests. Use signed
\(x=1\bmod4,\ |x|<X\), one sign per positive point.
For \(0<y<A/\sqrt8\) odd take the [unique lift](quadratic_line_proth_fold.md)
\(0<x_0<X/2,\ x_0=1\bmod4,\ x_0^2+8y^2=1\bmod X\).
Set \(x=x_0+Xv/2\), with \(v=-2,-1,0,1\). Then
\[
 j=j_0-x_0v-Xv^2/4,\qquad
 j_0=(A^2-x_0^2-8y^2)/X .
\]
Because \(j=1\bmod8\), the only possible \(v\)
satisfies \(v=x_0(j_0-1)\bmod8\). This uses
\(x_0^{-1}=x_0\bmod8\). The residue modulo \(B\)
is already linear in \(v\). The high word still needs
the exact quadratic term. For the target wheel the
[reflection test at seven](quadratic_line_proth_orbits.md)
also gives at most one retained \(y\) per positive
\(x\). There is no extra filter modulo nine here.

The low-word quadratic form does not split into a
product and one square by an invertible linear change
over the dyadic field. Since \(e=1\bmod8\), take
\(w^2=e\) there. Then
\[
 x^2+8y^2+Xe t^2=x^2+(2y+Kwt)^2+(2y-Kwt)^2 .
\]
A primitive integral triple has one to three odd
entries, hence nonzero sum of squares modulo four.
Clearing dyadic denominators and common powers of
two proves anisotropy. A product plus a square has
a nonzero isotropic vector. The same leading-coefficient
argument excludes a nonconstant polynomial path on
one fixed norm. A prime-researcher supplied this
obstruction and the high-word square root independently.

## Counting the upper-word intervals

As \(\epsilon\) increases, a change in the slope
carry vector occurs at \(a/t^2\) for a positive
integer \(a\le\epsilon_{\max} t^2\). There are
375,274 such increments with multiplicity and the
largest carry is 138. To count distinct breakpoints
put \(v_t=\lfloor\epsilon_{\max}t^2\rfloor\).
Each fraction has a unique smallest positive denominator
of the form \(s^2\). Indeed at a prime with valuation
\(d\) in the ordinary reduced denominator use exponent
\(\lceil d/2\rceil\) in \(s\). Thus \(s\mid t\), and
the count at exactly \(s\) is obtained by subtracting
the counts of all proper divisors from \(v_s\).

This gives 359,363 breakpoints and **359,364 possible
carry vectors**, which fit in 19 bits. The interval
endpoints above give identical floors for all slopes.
Distinct breakpoints differ by more than \(1/C^2\).
The first \(\epsilon\) and every increment are below
\(2^{-100}\), since \(U>J\) and \(u/U<2\). All
the intervals occur on the actual seed grid. Even
including *all* \(0<m<C\), the number of different
vectors of \(\lfloor\epsilon m\rfloor\) is below
\(1+139(C-1)<2^{36}\). No lookup on coordinates
is needed for those counts.

Keeping \(L^2\mid j\) permits an exact contiguous
omission in a bit comparison with \(Dt^2\). If the
two words agree outside a block of \(g\) bits starting
at bit \(b\), their difference is \(2^b a\) with
\(|a|<2^g\). The odd \(L^2\) divides \(a\).
When \(2^g\le L^2\), this forces \(a=0\).
At full height this saves at most 1,510,899 consecutive
bits by this argument. The check modulo the wheel
still has to be performed.

## What can an adaptive high and low comparison select?

Allow arbitrary common preprocessing independent of
the draws, and fix any external random coins. For
each batch, the tree can reveal the seed \(i\) modulo
arbitrary integers and ask binary membership questions
in intervals of \(i\). Each question can depend on
the entire previous transcript across all 1,024
batches. Charge \(d\) equal to the lcm of moduli
used in that batch, and \(b\) equal to the number
of interval questions. Assume on every path, for
each batch,
\[
           d\,2^b\le 2^{I-g},\qquad I=82292722 .
\]
Functions of a revealed residue are free. Full
partitions into \(a\) consecutive intervals can
equivalently multiply the cost by \(a\). A chosen
slope and batch must be determined by the transcript.

Fix all seeds but one. In this slice, tests of other
seeds have fixed answers given the path. A residue
refinement from \(d\) to \(d'\) has at most \(d'/d\)
children by CRT. Give each such child a fraction
\(d/d'\) of the parent mass, and halve the mass
at binary tests. Leaf masses sum to at most one
and are at least \(2^{g-I}\). Thus there are at most
\(2^{I-g}\) leaves. For threshold cuts every leaf
is one progression, possibly empty. Interior interval
membership can disconnect a leaf.

For the latter, count the \(c\) maximal components
in the current progression. Residue refinement does
not increase \(c\) in any child. An interval split
gives \(c_0,c_1\le c,\ c_0+c_1\le c+2\). Thus
\((2^{c_0}+2^{c_1})/2\le2^c+1\), including empty
children. Pad missing branches by empty leaves.
Under the preceding path masses the expected
\(2^c\) at termination is at most \(2+I\) by summing
the increments. Jensen gives expected \(c<27\).
Hence fewer than \(27\cdot2^{I-g}\) progression
pieces suffice. This argument also allows replacing
an ordered partition by threshold cuts when charging
the actual binary depth.

### Summing the prime numerator

For one slope on a progression of length \(V\) and
step \(d\), the [Selberg argument](quadratic_line_triple_sum.md)
at \(z=2^l\) gives a count at most
\[
      V/G_z+z^2(1+\log z)^2 .
\]
All labels exceed \(z\). Outside divisors of \(A,d\),
each split prime above \(P=2^{25}\) has two simple
roots since \(KLt\) has no prime factor that large.
At most \(I/25\) extra prime factors above \(P\)
come from the step. The character-sum proof gives
\[
  G_z\ge
  \frac{.3115(l-20)\log2}
       {9.636613\exp(2I/[25(P-1)])}.
\]
Omit the exponential for dyadic steps. In each
slice sum this bound only over leaves selecting
that batch, using the slope fixed at that leaf.
The **main** weights sum to at most one after
averaging the other seeds and adding across batches,
because there is only one output. The **endpoint**
cost for thresholds is at most
\[
          2^{10+2l-g}(1+l\log2)^2 ,
\]
or 27 times this for arbitrary binary interval
membership. This handles short leaves without
conditioning on an assumed minimum length.

| Unspent bits \(g\) | Sieve exponent \(l\) | Prime ceiling with threshold cuts |
| ---: | ---: | ---: |
| 320 | 140 | .452562 |
| 1,024 | 490 | .115553 |
| 16,384 | 8,160 | .006672 |
| 2,000,000 | 999,960 | .00005431 |
| \(I-36\), carries alone | 41,146,290 | .000001085 |

A contiguous hidden run of seed bits is covered
even if the rest are exposed. The upper bits fix
one interval and the low bits fix one residue.
The last table row covers a selector that sees
the complete high word of \(Dt^2\) for every
slope or even every positive \(m<C\), since the
vector changes monotonically through fewer than
\(2^{36}\) consecutive intervals.

A sharper small-level calculation from an independent
prime-researcher uses only products of up to three
split primes. At \(l=140\) let \(S_j\) sum \(2/p\)
over the split primes \(P<p\le2^j\) omitting
divisors of \(A,d\). The [split mass estimate](quadratic_line_triple_sum.md)
after subtracting \(2(.00003714)+2I/(25P)\)
gives \(S_{140}>1.524,\ S_{70}>.831,\ S_{46}>.411\).
Write \(w=2/P\). Singles, distinct pairs and distinct
triples give
\[
 G_z\ge 1+S_{140}
 +S_{70}(S_{70}-w)/2
 +S_{46}^2(S_{46}-3w)/6 >2.88373 .
\]
The subtractions charge coincidences by a union
bound. Every indicated product fits under \(z\).
Even allowing the 27-fold endpoint cost, **one
guess succeeds with probability below .348 when
320 bits of branch cost remain**. This upper bound
uses no conjecture on prime density. It concerns
the stated observations, with no restriction on
computation after observing them. Reading an
arbitrary function of the hidden bits is outside
the model.

Under the [batch mean assumption](quadratic_line_radius.md),
the exact 32-bit words give at least .50539735.
Any approximation computed solely from the carries
must therefore have a wrong word in at least
\(.50539735-.000001085>.505396\) of complete
1,024-draw runs. Otherwise using the same decoder
would exceed the unconditional selection ceiling.
This conclusion already charges all binary
cancellations at the true addresses.

## Replay and price

The [replay](quadratic_line_radius_reciprocal.py)
used 123,454 signed roots versus 1,396,736 positive
lift cells. The 61,974 oriented rows gave 48,711
positive pairs and 12,955 odd addresses. All 74
batches, including nine with the seven wheel, agreed
at 206 label visits with independent ideal counts.
There were 170 exact pairs, 40 odd marks, 29 nonzero
words and 105 positive carries. The high-word bins
with only three low bits included 153,880 pairs and
39,864 odd addresses before summing each slope.

Keeping only those bins changed 55 words. Retaining
the lowest half of the other bits changed 51.
Suppressing the carry but keeping the remainder
changed 21. Omitting one interior bit changed
192 of 728 words. All 94 one-bit wheel protections
and 900 consecutive-gap checks passed. The tree
test covered 647 leaves, 412 with a singleton
progression in the sliced coordinate, and maximum
path mass sum \(11/12\). The rational breakpoint
recurrence matched a direct set with 11,831 entries.

The M4 used .47 CPU seconds, .57 wall seconds
and 81,838,080 bytes peak RSS in the [one-thread
environment](quadratic_line_supply.md). An initial
pass before the small-level improvement used .56 CPU
seconds. Even one bit per signed root costs more
than \(2^{166096347}\) years at 320 GB/s, as the
pass uses over \(X/8\) odd rows. The [determinant
split](quadratic_line_radius_midpoint.md) cuts this
exponent, and still exceeds the allowance of
17,950–20,120 seconds per coefficient after charging
generation, proof, reserve and independent replay.
