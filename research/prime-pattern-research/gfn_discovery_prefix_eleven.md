# Can the last three-checkpoint digit patterns rule out primality?

## Protocol before the reduced tests · December 22, 2026

The [curve analysis](gfn_discovery_prefix_curve.md) left appended
11 in a central interval of at most 162,000 starts per input. Test
a stronger additive growth estimate for two coordinates, then
bound any three-coordinate frequency from one well-distributed
pair using its difference distribution. Treat the coset of
witnesses with the same terminal proof value as before. Target
bias below \(2^{-80000}\) at every nonconstant additive frequency
for the remaining 11 triples and for triples where both gaps
append a one somewhere and total at most 65,536 bits. This would
exclude a lossless screen that uses impossibility of a cell in
this witness class. It would leave literal-three ranking open.

* Use exact binary margins for all growth steps. Check the mixed
  sumset inequality, the use of translations by popular elements
  and by one, the required projections and unit collisions in
  small finite groups. Include a case where translation by one
  alone fails and a case where the coordinate ratio is constant.
* For primes 5, 7, 11, 13, 17 enumerate every subgroup, one
  period of the 11 starting exponent and every frequency of the
  three states. Compare exact difference energies with Fourier
  energies and the group averaging identity. Check the fiber bound
  including zero values of the extra frequency. Seek a failure
  when the fiber diagonal or zero Fourier mode is dropped. Require
  all analytic inequalities with a numerical tolerance of
  \(10^{-10}\) in these tiny fields.
* Check every strict 11 occurrence with all witnesses on reduced
  prime panels including 21,317 and 470,597. Compare recurrence,
  power projection and terminal values and count joint low digits.
  If the two examples have few such occurrences, include all primes
  \(4q^2+1\) for odd prime q below 200 with a qualifying triple.
  Keep the same endpoint-preserving coset and report any missing
  cells. The reduced sizes test identities outside the large-field
  numerical hypotheses.
* Reuse only public formulas. No target powers or held-out labels.
  Use one low-priority thread and a separate review of the proof.

## Result

**Every remaining 11 start is covered.** Assume a grid candidate
is prime and vary the single common witness while keeping the
literal-three endpoint fixed. At any such triple all patterns of
100,000 prescribed bits in up to two windows per state occur,
subject to the same clipping condition as before. The calculation
also raises the guarantee to this level on the other three
consecutive types. At nonconsecutive triples spanning at most
65,536 bits with both appended strings nonzero, it gives 95,000
bits. The projection and growth proofs below use the same prime
throughout, without a statistical model for primes.

The first application is a negative result for the search. An
impossibility test based solely on these common-witness digit
constraints can remove zero primary jobs. Testing a property of
literal three or a frequency difference across the candidate
population would require other evidence.

### A smaller cost for forming two dilations

Work in the additive group of \(R=\mathbb F_p^d\) with
coordinatewise multiplication. Let \(a=|A|>0\) and suppose
\[
 |A-A|\le Ka,\qquad |A-rA|\le Ja,\qquad |A-sA|\le La.
\]
For either sign,
\[
 |A-(r\pm s)A|\le |A-rA\mp sA|\le4KJL a. \tag{1}
\]
To prove this, take J and L to be the actual ratios and choose
positive integers n and m with \(nJ=mL\). Write \(B=-rA\),
\(C=-sA\) and form a tagged set in \(R\times\mathbb Z^2\)
\[
 T=(B\times[1,n]\times\{0\})\cup(C\times\{0\}\times[1,m]).
\]
Here the intervals are integral. Embed all untagged sets at
tag (0,0). Minimize \(\kappa=|Y+T|/|Y|\) over nonempty \(Y\subseteq A\).
Then \(\kappa\le nJ+mL\) and for any finite D,
\[
                  |Y+T+D|\le\kappa |Y+D|.
\]
Indeed, as each translate of Y is added to the union, the part
already covered is a translate of some \(Y'\subseteq Y\). After
adding T the overlap includes that translate of \(Y'+T\), of
size at least \(\kappa |Y'|\). This bounds each incremental size.

Taking \(D=T\) and counting the nm mixed tags gives
\(nm|Y+B+C|\le\kappa^2|Y|\). The triangle inequality with
intermediate Y yields
\[
 |A+B+C|\le |A-Y||Y+B+C|/|Y|\le K a\kappa^2/(nm).
\]
For the opposite sign take \(D=-A\), retaining the m tags for C,
and also retain the n tags for B in \(Y+T\). Thus
\[
 m|Y-A+C|\le\kappa |Y-A|\le\kappa Ka,\quad
 n|Y+B|\le\kappa |Y|.
\]
Insert Y between \(A-C\) and \(-B\) in the triangle inequality.
This bounds \(|A+B-C|\) by \(|Y-A+C||Y+B|/|Y|\).
Both bounds give (1), since \((nJ+mL)^2/(nm)=4JL\).
The argument allows nonunits. An independent review supplied
the opposite-sign improvement by using the extra translates \(-A\).

### Two-coordinate cancellation

Let \(\Gamma\subset R^\times\) be a subgroup of size N, with
\(d=1,2\), \(Q=p^d\). Let F be the smallest size of a coordinate
image or, for \(d=2\), also the quotient of the two coordinates.
Assume
\[
 Q/N^2\le 2^{132100},\qquad \min(F,Q/N)\ge 2^{165000000}.
\]
For any additive character nontrivial on **each** coordinate,
the absolute normalized mean on the group is less than
\(\eta=2^{-420000}\). Indeed if it is at least \(\eta\), apply the
[four-edge argument](gfn_discovery_prefix_digits.md#from-a-large-sum-to-small-differences)
with \(\rho=\eta^2/2\). The set of frequencies of size at least
\(\rho\) has at most \(Q/(N\rho^2)\) elements by orthogonality.
The graph on the group with differences in this set has density
at least \(\rho\) by multiplicative averaging. Four-edge walks
give \(A\subseteq\Gamma\) with
\[
 a\ge\rho N/4,\quad |A-A|\le Ka,\quad
 K=2^{16+4\cdot132100}\rho^{-14}.
\]
The [popular quotient selection](gfn_discovery_prefix_digits.md#popular-dilations-and-a-large-sum-of-sets)
gives \(u\in A,\ G\subseteq A/u,\ |G|\ge a/2\), with
\(|A-gA|\le L_0 a,\ L_0=8K^2/\rho\) for all \(g\in G\).
This estimate also holds at 1. By (1) differences of G cost
\(D=4K L_0^2\). For their ratios with unit denominator
\[
 \mathcal R=\{(g-h)/(i-j):g,h,i,j\in G,\ i-j\in R^\times\}
\]
we have \(|A-rA|\le D^2a\), by clearing the denominator and
inserting A in the triangle inequality. A second use of (1) gives
\[
 |A-rA|\le4K D^2 L_0 a=2^{21}K^{13}\rho^{-5}a,\qquad
 r\in\mathcal R+(G\cup\{1\}). \tag{2}
\]

There is a unit difference in G since at most \(dN/F\) points
share any coordinate with a given point. In two dimensions G
has a nondiagonal member since at most \(N/F\) subgroup points
have quotient 1. If no translate in (2) leaves \(\mathcal R\),
finiteness makes every such translation a permutation of
\(\mathcal R\). The vector 1 and, in dimension two, the
nondiagonal element span the additive group by primeness.
Thus \(\mathcal R=R\). In this case average over all r.
Otherwise choose an r in (2) outside \(\mathcal R\).

For collisions \(x-ry=x'-ry'\) on \(G^2\), those with nonunit
\(y-y'\) number at most \(d|G|^2 N/F\). Each tuple with unit
difference determines r, so the latter contribute zero for the
outside choice and at most \(|G|^4/Q\) on average in the full case.
Since \(uG\subset A\), Cauchy–Schwarz gives for an allowed r
\[
 |A-rA|\ge |G-rG|\ge
 \frac{|G|^2}{3\max(N/F,N^2/Q)}
 \ge a\rho\min(F,Q/N)/48.
\]
The upper log base two of the multiplier in (2) is 163,949,616.
The lower exceeds 164,159,993. This contradiction proves the
two-coordinate bound. Single-coordinate frequencies on a pair
must still be checked using the individual images.

### One pair controls a third multiplicative coordinate

Let \(\Lambda\) be a subgroup of \((\mathbb F_p^*)^3\).
Suppose its first two coordinates project onto a group P of size
N with normalized additive bias at most \(\epsilon\) at **every**
nonzero frequency, including the axes. Let S be the normalized
Fourier transform of the uniform probability measure on
\(\Lambda\), and let \(\nu(t,r)\) be the probability of the
difference of two independent elements of \(\Lambda\), with
\(t\in\mathbb F_p^2\) and \(r\in\mathbb F_p\).
For b nonzero in the first two coordinates, multiplicative
invariance gives
\[
 |S(b)|^2=\mathbb E_{X\in\Lambda}
 \sum_{t,r}\nu(t,r)e_p(b_1t_1X_1+b_2t_2X_2+b_3rX_3).
\]
This follows by multiplying both independent elements by X.
No condition on the size of the third projection is needed.

Write \(v_r=\sum_t\nu(t,r)\). Apply Cauchy–Schwarz to the
average over X and r with weights \(v_r\), skipping empty
fibers. The phase from the third coordinate disappears. Squaring
the conditional mean over t gives diagonal terms of size one
and off-diagonal terms bounded by \(\epsilon\), as the first two
frequencies are active. Consequently
\[
 \begin{aligned}
 |S(b)|^4
 &\le \epsilon+(1-\epsilon)\sum_{r:v_r>0}\frac{\sum_t\nu(t,r)^2}{v_r}\\
 &\le \epsilon+\sum_r\max_t\nu(t,r)\\
 &\le \epsilon+\sqrt{p\sum_t\left(\sum_r\nu(t,r)\right)^2}\\
 &\le \epsilon+\sqrt{1/p+p\epsilon^2/N}. \tag{3}
 \end{aligned}
\]
For the third line use Cauchy–Schwarz and positivity. For the
fourth, the projected difference energy is
\(p^{-2}\sum_f|\widehat P(f)|^4\), with \(\widehat P\) normalized
as a probability transform. The zero mode contributes \(1/p^2\)
and the squared magnitudes sum to \(p^2/N\). The identity
requires a multiplicative subgroup. Fixed coordinate factors,
including the original coset representative, are absorbed into b.

### Application to strict proof states

Use the [grid notation and positive remainder bounds](gfn_discovery_prefix_triples.md#which-trajectories-qualify).
Assume \(p=1+M,\ 2^{332000000}<M<p<2^{333000000}\),
\(M=2^T W H,\ m=2^{24}W<2^{500},\ U=M/m\). Take one uniform
witness from \(3(\mathbb F_p^*)^m\). Its endpoint at exponent
\(M/(2W)\) is exactly that of three. Full side-order agreement
holds under the same hypotheses as in the preceding analysis.

For any pair of strict prefixes \(a,b=2^h a+c\) with
\(1\le h\le65536,\ 0<c<2^h\), its projected subgroup has size
\(N=U/\gcd(a,b,U)\), hence \(p/N<2^{66050}\).
The positive remainders give \(\gcd(a,U)^2,\gcd(b,U)^2<M\)
and \(\gcd(b-a,U)^2<2^hM\). For the last estimate the odd
part of the gcd divides an odd integer of magnitude less than
the earlier power-of-two shift, by the [gap identity](gfn_discovery_prefix_digits.md#exponents-at-the-same-prime).
Thus every coordinate and quotient has image size greater than
\(2^{166000000-501-32768}\). The pair meets the two-dimensional
hypotheses. Each coordinate of image size L also has \(p/L^2<
2^{1002}\). If \(p/L\ge2^{165000000}\) use the one-dimensional
result. Otherwise the L multiplicatively equivalent nonzero
frequencies and orthogonality bound the bias by
\(\sqrt p/L<2^{-1000000}\).

Apply (3) with \(\epsilon=2^{-420000}\). Whenever both selected
pair frequencies are active, arbitrary third multiplicative
coordinates now give bias below \(2^{-96743}\). For any three
strict prefixes spanning at most 65,536 bits with a nonzero
substring in each gap, every projected pair qualifies. Smaller
frequency supports are covered by the pair and marginal estimates.

For consecutive 11 the exponents are \(a,2a+1,4a+3\).
Each pair has common divisor at most three, so \(p/N<2^{503}\).
This yields bias below \(2^{-104900}\), with **no central
exceptions**. The same estimate applies when 01 or 10 provides
an active nonzero-append pair. For a lone doubled pair or a 00
triple the [small-degree curve bound](gfn_discovery_prefix_curve.md#additive-fourier-estimates)
gives bias below \(2^{-160001}\) on every remaining support.

For b prescribed bits in v windows across three states require at
least \(p2^{-b_i-1}\) matching representatives at each state with
\(b_i\) fixed bits. By the [digit completion bound](gfn_discovery_prefix_triples.md#digit-cells-and-scope)
the relative error against three independent uniform representatives
is below \(2^{-D+b+3+28(3+v)}\) with D the relevant bias exponent.
For the longer-gap set this leaves 1,488 bits of margin at 95,000
bits in six windows and 956 at 3,300 scattered bits. For consecutive
triples the margins are 4,645 at 100,000 bits in six windows and
3,313 at 3,500 scattered bits. These are support statements for
each putative prime. The prime yield of actual trajectories with
the single fixed witness three is a different observable.

## Reproduction and checks

Run [the checker](gfn_discovery_prefix_eleven.py) with the
[offline Python prefix](gfn_discovery_survival.md#reproduction-and-resources).
The exact log bounds in the growth contradiction were separated
by 210,377 bits. The checker covered 49,524 strict exponent
triples with both appended strings nonzero and the earlier
1,098 small graphs. In the additive group modulo seven, 6,223
set and scalar combinations passed each sign of (1), including
792 proper minimizers and 2,352 unequal tag sizes. The translation
checks included 46 proper quotient sets, one full set and 15
diagonal controls. The subset \((x,2x)\) for nonzero x modulo
seven has a diagonal ratio set closed under translation by one.
A nondiagonal translation is essential in this example.

The 96 subgroup and start panels gave 242,768 Fourier identities
including 210,712 with both projected frequencies active. The
Gram estimate improved on the trivial bound in 52 panels.
Omitting the diagonal contribution failed in 118 fibers. Omitting
the zero frequency lost energy in every panel. These tiny-field
computations used complex arithmetic with tolerance \(10^{-10}\).
The analytic inequalities and bit margins use exact arguments.

Each entry counts occupied low-bit cells out of 8, 64 and 512
when prescribing one, two and three bits per state respectively.

| Prime | Witnesses | Final shift | One | Two | Three |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 8,837 | 94 | 2 | 8 | 46 | 84 |
| 8,837 | 94 | 1 | 8 | 48 | 86 |
| 42,437 | 206 | 1 | 8 | 60 | 166 |
| 98,597 | 314 | 3 | 8 | 64 | 240 |
| 98,597 | 314 | 2 | 8 | 64 | 232 |
| 470,597 | 33,614 | 7 | 8 | 64 | 512 |
| 470,597 | 33,614 | 1 | 8 | 64 | 512 |

The 146 witnesses for 21,317 have no strict 11 triple. All
eligible recurrences, projections and endpoints agreed. The
tiny fields fall outside the large-prime hypotheses. Earlier
panels plus the final checker used 2.22 CPU seconds total.
The final run used .90 CPU seconds, .95 wall seconds and
42,958,848 peak bytes on one low-priority M4 thread. No target
powers, extra device work or new candidate labels for this test.
