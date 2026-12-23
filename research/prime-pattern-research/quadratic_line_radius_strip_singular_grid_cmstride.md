# Summing spectral indices by forward differences

## Protocol · 2026-12-19

Use the [new digit of the normalized units](quadratic_line_radius_strip_singular_grid_cmjetshift.md)
to sum the spectral pairs before extracting a single
group coefficient. At the planned length \(n=332192845\)
predict that the even differences of the normalized
power traces have order exactly their index. Group each
such difference with the following odd one in the Newton
expansion. Compare with the original progression. Price
both as explicit sums of nonzero bits at an actual
scheduled root, with all the unknown higher digits fixed
by the true transfer. Seek a bound that applies without
an independence assumption on the summands.

For the [TF39 starts](quadratic_line_radius_strip_singular_grid_cmdeep.md),
try to prove that in each expansion at least \(2^{131071}\)
terms give one outside a fraction \(2^{-960}\) of starts.
Use the order progression to impose a single congruence
on the leading Boolean monomial of a term. Reserve the
first 131,072 uniform bits to correct that congruence.
Check a uniform bound on subset-sum coverage by finite
Fourier inversion. Use only small binary residues and
rational inequalities to price the large instance.

Test powers one and seven first, then thirteen and
nineteen, and test twenty-five at the last depth.
Work through depth four at all available group slots,
with enough extra normalized digits to check the target
power at the start of the differences. Use direct cone
walks as an independent comparison. Require failure if
the Newton denominator is deleted. At toy widths verify
the leading masks against the actual projected summands
in both expansions. Check the coverage bound and subcube
argument by direct enumeration on small odd moduli,
including nonunits of composite moduli. No target-size
exponentiation, prime labels, fitted model or GPU.

### Sharper concentration control before the replay

Independent review suggested fixing 60 good phases
for each character. In every 29 successive powers of
two one phase has distance at least one quarter from
zero. With a uniform correction mask the number of
available good phases therefore dominates a binomial
variable on 4,519 bits. Check whether the exceptional
fraction can be reduced below \(2^{-4000}\).

## Exact summation in the pair index

Take \(n=1\bmod6,\ x=z^{2n}\). Use
\(a_i=\operatorname{Tr}_{4/2}(\gamma_i^n)\), where the
field trace acts on the coefficients. In particular
\(a_i(0)=1\). Write \(b_j=\Delta^j a_0\) for the
forward differences in the index. The two formulas are
\[
 \begin{aligned}
 \operatorname{tr}(\mathcal A^n)
    &=\sum_{r\ge0}z^{(2r+1)n} a_r\\
    &=\sum_{r\ge0}\frac{z^{n+4nr}}{(1+x^2)^{r+1}}
          \big((1+x)b_{2r}+x b_{2r+1}\big).                 \tag{1}
 \end{aligned}
\]
Indeed \(a_i=\sum_j\binom ij b_j\) and
\(\sum_{i\ge j}\binom ij x^i=x^j/(1+x)^{j+1}\)
in characteristic two. Combine the terms \(2r,2r+1\).
This is a formal identity because each fixed degree
uses finitely many indices.

Put \(Y=1+z,\ U_i=Y^{-ni}\gamma_i^n,\ \alpha=1+Y^n\).
The [translated digit](quadratic_line_radius_strip_singular_grid_cmjetshift.md)
implies \(\Delta^L U_i=O(z^{2L})\) with leading
allowed digit independent of \(i\), for every dyadic
\(L\ge2\). Raising to \(n\) preserves the assertion
since the constant is fixed. Taking another difference
kills that digit. With \(L\) the highest bit of \(k\)
it follows that \(v_z\Delta^k U_i\ge k+2\) for \(k\ge2\).
The binomial expansion of the shift yields
\[
 \Delta^j(\gamma_i^n)=Y^{ni}\sum_{k\subseteq j}
     \alpha^{j-k}Y^{nk}\Delta^k U_i
 =\begin{cases}
 \alpha^j\gamma_i^n & j\ \mathrm{even},\\
 \alpha^{j-1}\Delta(\gamma_i^n)& j\ \mathrm{odd}
 \end{cases}
                    \quad\bmod z^{j+2}.
\]
As \(v_z\alpha=1\), the even power traces have
order exactly \(j\). At odd \(j\) the coefficient
of \(z^{j+1}\) after taking the trace is \(i\bmod2\),
since \(n\omega^{n-1}=1\) and the first difference
of the roots begins with \(1+(i\bmod2)\omega\) at
degree two. Thus \(b_{2r+1}\) has order at least
\(2r+3\). In particular the summand indexed by \(r\)
on each line of (1) has **exact** order
\[
                      n+2cr,\qquad
      c=n\text{ on the first line},\quad c=2n+1\text{ on the second}.
                                                               \tag{2}
\]
At precision \(D>n\) the second line uses just
\(1+\lfloor(D-1-n)/(4n+2)\rfloor\) rows. This
roughly halves the count before charging the work
of constructing the differences.

## From a progression of orders to actual nonzero bits

Use the [TF39 starts](quadratic_line_radius_strip_singular_grid_cmdeep.md),
\(h=166096422-a-3\) at lag \(a=22,21,20\), \(D=2^{h+1}\).
The output is at \(j=2\log_5 w\bmod D\). Put
\[
 s=164915749,\quad q=2^s,\quad d=h+1-s,\quad B=1180597 .
\]
Then \(j=q/2\bmod q\), and the next \(B\) bits of \(j\)
are uniform. In fact \(w=1+(27+90v)2^s\), so
\(v_2(j-j')=s+v_2(v-v')\) by the order of five, with
the valuation read below the group precision. This gives
a permutation on the \(B\) bits for \(0\le v<2^B\).
Here \(d\ge B+52\). Bits above the uniform ones are
allowed to depend on all the others.

For an integer bitmask \(0\le E<2^B\), put
\(k=2^d-1-E\). To realize the order \((k+1)q-1\) in
(2), the sole condition is
\[
  2^{s-1}E=2^h-(n+1)/2 \pmod c.                              \tag{3}
\]
Both moduli are odd and below \(2^{30}\). Thus each
condition specifies a single residue for \(E\). The
index \(r=((k+1)q-1-n)/(2c)\) is nonnegative and the
order is less than \(D\). At lag 22 the two required
residues are 94,338,609 and 496,986,949, respectively.

Use the [leading monomial argument](quadratic_line_radius_strip_singular_grid_cmbridgejoint.md)
on that actual summand. First retain only the group
exponents equal to \(q/2\bmod q\), then pack their
successive lifts in the variable \(Y^q\). Its order
at \(Y^q=1\) is exactly \(k\), since after removing
\((1+Y^q)^k\) the remaining polynomial reduces to
\((1+Y)^{q-1}\) modulo \(1+Y^q\), with every group
slot one. For lift index \(u\) the coefficient of
\((1+Y^q)^l\) is \(\binom lu\bmod2\), or
\(\prod_{i\notin{\rm bits}(l)}(1+u_i)\) on the
\(d\) input bits. Thus the projected bit \(g_E\) has
leading Boolean monomial precisely \(E\), in ordinary
integer mask order. Every higher additive degree
gives a strictly smaller mask.

In particular all these bits depend only on the \(B\)
uniform input bits. Their functions on the actual starts
are linearly independent, numbering at least
\(\lfloor2^B/c\rfloor\) in either expansion. The
statements below bound how many are one simultaneously.

### Guaranteeing the congruence on a subcube

Reserve \(C=131072\) low input positions. Choose any
\(m=262144\) of the other \(N=B-C=1049525\) positions
and fix all outside bits. Denote the chosen high set
by \(U\). Consider all masks satisfying (3) that use
only the reserved positions and \(U\), and contain at
least \(l=65536\) bits in \(U\). Their leading monomials
survive any such restriction.

For a uniformly random subset \(S\) of these \(C+m\)
positions, two conditions suffice for \(S\) to contain
one of these masks. The high portion must have at least
\(l\) bits. The occupied low positions must allow all
residues modulo \(c\) as subset sums of their powers
of two. Once any \(l\) high bits are chosen, this
allows the required correction to (3). The probability
of too few high positions is at most
\[
           3^l ((1+1/3)/2)^m=(16/27)^l<2^{-32768}
\]
by applying Markov's inequality to three raised to
the negative high count.

To check the second condition fix a nonzero additive
character indexed by \(1\le a'<c\). In any 29 successive
positions there is a \(j'\) with
\(\{a'2^{j'}/c\}\in[1/4,3/4]\). The initial distance
to an integer exceeds \(2^{-30}\), even for a nonunit
character, and doubles at each step until it reaches
one quarter. Pick one good position in each of the
4,519 disjoint blocks. With probability at least
\(1-2^{-4519}\sum_{i<60}\binom{4519}i\), at least
60 of them are occupied.

Conditional on the occupied set, select its low bits
independently with probability one half to form a
subset sum. Its Fourier coefficient for this character
is a product of factors of absolute value
\(\lvert\cos(\pi a'2^{j'}/c)\rvert\). With 60 good
positions it is at most \(2^{-30}\). If this holds
for all nontrivial characters, their absolute sum
is less than one, so Fourier inversion gives positive
probability at every residue. A union bound and an
integer comparison give an exceptional probability
at most
\[
       664385691\cdot 2^{-4519}\sum_{i<60}\binom{4519}i
                        <(63/64)2^{-4040}.
\]
Including the high-count failure gives less than
\(2^{-4040}\). The first pilot replaced the multiplier
by the coarser \(2^{30}\), which failed this last
numerical threshold. The actual larger modulus suffices.

### Counting simultaneous ones

For every successful subset \(S\), choose an eligible
\(E\subseteq S\). Multiply \(g_E\) by the monomial
on \(S\setminus E\). The leading term is \(S\),
since adjoining a mask disjoint from \(E\) preserves
the strict upper bound on every smaller monomial.
All these functions are independent and vanish
where every eligible \(g_E\) vanishes. The dimension
of functions supported on a set equals its cardinality.
Hence the fraction of the subcube where **none** of
the eligible terms gives one is below \(2^{-4040}\).

Now choose \(U\) uniformly. For any fixed input an
active mask with at least \(l\) high bits is included
with probability at most \(\binom ml/\binom Nl\).
If at most \(\binom Nl/(2\binom ml)\) such terms
are one, the probability of missing all of them is
at least one half. Averaging over inputs therefore
bounds the fraction of such starts by \(2^{-4039}\).
The ratio \(\binom Nl/\binom ml\) exceeds \(2^{139264}\).
Indeed in the product of the \(l\) factors
\((N-i)/(m-i)\) use eight blocks of 8,192 terms.
The eight initial factors multiply to more than
\(2^{17}\), and each factor increases within its block.

Thus for **each** lag and **each** expansion in (1),
over \(2^{139263}\) true scalar summands are one except
on a fraction below \(2^{-4039}\) of the uniform starts.
This already exceeds the \(2^{61}\)-bit traffic allowance
at the slow 8.77995-day price if those terms are visited
individually. No statistical assumption about the true
primes, the unknown digits of the roots, or correlations
between the summands entered this count. It leaves open
joint summation or a change of representation. The final
XOR could still be either bit.

## Checks and price

The [replay](quadratic_line_radius_strip_singular_grid_cmstride.py)
matched direct walks on 272 group coordinates, including
152 fresh-length slots and 96 ones. Dropping the denominator
changed 30. All 57 summand orders, 374 projected leading
masks and 210 leading differences at the planned power
agreed. Exact small controls covered 208 doubling blocks,
592 subset supports, 12 complete Fourier windows and
136 restricted cubes. Independent review checked the
residue conditions, Fourier argument and sampling bound.
The final eight-block ratio tightens the two-block
calculation from that audit.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmstride.py
~~~

The initial run, corrected replay and independent
arithmetic used .28, .27 and .01 M4 CPU seconds.
Total **.56 M4 CPU seconds**, .60 summed wall, peak
RSS 21,086,208 bytes. No accelerator, cloud or
production-size power. The next useful test is to
formally sum the common leading geometric part of
the differences as a rational function and determine
whether the entire remaining correction has a smaller
description at the prescribed address.
