# Can precomputing the progression over all starts save the residue sum?

## Protocol before testing · December 21, 2026

Fix the [narrower linear lift](gfn_theta_line_signature.md)
with \(J\) near \(2^{166096403}\), \(F=JT_0\) and
\(H=Fw\). Its useful range has more than \(2^{666639}\)
starts \(w=w_0+6i\). First test whether small residues d
can have central solutions at all. Multiply the linear
equation by d and try to bound \(dc+x+d^2y\) between
zero and C. Apply this to the whole range through
\(K w_{\max}\). For larger d check uniqueness of the
unbalanced contribution across all w by one inverse
modulo F, with a necessary coprimality condition at F.

For every prime \(Y<p\le X=2^{222212}\) and every
slot, examine the actual contribution of group d equal
to p. Predict these simultaneous functions of the
start index have full binary column rank even on the
finite allowed interval. Predict every nonempty prefix
has a simultaneous response over this subset of d of
binary linear complexity at least \(\sum_p(p^2-p)\).
Test whether moving to the complementary *ordinary*
mark makes this bound false. Restrict the claim to
these groups. Other residues can cancel constrained
summands in the complete mark.

On small panels compare literal unitary hits,
the order from the polynomial roots and a finite binary
recurrence solver. Test the simultaneous column rank
and a short-window countercontrol. Hold back one mixed
panel for a transfer check. Use only integer exponents
in the target bounds. Target less than .5 CPU seconds
on the M4. No target evaluation, GPU, cloud or training.

### Clarification before the finite controls

A single column has all primitive frequencies. For a
scalar prefix of length h the missing-lift polynomial
can have h terms. Distinct exponents modulo p guarantee
nonzero values at all primitive roots if
\(\operatorname{ord}_{p^2}(2)=p\operatorname{ord}_p(2)\).
They alone do not justify using this equality for
every prime. Without that condition test the support
bound \((p-1)\lceil p/h\rceil\) for each p, obtained by
holding a nontrivial p-th root fixed and varying its
p lifts. Both derivations independently flagged the
same qualification. For the small runs compare binary
Hankel rank to polynomial gcd degrees at every prefix.

## Which information can be reused?

Let \(R=K w_{\max}\). In the smaller-J construction
the [25-bit product](quadratic_heath.md#full-target-size-preparation)
gives \(T_0>2^{165402916}\) after dropping three,
including the large shift. Thus
\[
         w<2^{332192808-166096403-165402916}
            =2^{693489},\qquad R<2^{693513}.
\]
For a unit \(1\le d<J\), use the
[short equation](gfn_theta_line_lift.md#the-short-and-the-unbalanced-branches).
Multiplication by d gives
\[
             dc+x+d^2 y=0\bmod C,\qquad 0\le c<d.
\]
When \(d\le R\) its left side is nonnegative and
below \(2^{2\cdot693513+28}<C\) in the whole rectangle.
The only zero has \(d=e=1,\ x=y=0\). In particular
the entire small region contributes only through the
unbalanced branch, apart from the separately counted
trivial term.

For \(d>R\), an unbalanced match forces
\((d,F)=1\) and \(B=(1+Fwk)/d<F\). Then
\(B=d^{-1}\bmod F\), independent of w. The recovered
\((dB-1)/F\) is in at most one interval
\([kw_{\min},kw_{\max}]\), since the relative width
is below \(2^{-26}\) and \(k<2^{24}\). Require exact
division by that k and an admissible w. This yields
at most one unbalanced match over **all** starts.
In the central branch the short congruence likewise
fixes the pair independent of w, then the same
product test fixes the possible start and slot.
The [three scaled boards](gfn_theta_line_signature.py)
checked these recoveries against direct pairs.
The lower cut matters. One small group contributed
more than once on the scaled boards.

## A genuine subfamily with many independent columns

Let \(X=2^{222212}\) and use all primes \(Y<p\le X\).
These lie below R as there are more than \(2^{666639}\)
distinct starts. All are coprime to \(6Fk_j\) and
every \(p^2\) is below all candidates. Put
\(N_j(i)=1+F(w_0+6i)k_j\) for \(0\le i<W\).
For residue d equal to p the entire proper contribution
for that slot is
\[
             f_{p,j}(i)=[p\mid N_j(i)]-[p^2\mid N_j(i)] .
\]
Indeed the pair has smaller member p, it is coprime
exactly on a simple hit, and the short branch is
empty by the sign check. There is one allowed class
modulo p with exactly one class modulo \(p^2\) removed.
The low classes are distinct across j because the
\(k_j\) are distinct and below p.

Interpret the words over the binary field. Since
\(p^2\) is odd, the cyclic shift is diagonalizable
over a splitting field. The polynomial of one period
of \(f_{p,j}\) vanishes at each p-th root of unity
because the remaining \(p-1\) exponents coincide
modulo p. At every primitive \(p^2\)-th root the full
class sums to zero, leaving just the omitted monomial,
which is nonzero. Thus the frequencies for different
primes are disjoint. For fixed p the nonempty slot
columns have disjoint supports, so are independent.
This proves independence over the combined infinite
period. The common annihilator has degree
\[
          D=\sum_p(p^2-p)<X^3=2^{666636}<W/2 .
\]
Any combination zero on D successive starts is zero
everywhere by propagation. The finite matrix therefore
has full column rank \(5420000\,(\pi(X)-\pi(Y))\).

For any one slot XOR all these p contributions.
Its least homogeneous binary recurrence order is D.
A recurrence of smaller order r on the given finite
interval would have a residual with the same common
annihilator and \(W-r>D\) initial zeros. That would
force it to hold everywhere, contradicting the
nonzero primitive frequencies. This proof also gives
the exact finite order of every scalar prefix once
its number of nonzero frequencies is known.

## Scalar prefixes and the limit of the obstruction

Take h distinct slots from the panel. At a primitive
root z for one p, the response is a sum of h monomials
\(z^{a_j}\) with distinct exponents modulo p given by
the removed classes. If \(2^{p-1}\ne1\bmod p^2\),
the order of two increases by p on lifting from p
to \(p^2\). This follows since the increase divides
p, and with no increase the displayed inequality would
fail by Fermat's theorem. Thus z has degree p over
the field generated by \(z^p\) over the binary field.
Pulling out powers of \(z^p\) shows the sum is nonzero.
For such p every scalar prefix has all \(p^2-p\)
primitive frequencies.

In general, fix any nontrivial p-th root \(\eta\)
and one z with \(z^p=\eta\). Evaluate on \(z\lambda\)
for all p-th roots \(\lambda\). This is a Fourier
transform of a word on p positions with exactly h
nonzero entries, at \(a_j\bmod p\) with values
\(z^{a_j}\). Its cyclic shifts span a space of
dimension equal to the number of nonzero transform
values, by diagonalization and the Vandermonde
matrix on distinct frequencies. A basis of shifts
has to cover every coordinate in its union of supports,
so its size is at least \(\lceil p/h\rceil\).
Summing over \(\eta\) proves an unconditional lower
bound on the order for any nonempty h-slot prefix,
\[
             \sum_p (p-1)\lceil p/h\rceil
                   > 2^{666592}.
\]
Indeed the [prime-count estimates](https://doi.org/10.1215/ijm/1255631807)
on the upper half alone give over \(2^{222193}\)
primes by
\((1/222212-1.25506/(2\cdot222211))/.694>2^{-19}\).
Use \(p-1\ge2^{222211}\) and \(h<2^{23}\).
For one slot this gives \(D>2^{666615}\).
The stronger claim of order D for **every** scalar
prefix remains unproved without the extra order
hypothesis. The ordinary count at these same groups
has order at most \(1+\sum_p(p-1)\) because it
retains the entire low residue class.

This rules out materializing these individual columns
in a small common linear space, or generating their
scalar subtotal for **all starts** by a low-order
stationary binary recurrence. It leaves open a direct
calculation at one start and cancellation with other
groups in the total. A single periodic strike can be
evaluated immediately at any index despite high rank.

## Controls and next experiment

The [checker](gfn_theta_line_shared.py) uses actual
simple hits, polynomial gcds of periodic words and
binary ranks of square Hankel matrices. With
\(S=\sum p^2\) the controls use \(2S\) positions.

| Slots | Primes | S | Column rank | Rank at one fewer row than columns | Prefix orders |
| ---: | --- | ---: | ---: | ---: | --- |
| 1 | 5, 7 | 74 | 2 | 0 | 62 |
| 2 | 5, 7, 11 | 195 | 6 | 4 | 172, 172 |
| 3 | 11, 13, 17 | 579 | 9 | 4 | 538, 538, 538 |

All six ordinary comparisons had order at most
\(\sum p\). The final line was held for transfer.
The independent hand review confirmed the finite
propagation, the restriction on the scalar assertion
and the small-residue inequality.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_line_shared.py
~~~

The initial import pulled in unavailable flint. The
checker now uses an existing pure Python rank routine.
Both runs took .08 CPU / .11 elapsed M4 seconds total,
peak 20,283,392 bytes. No target primality tests, GPU,
cloud or learning. No saving in the
[matched projection](gfn_wave_quantile.md). The
[annual cost](gfn_theta_line_signature.md#price-controls-and-scope)
still requires setup overrun and all exact replies
within 13,560,613.062 seconds after proof and replay.
Next seek cancellation of the simple-prime contribution
against larger coprime pairs at a **single** start,
keeping the trivial and repeated-prime terms explicit.
