# Binary sections of group answers at the fixed target

## Protocol · 2026-12-18

The [joint series test](quadratic_line_cartier.md) varies
the coefficient index. Test a different proposed shortcut
at the **actual** \(A^2\) with the complete split-prime wheel.
For each fixed odd stride \(s\) and scan length \(l\), seek
a compact binary linear representation of the exact parity
as a function of the starting index \(a\). Include all
wraps. Work on the [original family](quadratic_line_cubes.md)
and use the odd-coordinate bit with its
[proved error bound](quadratic_line_differences.md).

* At a contiguous split into equal halves, seek rank
  \(>2^{300000}\) for every odd stride and every
  \(1\le l\le2^{23}\), conditional only on enough
  prime mass for half odds on \(2^{23}\) uniform slots.
  Apply the same test to the true prime bit. Distinguish
  arbitrary uniform starts from an individual start,
  and a linear representation from nonlinear computation.
* XOR two queries starting one step apart. For the
  resulting shift \(T=ls\bmod R\), prove a lower bound
  on the number of transitions without a prime-pair
  model. Use an integer \(1\le h\le2^{33}\) with small
  signed displacement \(hT\bmod R\), and a prime
  \(q=7\bmod8\) above \(2^{26}\) coprime to both that
  displacement and \(A\). Force a valuation one within
  \(2q\) steps in one direction. Compare with a constant
  or short-period synthetic bit sequence. Verify supply
  by the independent four-class quotient census through
  \(2^{30}\). Use no target-size modular powers.
* Restrict to a constant wrap direction for the second
  endpoint. Pair two distinct inert primes per coordinate
  of the [orientation argument](prime_rank.md) and
  adapt their roots to the two endpoints over prime
  squares. Count all fibers and the single straddling
  column. Reconstruct the rank inequality through the
  carry of adding \(s\) at the cut. Test whether
  ignoring either the carry, the endpoint wrap or
  the second prime can give incorrect conclusions.
* Exhaust actual miniature draws on a fixed split
  wheel \(7\), \(Z=56\), \(A=2^{2k+1}-1\) for
  \(k=9,12\), \(R=64,256\) respectively. Choose the
  odd \(t_0\) forcing \(Zt_0=2\bmod9\).
  Generate true bits with FLINT, and projection bits
  with the independent ideal allocation from the
  [joint replay](quadratic_line_cartier.py). Compare
  to direct points on the five smallest and five largest
  indices. Test all odd strides and lengths 1 through
  16 on all starts. Require the difference identity,
  transition lower bound on nonzero profiles, the
  carry-aware rank bound, and a failure of a naive
  untranslated or carry-free identity.
* Test planted multi-coordinate CRT templates on
  synthetic integers using the same line polynomial
  before index truncation. Take three pairs from the
  first usable \(7\bmod8\) primes above seven. Check
  all directions of every swap, both possible wrap
  constants and each intended valuation. Include
  a miniature that loses a zero by taking the other
  lift. Compare with the unsigned diagonal construction
  using just one endpoint. Test the small-step lemma on
  every nonzero displacement through period 256.

This is a test of a representation class, with no new
predictive set or assumed timing gain. Use a single
low-priority CPU thread, no target powers, GPU or Colab.
Charge the full query budget including final proof and
independent replay.

## Result on the actual wheel and coefficient

Let \(f(i)\) be either the prime bit or the parity of
positive odd \(x,y\) with \(x^2+8y^2=N_i\). Put
\[
 Q(a)=\bigoplus_{j=0}^{l-1} f((a+js)\bmod R),
 \qquad B_0=2^{41694304},\quad R=B_0^2 .
\]
Here \(s\) is any odd stride, \(1\le l\le2^{23}\).
Use indices \(a=r+B_0 c,\ 0\le r,c<B_0\).
The complete joint section matrix \((Q(r+B_0 c))_{r,c}\)
has binary rank **greater than \(2^{346905}\)**,
provided the global fraction of primes is at least
\(2^{-24}\). For either bit this retains every full
candidate constraint, including the actual \(A^2\),
\(Z\), wheel and any repeated factors. It uses the
same \(s,l\) throughout the matrix.

The premise follows from the working 1.10–1.30 mean
band. More generally, for any plan that returns one of
at most \(2^{23}\) preplanned uniform slots, a smaller
prime fraction already gives success below one half
by a union bound. Both flags are one at every prime by
[reciprocity](quadratic_line_fourth.md). Each flag
is zero whenever \(v_q(N_i)=1\) at a prime
\(q=7\bmod8,\ 2^{26}<q<2^{30}\). Indeed \(N_i>q\)
and minus two is a nonsquare modulo \(q\), so \(q\)
divides both coordinates of any representation.

### Finding enough nonzero differences for every stride

Write \(T=ls\bmod R\). Querying two starts gives
\[
 g(a)=Q(a)\oplus Q(a+s)=f(a)\oplus f(a+T)
\]
with cyclic indexing. Some \(1\le h\le2^{33}\)
has signed displacement \(d=hT\bmod R\) of absolute
value at most \(R/2^{33}\). Partition the ring into
\(2^{33}\) equal intervals and take a difference among
\(2^{33}+1\) multiples. The order of \(T\) is at least
\(R/2^{23}\), so \(d\ne0\).

The [floor-quotient sieve](quadratic_line_cartier.py)
counts **12,610,153** primes in the indicated range and
class. Its count through \(2^{26}\) agrees with the
[progressions modulo 16](quadratic_line_window.md).
At most \(\lfloor(166096417+83388608)/26\rfloor
=9595577\) of them divide \(Ad\), by size. Choose one
of the others. The index polynomial
\[
 N_i=A^2-2 Z^2(t_0+18i)^2
\]
has two simple roots modulo this \(q\), since two
is a square there and \(q\nmid 18ZA\).

From any marked position choose the direction of
\(d\) with room for \(2q\) steps inside the ordinary
index interval. Indeed \(2q|d|<R/4\). Within the first
\(q\) steps reach one chosen root. Another \(q\)
steps gives the same root but a different lift modulo
\(q^2\). At least one has valuation one, hence flag
zero. Thus in the cyclic \(T\)-walk, going forward
or backward, each one reaches a zero within
\(2qh<2^{64}\) steps. Charge it to the first transition
on the path. Even allowing \(2^{64}\) starting positions
on **each** side of a transition, this gives
\[
 \#\{a:g(a)=1\}\ \ge\ 2^{-65}\#\{a:f(a)=1\}
 \ \ge\ 2^{-89}R .
\]
This argument only uses the explicitly forced zeros.
General periodic flags of substantial density can have
an identically zero difference.

### A paired obstruction on both endpoints

There is at most one partial column where the wrap
indicator of \(a+T\) depends on \(r\). Drop that
column, losing at most \(B_0\) positions. Choose the
more populated of the two remaining sectors of \(g=1\).
It contains more than \(2^{-91}R\) ones. All of its
columns have a common ordinary displacement
\(D=T\) or \(T-R\), even after interchanging rows.

Choose \(m=347000\) disjoint pairs \((p_j,q_j)\)
among the counted primes not dividing \(A\). The
previous supply leaves more than \(2m\). For each
such prime \(p\) choose a residue \(\beta_p\bmod p^2\)
giving \(v_p(N_{\beta_p})=1\). All but one lift of
each simple root work. For \(M_j=(p_jq_j)^2\) fix
\[
 b_j=\beta_{p_j}\pmod {p_j^2},\qquad
 b_j=\beta_{q_j}-D\pmod {q_j^2}.
\]
Consequently \(a=b_j\bmod M_j\) forces both endpoint
flags zero within the sector. Put \(P=\prod_j M_j\).
Then \(P<2^{120m}=2^{41640000}<B_0\).

Color a matrix entry by the **unordered** pairs
\[
        \{r,\ b_j-B_0c\}\pmod {M_j},\qquad 1\le j\le m .
\]
At each retained one the pair has unequal entries,
so there are fewer than \(P^2/2^m\) colors. For one
orientation of a color the two ordered residues fix
\(r,c\bmod P\), since \(P\) is odd. At most
\(\lceil B_0/P\rceil^2<4R/P^2\) entries have those
residues. Therefore some color contains more than
\(2^{m-93}\) distinct orientations among the ones.
Choose one cell per orientation. For any two selected
cells, a reversed pair at one coordinate forces **both**
crossings to have index \(b_j\bmod M_j\). Both crossings
are zero, and the two rows and columns are distinct.
This gives an identity minor of the difference matrix.
It applies the [earlier orientation principle](prime_rank.md)
to a joint wrapped query with two endpoints.

### Restoring the query and its carry

Write \(s=s_0+B_0s_1,\ 0\le s_0<B_0\). To compute
the matrix for \(Q(a+s)\), permute the low words by
\(s_0\). Each of two sets of rows uses one cyclic
column shift, \(s_1\) or \(s_1+1\), according to
the low carry. Thus its rank is at most twice that
of the original query. Subadditivity bounds the rank
of \(g\) by three times the rank of \(Q\), proving
the stated lower bound.

In particular a linear binary digit program reading
the start in either significance order factors the
matrix through its intermediate state vector. Its
dimension must exceed \(2^{346905}\). A deterministic
state diagram also requires at least as many distinct
states there. A dense single-bit pass through that many
states needs over \(2^{346838}\) years at 320 decimal
GB/s. This concerns exact explicit representations
across all starts. It leaves open a nonlinear algorithm,
an implicit state update, an approximation with measured
error, or a calculation using a specific sampled start.

## Replay and cost

Run the [checks](quadratic_line_start_sections.py) with
the [single-thread environment](quadratic_line_supply.md).
There were 502 displacement checks, including 71
cases of short order outside the nonzero condition,
3,448 two-visit checks and seven periodic counterexamples.
In 1,152 crossed endpoint checks on three-coordinate
templates the wrong wrap offset failed 768 times.
The single-root construction missed the specified
second valuation in all 18 checks and there were six
exceptional lifts among the six chosen primes.

At periods 64 and 256 there were 17 and 38 primes
and 18 and 39 odd marks. Independent direct positive
enumeration tested 13,385,571 possible second coordinates
on 20 labels. The two start arrays gave 1,114,112
start comparisons and 5,120 rank inequalities. Translation
raised rank in 1,279 cases. Suppressing the low carry
changed 5,119 arrays and ignoring endpoint wrap changed
5,040. The prime-researcher independently checked the
displacement bound, the sector crossing and the
factor of three from translation.

The final M4 replay used 1.38 CPU seconds, 1.45 wall
seconds and 83,771,392 bytes peak RSS. The first pass
took 1.40 CPU seconds. No GPU, cloud, fresh predictor
holdouts or target powers. The [six-block schedule](quadratic_line_fourth.md)
still requires 23 answers at an average 8.914–10.369
days each with all remaining setup and decoding included.
The explicit linear representation exceeds this budget.
The direct model for this line remains 364,394–601,461
T4-years for 50% including proof and replay.
