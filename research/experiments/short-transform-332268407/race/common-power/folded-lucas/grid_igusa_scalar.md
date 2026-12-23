# Can a recurrence predict just one parity?

Fixing the requested precision \(r\), the minimum order of a binary
linear recurrence for either [initial answer](grid_translate_family.md)
as a function of depth is **exactly \(2^r\)**. Even the XOR of both
answers needs order **\(2^{r-1}\)**. These orders count one-bit states
in a linear realization from depth zero. They apply to the individual
answers, complementing the [recurrence result for the whole series](grid_igusa_witt.md).
[Replay](grid_igusa_scalar.py)

Letting the precision increase with depth is a separate possibility.
At fixed width \(b=27\) every arithmetic progression of eligible
exponents has an infinite subprogression with **all** individual
parities zero and every candidate composite. A finite automaton
reading the binary exponent can never assert a hit on infinitely
many exponents without making a false assertion. These obstructions
leave direct calculations specialized to one exponent open.

## Exact rank at fixed precision

Set \(L=2^r\). At depth \(m\) let \(f_m(t)\) be the parity of
leaves with \((z-1)/4=t\bmod L\). The [moment order theorem](grid_sphere_sections.md)
gives
\[
 \sum_t f_m(t)(1+X)^t = X^m+O(X^{m+1})\pmod{X^L}
\]
for \(m<L\), and zero for \(m\ge L\). Thus the last nonzero row
is at \(m=L-1\), and **every entry there is one**. Indeed
\(\sum_{t=0}^{L-1}(1+X)^t=X^{L-1}\) and the power basis in
\(1+X\) is invertible. In particular \(t=L/4,3L/4\) both finish
with one. Their XOR is the corresponding entry after reducing to
period \(L/2\), with last one at \(L/2-1\).

A binary sequence with last one at index \(h-1\) has exact linear
recurrence order \(h\). The leading \(h\)-by-\(h\) Hankel matrix
has ones on the antidiagonal and zeros beyond it, hence full rank.
The recurrence outputting zero after \(h\) entries attains the
bound. From a later starting depth \(s\) subtract \(s\) from the
order, flooring at zero. For the actual \(s=166096419,\ r=166096393\)
even the XOR needs more than \(2^{166096391}\). This concerns a
constant-coefficient linear prediction that works for all subsequent
depths. It does not bound a recurrence designed for a finite window.

Another consequence concerns a formal series in which depth and
precision are separate exponents. With either probe define
\(B(x,y)=\sum_{m,r\ge2} f_m(c2^{r-2})x^m y^r\), where the row
uses precision \(r\). This series is transcendental over
\(\mathbf F_2(x,y)\). Otherwise the multivariate automaticity
theorem for algebraic power series over finite fields gives a
finite automaton for the coefficients on synchronized binary
digits of \(m,r\). Take \(m=2^r-1\), so the output is one. Read
most significant digits first, reversing the regular language if
needed. The initial pairs \((1,0)\) eventually repeat a state.
Repeating that loop increases \(m\) with \(r\) fixed while preserving
the output, contradicting the zero rows.

## Changing precision with the exponent

Here let \(b\ge1\) be fixed, \(r\ge2b+2,\ m=r+b-1\), and
\[
 n_j(r)=2^{2r+2b+1}-(1+2^rj)^2,\qquad
 |j|\le\lfloor2^b\sqrt2\rfloor,\quad j\text{ odd},\quad
 3\nmid1+2^rj .
\]
Choose an arbitrary starting \(r_0\). Every prime divisor of
\(n_j(r_0)\) is \(\pm1\bmod8\), since two is a quadratic residue.
As \(n_j(r_0)=7\bmod8\), there exists a prime \(p_j=7\bmod8\)
with odd valuation \(v_j\). Define the **odd** integer
\[
 A=\operatorname{lcm}_j\left(p_j^{v_j}(p_j-1)/2\right).
\]
The order of two modulo \(p_j^{v_j+1}\) divides the corresponding
term by Euler's criterion and lifting. Consequently all exponents
\(r=r_0\bmod 2A\) have the same eligible labels and preserve each
chosen valuation.

Every odd representation parity would now require
\(n_j(r)=p_j t^2\). The [order argument](grid_sphere_order.md)
applies verbatim to \(D=2r+2b-1\). Its proper divisors are at most
\(D/3<r\), and the exceptional order one trace still fails modulo
eight. Thus \(D\) divides \(h(-p_j)\). But \(h(-p_j)<p_j\), simply
by at most \(2a\) choices of middle coefficient at
\(a\le\lfloor\sqrt{p_j/3}\rfloor\). Once \(D>\max_j p_j\) every
label has parity zero. Taking multiples of any further step
preserves the conclusion on a subprogression through \(r_0\)
after an initial finite segment.

This rules out any eventually periodic affirmative rule that
certifies a hit infinitely often, including a fixed-order linear
recurrence over a finite ring. The odd modulus also handles
automata reading binary digits of \(r\). If such a rule accepts an
arbitrarily long word, choose one longer than the number of states
plus one. Before the final bit there is a nonempty loop. Repeat
the loop extra times, keeping the suffix and thus the parity of
\(r\) fixed. Each traversal acts on the running residue modulo
\(A\) by \(u\mapsto2^\ell u+v\), a permutation. Arbitrarily many
extra traversals restore the original residue. This yields
arbitrarily large accepted exponents at which all labels have
zero parity. No assumption of infinitely many primes is needed.
The same argument allows the rule to assert just that at least
one candidate is prime.

## Checks

The replay explicitly ranked 126 scalar Hankel matrices through
\(r=8\) at three shifts and two starting depths. For example at
precision 8 the individual last ones are at depth 255 and their
XOR ends at depth 127. Six small families had an odd initial
answer and a total of 40 labels. All 40 odd valuations persisted
at the constructed exponents, where \(D>p_j\) proved zero parity
for every label. At \(r_0=4,b=1\) the replay also inserted
513,336 extra leading ones into the binary word 100 and checked
the prime-power witness directly at the new exponent.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_igusa_scalar.py
~~~
