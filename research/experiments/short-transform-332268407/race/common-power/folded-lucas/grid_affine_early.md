# Can short congruence tests prioritize the sieve survivors?

On the [fresh affine grid](grid_affine_support.md), a controller may read the
small-prime screen, both ends of every number and the outcome of up to
\(2^{80}\) adaptive modular equality checks. At depth 16 million in the
model below, its chance to find a prime with 14 final guesses is below
**0.000600%**. A 50% chance requires **at least 1,167,543** final guesses.
This is an upper bound on the success of a specified kind of shortcut.
It applies for any fixed eligible q, with fresh starts. The
[deterministic lift](grid_affine_projection.py) has fixed starts.

[Interval bounds, exact controls and timing replay](grid_affine_early.py)

## What the search sees

Use order 256, \(N=332192810,\ W=9699690,\ S=128Wq,\ K=\lceil2^N/S\rceil\),
the offset r and the admissible strides B of the affine grid. Fix all
strides. Each of 16 lines has its own independent uniform start A in
\([K,2K)\) and \(2^{22}\) labels \(n_i=r+S(A+iB)\).
Set \(P=\prod_{19<p\le2^{22}}p\), over primes. The search receives
q, all strides, all \(A\bmod P\), and thus the whole sieve. In
addition give it \(A\bmod 2^v\) for each line and the prefix
\(\lfloor n_i/2^{N+1-v}\rfloor\) of every label. This includes both
ends of the binary Euler exponents to v bits. The v=0 cases can keep
the single leading bit too.

The controller can perform any computation on this information and
independent coins. It can branch on these two kinds of answers.

* An equality check asks whether an expression is zero modulo a
  surviving label or a product of distinct surviving positions. Use
  the hidden starts, the labels and public rational constants of at
  most \(2^{60}\) bits per component. Binary gates add, subtract,
  multiply or divide by units, with total dependency depth at most D
  from the inputs to the check. Reuse is allowed. Reductions must
  preserve the result modulo the queried modulus. A failed required
  inversion must abort the run or be impossible. Count up to \(2^{80}\)
  such checks on any path. The answer is a single bit.
* An exact primality query returns whether a specified label is prime.
  Count every proposed final candidate, including any untested output,
  toward the budget g. The search may stop at the first prime.

This covers comparisons of early power residues with prescribed
values, including a shared arithmetic circuit followed by many checks.
Reading intermediate residue bits, computing gcds to observe partial
divisibility, and choosing instructions from hidden middle digits are
outside the model. A whole product test of zero and a test for a
nontrivial common divisor have different answers on mixed groups.

## One path through an adaptive search

Condition on the public data. For each line the compatible A form
one progression of step \(P2^v\) because each exposed prefix is
monotone in A. The prefix vector takes at most \(2^{v+24}\) values
on one line, by adding changes across its positions. The starts
on different lines remain independent. Put \(H=215000000-2v\).
Since \(K>2^{221243915}\) and P has 6,048,083 bits, the chance that
any of the 16 resulting progressions has fewer than \(2^H\) entries
is at most
\[
 2^{4+v+24+6048083+v+H-221243915}<2^{-195800}.
\]
Ignore this event with the stated charge. Every survivor now ranges over
a reduced progression of at least \(2^H\) terms and step \(T=SP2^v\).
The [Brun–Titchmarsh inequality](https://en.wikipedia.org/wiki/Brun%E2%80%93Titchmarsh_theorem)
on the interval of length \(JT\) for its J terms bounds its prime
probability by
\[
 \rho=\frac{2T}{\varphi(T)H\log 2}.
\]
The replay bounds \(T/\varphi(T)\) by the product through \(2^{22}\)
times \(1+2^{-492}\) for the 216,697 distinct 512-bit primes of q.

Follow a reference path with all primality queries answered negatively.
For an equality query, expand its formal numerator with integer
coefficients by cross multiplication. For each targeted label substitute
\(A=-(r+SiB)/S\) in the corresponding start. Answer yes if the
resulting polynomial in the remaining starts vanishes identically for
**every** targeted label. The linear label polynomials are primitive,
pairwise nonassociate and irreducible over the rationals. Hence their
product divides the original numerator over the integers by Gauss's
lemma. A formal yes holds on every valid evaluation, even if two
evaluated labels share a divisor.

For a formal no fix one offending position. Its specialized numerator
has degree at most \(2^{D+1}\) in the other starts. By the polynomial
zero bound on independent finite sets it becomes exactly zero with
probability at most \(2^{D+1-H}\). Otherwise fix the other starts.
With unreduced numerator and denominator pairs, substitution leaves
input log heights below \(2^{60}+1\). One gate at most doubles the
maximum log height and adds one. Thus a changed answer requires
\(n_i\mid C\) for a fixed nonzero integer with
\(\log_2 |C|<2^{D+62}\). The substitution is valid because S is a
unit modulo the label. The same reasoning works with labels as inputs
by specializing same-line labels to \(S(j-i)B\).

Put \(y=D+2048,\ Y=2^y\). If C has a prime divisor above Y,
the probability that this prime divides the label is at most
\(1/Y+2^{-H}\). There are fewer than \(2^{D+62}\) such divisors.
Across all checks the bound is below \(2^{-1900}\). Otherwise a
changed answer requires a label all of whose prime divisors are at
most Y. Charge this once for the entire grid. All charges concern
the first deviation, so the reference path is fixed before any
hidden start is supplied. Every prime query on that path costs at
most \(\rho\) in the union bound, including the first successful one.

## A truncated divisor estimate for the smooth exception

For even y, the chance that a single label contains a prime power
\(p^j>Y\) with \(p\le Y\) is at most \(4/\sqrt Y\). Take the
smallest such j for each p, so \(p^j\le Y^2<2^H\) and use
\(2/p^j\) for its probability. Sum \(2/Y\) through \(\sqrt Y\)
and bound the rest by the tail of \(2/k^2\).

For \(0<t<5,\ \delta=t/\log Y\), put
\(w(p^j)=p^{j\delta}-p^{(j-1)\delta}\) for \(j\ge1\), extend
multiplicatively, and set \(w(1)=1\). For \(b=H-64,\ h=b/y\) define
\[
 F_h(n)=\sum_{\substack{a\mid n,\ a\le Y^h\\p\mid a\Rightarrow p\le Y}}w(a).
\]
A divisor a in this range occurs with probability at most
\((1+2^{-64})/a\). Therefore
\[
 E F_h \le (1+2^{-64})\prod_{p\le Y}\frac{1-1/p}{1-p^{\delta-1}} .
\]
For the log of the product use the upper bound
\[
 U=\sum_{j\ge1}\frac{t^j}{j\,j!}+5\delta e^t+15\delta .
\]
Indeed \(\log x-3\le\sum_{p\le x}\log p/p\le\log x+2\) for \(x\ge1\).
For the upper estimate use the [factorial argument](grid_affine_depth.md#survivor-counts-beyond-the-full-period).
For the lower estimate use \(\log(m!)/m\ge\log m-1\) with
\(m=\lfloor x\rfloor\), subtract the higher powers bounded by
\(\sum_{k\ge2}\log k/(k(k-1))<1.4\), and allow
\(\log(x/m)\le\log(3/2)\) for \(m\ge2\).
The higher-power sum follows by summation by parts and
\(\log(1+1/k)\le1/k\). Apply partial summation with increasing
weight \((u^\delta-1)/\log u\) to the first powers. The main
integral is \(\int_0^t(e^s-1)ds/s\), and the endpoint and integrated
errors cost at most \(5\delta e^t\). The remaining log terms cost at
most \(\delta\sum_{k\ge2}(\log k)k^{-3/2}/(1-2^{-3/4})<15\delta\)
by integrating the decreasing function from two, since \(\delta<1/4\).

For a smooth n outside the prime-power exception, every maximal
prime power is an item of size \(x=\log_Y(p^j)\le1\). With
\(s=\log_Y n-h,\ c=1-e^{-t}\), define
\[
 G_m(u)=\sum_{j=0}^m c^j\frac{u(u+1)\cdots(u+j-1)}{j!}.
\]
The empty product is one. A lower bound using multiple divisors is
\[
 F_h(n)\ \ge\ e^{t(h-1)}G_{\lfloor h\rfloor}(s+1),\qquad s\ge-1.
\]
For \(-1\le s\le0\) the entire divisor sum is \(n^\delta\)
and \(G_m(s+1)\le e^{t(s+1)}\). For \(0\le h<1\) the divisor
one suffices. Otherwise remove one item of size x. Skipping it
leaves parameters \((h,s-x)\). Including any positive power and
charging the full x leaves \((h-x,s)\) with total weight
\(e^{tx}-1\). After normalization by \(e^{t(h-1)}\), the latter
coefficient becomes \(1-e^{-tx}\). The induction follows from
\[
 G_m(u)-G_m(u-x)\le (1-e^{-tx})G_{m-1}(u),\qquad u=s+1>1.
\]
Indeed the generating function for \(G_m(u)\) is
\((1-cz)^{-u}/(1-z)\). For the difference multiply by
\(1-(1-cz)^x\), whose coefficients are nonnegative with zero
constant term and sum \(1-e^{-tx}\). The previous coefficients of
the first series are at most \(G_{m-1}(u)\).

Use \(s\ge(N-b)/y\), then Markov and the union bound over positions.
The total probability of any prime in g guesses is at most
\[
 g\rho+2^{-195800}+2^{80+D+1-H}+2^{-1900}+
 2^{26}\left[
 \frac{4}{\sqrt Y}+
 \frac{(1+2^{-64})e^{U-t(h-1)}}{G_{\lfloor h\rfloor}(1+(N-b)/y)}
 \right].
\]
The replay retains the smaller explicit large-prime term.
All inequalities above apply to the choices in the table.

## Counts and timing

Charge each exact query just D writes of N bits at 320 decimal GB/s,
with the entire screen free, every guess verified for that cost and a
365-day year. This models the cost of continuing individual tests with
dense states. The query lower bounds also apply on their own, independent
of the write assumption.

| D | v | t | 14 guesses, upper | Guesses required for 50% | Guesses in a year | One-year upper |
|---:|---:|---:|---:|---:|---:|---:|
| 14,000,000 | 14,000,000 | 3.9 | 0.000587% | 1,193,064 | 17,359 | 0.728% |
| 16,000,000 | 16,000,000 | 3.7 | 0.000600% | 1,167,543 | 15,189 | 0.651% |
| 18,000,000 | 18,000,000 | 3.5 | 0.001192% | 1,142,010 | 13,501 | 0.592% |
| 20,000,000 | 20,000,000 | 3.3 | 0.101109% | 1,114,260 | 12,151 | 0.645% |
| 20,000,000 | 0 | 3.6 | 0.000642% | 1,371,700 | 12,151 | 0.444% |
| 25,000,000 | 0 | 3.3 | 1.555% | 1,329,063 | 9,721 | 1.909% |

The replay checked 3,401 exact rational cases of the divisor induction
and 16,384 modular comparisons including two deliberate exceptions.
It also tested the [two-power construction](grid_affine_power_share.md)
on eight reduced lines of 256 positions per size after sieving through
251. Each group uses its surviving product modulus for the two powers
and a short power at each retained index. All 2,591 Euler residues
agreed with separate modular powers, including every one of the
264 FLINT-proven prime occurrences. Median CPU milliseconds over five
runs on one thread, with the three schedules shuffled each time, were

| Scale exponent | Survivors | Individual | Groups of 4 | Groups of 16 |
|---:|---:|---:|---:|---:|
| 64 | 637 | 0.875 | 1.186 | 1.454 |
| 128 | 723 | 2.484 | 4.188 | 8.428 |
| 256 | 663 | 6.928 | 18.577 | 51.278 |
| 512 | 568 | 23.231 | 100.130 | 289.764 |

These are costs of screening at reduced size. A successful selection
still needs the [final proof](grid_radial_order_tree.md#certificate).
A distinct route is to [draw a number satisfying a root condition](grid_affine_root_mass.md)
directly, so its initial distribution differs from the one treated here.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_affine_early.py
~~~
