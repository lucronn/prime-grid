# Do larger cyclotomic orders add aggregate prime tests?

## Protocol · December 21, 2026

The [oriented product argument](gfn_symbol_product.md)
uses order \(A=2^{24}\) and the marked primitive root
\(B\bmod q\) at each prime divisor of a GFN. The
[dyadic unit calculation](gfn_dyadic_panel.md) analyzed
fixed numerators inside the original field. Test whether
extending to \(m=At\) supplies new information even for
these old numerators. Include rational prime components,
the base itself and multiplication by a new root of unity.
Only require the **product over all extensions** of each
marked place, counting multiplicities.

* Give a local proof for all even A and t of any parity.
  Challenge it by counting the actual Frobenius orbits of
  the marked embeddings for all even A from 2 to 32,
  \(1\le t\le24\), and every compatible residue modulo m.
  Include cases with several new odd primes and repeated
  old primes. Check the coefficient by three formulas.
* Check twists by the new root separately at the level
  of two local rows and repeated places. Use small ordinary
  finite fields on split cases to evaluate each oriented
  value independently. Require failures if the correction
  at two or the product over places is dropped. Check the
  odd-A boundary and a higher-field numerator separately.
* Reject a proposed reduction on any disagreement. An
  identity for arbitrary formal phases supplies no timing
  credit and is independent of the candidate density model.

## Exact transfer

Let \(K=\mathbb Q(\zeta_A)\), \(L=\mathbb Q(\zeta_m)\),
\(m=At\) with A even. Take any unramified marked prime of
K with residue cardinality q prime to m. Then \(q=1\bmod A\).
For a residue unit x from K the local A-th symbol is the
root of unity reducing to \(x^{(q-1)/A}\). Denote by
\(T_m(x)\) the product of the m-th symbols at **all**
places of L above this prime, each read in the same
abstract roots of unity. Define
\[
 G=\{1\le g<m:g=1\bmod A,\ (g,m)=1\},\quad
 f=|G|=\varphi(m)/\varphi(A),\qquad S=\sum_{g\in G}g .
\]
Then
\[
 \boxed{T_m(x)=\chi_A(x)^{C},\qquad
 C=\frac S t=
 \prod_{\substack{p\mid t\\p\nmid A}}(1-p^{-1})
  +[\,2\mid t,\ \operatorname{rad}(t)\mid A\,]\,A/2 \pmod A .}
\]
The inverses in the product are modular. This covers
arbitrary deep conductor changes and new odd primes.

To prove the first equality, let \(d=\operatorname{ord}_m(q)\).
The marked extensions correspond to the \(f/d\) orbits of
multiplication by q in G. This follows directly by factoring
the lifted primitive roots into Frobenius orbits. At a fixed
extension the symbol reduces to \(x^{(q^d-1)/m}\). Changing
the extension transports it by a conjugate. The exponents
g of these conjugations run once over coset representatives,
since inverting the indexing cosets just permutes them.
The sum of these representatives times \(1+q+\cdots+q^{d-1}\)
is S modulo m. The exponent on x in the product is therefore
\((q-1)S/m\bmod (q-1)\).

For integrality and the explicit formula, write P for the
product of the new prime divisors of t. In the progression
\(1+Aj,\ 0\le j<t\), its multiples of \(e\mid P\) are
\(e(h_e+Ai)\) with \(h_e=e^{-1}\bmod A\) chosen in
\([1,A-1]\) and \(0\le i<t/e\). Inclusion-exclusion gives
\[
 S/t=\sum_{e\mid P}\mu(e)
   \left(h_e+\frac A2(t/e-1)\right).
\]
The first sum gives the product, and e is always odd so
the parity corrections cancel unless \(P=1\). This proves
the formula. The correction cannot be dropped at even A.
For odd A take \(A=3,m=6,q=7\). The residues 1 and
\(-1\) have the same cubic character and opposite sixth
characters. This is precisely the extra sign excluded by
the even-order hypothesis.

## New root twists and general numerators

The new root itself gives the same symbol at every upper
place, namely \(\zeta_m^{(q^d-1)/m}\). Thus
\[
 T_m(\zeta_m)=\zeta_m^{(q^f-1)/m}.
\]
Indeed the ratio \((q^f-1)/(q^d-1)\) is \(f/d\bmod m\).
The map \(q\mapsto(q^f-1)/m\bmod m\) is additive under
multiplication on G lifted to integers, by expanding
the product of two numbers equal to one modulo m. It
follows that for a product of marked primes of norm N,
counted with multiplicity, every numerator \(x\zeta_m^j\)
with x from K gives the global value
\[
 \chi_A(x)^{C}\ \zeta_m^{j(N^f-1)/m}.
\]
The second exponent uses just N modulo \(m^2\).
In particular the base marked by \(\zeta_A=B\bmod q\)
has original aggregate exponent
\(\sum_{q\mid N}v_q(N)(q-1)/A=(N-1)/A\bmod A\).
Both physical GFN grids satisfy \(A^2\mid N-1\). Raising
the symbol order leaves the base value one. For all
rational components together, every new observation
in this class is already determined by the old oriented
symbols and the known integer. Formal factor-count
ambiguity from the [earlier study](gfn_symbol_product.md)
cannot be resolved by these added coordinates.

There is a remaining distinction for any general unit
y from L. The t-th power of its full product is
\[
 T_m(y)^t=\chi_A(\operatorname{Norm}_{L/K} y).
\]
Locally, raising to t changes the symbol order to A,
which is compatible with the finite-field norm by the
geometric-series exponent. Multiplying the local norms
gives the field norm modulo the lower prime. Thus for
a supplied norm symbol there are at most t choices per
new numerator. This bound alone leaves possible new
information in individual higher units. It also leaves
the cost of selecting and evaluating any single lift open.

## Checks and relevance to the search

The [driver](gfn_symbol_lift.py) checked 384 groups and
4,100 compatible q classes. Of these, 2,761 had multiple
extension places of nontrivial degree. The orbit sum,
inclusion-exclusion result and reduced totient ratio
with its dyadic correction agreed throughout. Removing
the correction changed 93 group results. The new-root
identity passed all 58,322 ordered two-row checks with
a changed lift of the first row.

In ordinary prime fields through 1,000 and at all split
even orders through 120, use the numerators
\(x\zeta_m,\ x=2,3,5,7\) when nonzero. The 10,189
direct products agreed. A single chosen place differed
6,328 times and neglecting orientation differed 4,294
times. The 2,549 separate norm checks at \(1-\zeta_m\)
all passed. An independent implementation checked 448
groups, 16,176 residue-field exponent cases and 27,316
ordinary products. A further dyadic check covered 11,576
prime multisets and 14,254 changes of order in subtowers.

This transfer rules out a new test using only the
specified complete products of old numerators and root
twists, even if computed for free. The new bits of a
general higher unit beyond its norm need separate study.
There is no change in the screened candidate supply,
required full tests or proof costs from this transfer.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_symbol_lift.py
~~~

The M4 run used .16 CPU / .21 wall seconds at low priority,
peak RSS 28,442,624 bytes. Independent checks used .19
CPU seconds. No new cloud work or target labels.
