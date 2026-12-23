# What generic square labels can reveal about a sign

When a label groups two addresses, finding the sign of a particular
address's partner takes order \(\sqrt n\) quantum queries in the worst
case, for balanced signs on \(n\) addresses. Given only copies of the
uniformly prepared state, the same target needs order \(n\) copies.
Detecting whether *any* addresses are paired is a separate task.

The [arithmetic sign test](all_pairs.md) identifies opposite roots
before multiplying their signs. Here each address represents one such
opposite pair. Each has a known sign. A label stands for a common square.
We study arbitrary label assignments, with random assignments for the
detection problem. Modular multiplication, CRT structure, numerical
square labels and compatibility with doubling are absent. The results
bound approaches that must work on these abstract oracles. An algorithm
using the arithmetic of actual Mersenne squares lies outside the bounds.

## A specified target

Take even \(n\ge4\), with equally many signs of each kind. Give the
algorithm a target address \(t\), its label \(f(t)\), and the signs.
Every label in the range of \(f\) has exactly two preimages. We ask
for the product of the signs at those two addresses for label \(f(t)\),
with error at most \(1/3\) on every assignment. This is equivalent to
finding the sign at the other address. Ordinary Grover search on
\(x\ne t,\ f(x)=f(t)\) suffices in \(O(\sqrt n)\) queries.

**Swaps.** Fix the same range and target label for all oracles. Let
\(A,B\) partition the other addresses by sign, of sizes \(a,b\).
Partition the oracles into \(X,Y\) by whether the partner is in \(A,B\).
For \(f\in X\) with partner \(i\), swap its labels at \(i\) and any
\(j\in B\). The resulting \(g\in Y\) has partner \(j\).
The relation has degrees \(b,a\) and \(R=b|X|=a|Y|\) edges.

Let \(l(f,x)\) count incident swaps changing address \(x\). On a changed
address of an edge \((f,g)\), \(l(f,x)l(g,x)\le\max(a,b)\).
At the partner every swap changes the address. On the other side only
one swap does.

To see the query lower bound, sum the real overlaps of the algorithm's
states over edges, purifying any intermediate measurements. The sum
starts at \(R\). The two output distributions on an edge must favor
opposite answers with probability at least \(2/3\). Cauchy–Schwarz
on the two measurement subspaces bounds the final overlap by
\(2\sqrt2/3\) per edge. Between oracle calls overlaps are preserved.

Write \(p_f(x)\) for the squared query amplitude at \(x\) before one
call. A call can change the sum by at most
\[
 2\sum_{f\sim g}\sum_{x:f(x)\ne g(x)}\sqrt{p_f(x)p_g(x)}
 \ \le\ 2\sqrt{\max(a,b)|X||Y|}.
\]
The first inequality uses the operator norm bound 2 on the difference
of two query unitaries, block by block in the address. For the second,
divide each probability by its incident count \(l\), pull out the
square root of the maximum load product, and apply Cauchy–Schwarz.
The divided probabilities sum to at most one per oracle. Thus the
number of queries is at least
\[
 \frac{1-2\sqrt2/3}{2}\sqrt{\min(a,b)}.
\]

**Copies instead of queries.** The joint state is
\(\lvert\psi_f\rangle=n^{-1/2}\sum_x\lvert x,f(x)\rangle\).
On each edge the overlap is \(1-2/n\). The trace distance for \(m\)
copies is \(\sqrt{1-(1-2/n)^{2m}}\le2\sqrt{m/n}\).
Success at least \(2/3\) on both inputs requires distance at least
\(1/3\), hence \(m\ge n/36\). If the label is measured first,
only two labels have different conditional states. They occur with
total probability \(4/n\). A union bound gives \(m\ge n/12\).
Discarding measured labels can only decrease distinguishability.

An address measurement on a copy already conditioned on \(f(t)\)
returns the partner with probability \(1/2\). In a uniform preparation
that label occurs with probability \(2/n\). Supplying many independently
conditioned states for free would change the model.

## Detection without a specified target

Consider two priors on maps to a common set of \(n\) labels. The first
is a random permutation. The second draws a uniform perfect matching
\(\pi\), then assigns its \(n/2\) edges uniformly distinct labels.
The same hidden map is used for all \(m\) copies. Arbitrary joint
measurements are allowed. No extra oracle is given.

After discarding the labels the one-copy states are \(I/n\) and
\(\rho_\pi=(I+P_\pi)/n\), with \(P_\pi\) the permutation matrix
interchanging endpoints. Let \(\sigma=\mathbb E_\pi\rho_\pi^{\otimes m}\),
\(d=n^m\) and \(C\) be the number of vertices with the same partner
in two independent matchings. Direct multiplication gives
\(n\,\mathrm{tr}(\rho_\pi\rho_{\pi'})=1+C/n\).
For trace distance \(D\), the matrix Cauchy–Schwarz inequality gives
\[
 4D(\sigma,I/d)^2\le d\,\mathrm{tr}((\sigma-I/d)^2)
  =\mathbb E(1+C/n)^m-1 .
\]

The number \(J=C/2\) of shared edges has binomial moments
\[
 \mathbb E\binom Jj=
 \frac{\binom{n/2}j}{(n-1)(n-3)\cdots(n-2j+1)}\le\frac1{j!}.
\]
Fix one matching and ask that \(j\) specified edges occur in the
other. Expanding \((1+u)^J\) for \(u=e^{2m/n}-1\) now gives
\(\mathbb E(1+C/n)^m\le\mathbb E e^{2mJ/n}\le e^u\).
Using \(e^x\le1/(1-x)\) twice yields, for \(4m<n\),
\[
 D(\sigma,I/d)\le\tfrac12\sqrt{2m/(n-4m)}.
\]
At \(m\le n/10\) this is below \(1/3\).

**Keeping classical labels.** Replace the measured tags by an
independent tuple of uniformly distinct tags. This comparison uses
\(m\le n\). Conditioned on the sampled fibers being distinct, their
actual tags already have precisely that law, independently of their
address states. Couple the two experiments on this event. A repeated
fiber has probability at most \(\binom m2/n\) under the permutation
prior and \(2\binom m2/n\) under the matching prior. Thus the trace
distance increases over the discarded-label bound by at most
\(3\binom m2/n\). For \(n\ge64,\ m\le\sqrt n/3\), we have \(m\le n/24\).
The discarded bound is below \(1/6\) and the repeat term at most \(1/6\).
This proves the necessary \(\Omega(\sqrt n)\) copy count. Repeated-tag
tests attain that scale. For blocks of \(\lfloor\sqrt n\rfloor\)
copies the probabilities of seeing no repeats tend to \(e^{-1/2}\)
and \(e^{-1}\), respectively.

## Integer scale illustration and checks

Take \(p=337223773,\ n=2^{p-1}-2\). This synthetic address count
drops the last negative representative in the lower half of the
\(2^p-1\) grid to give equal sign counts. With \(B=2^{p-3}\) we
have \(n=4B-2>3B,\ \min(a,b)=2B-2\ge3B/2\).
The query prefactor exceeds \(1/36\). The [integer checks](matching.py)
give these strict lower bounds for success \(2/3\) in the models above.

| Task | Resource | Count exceeds |
| --- | --- | ---: |
| Target sign | Coherent label queries | \(2^{168611880}\) |
| Target sign | Pure joint copies | \(2^{337223766}\) |
| Target sign | Copies with measured labels | \(2^{337223768}\) |
| Random matching detection | Copies with labels discarded | \(2^{337223768}\) |
| Random matching detection | Copies with measured labels | \(2^{168611884}\) |

The [exact replay](matching.json) enumerated 663 oracles with fixed
target label and 1,118 sign-changing swaps at sizes 4, 6 and 8.
It built the averaged address matrices for one through three copies
and checked their scaled squared distances against independent counts
of shared edges. At sizes 4 and 6 it also enumerated assignments of
the measured tags to verify the coupling and exact repeat probabilities.

    rtk proxy nice -n 19 python3 -B matching.py
