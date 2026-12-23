# Can quantum search meet the one-year target?

With our [screened Riesel block](proof.md), **1,127 ideal quantum
primality queries** suffice for a modeled 50% discovery chance. This
is also the minimum in the unstructured, fixed-budget model below.
One year allows **7.77 hours per query** including overhead.
A direct reversible Lucas implementation needs 332,192,839 logical
qubits for just one dense residue and over 748 billion modular updates
for the search. IBM's published 2029 Starling target is 200 logical
qubits and 100 million gates per circuit.
[IBM plan](https://www.ibm.com/quantum/blog/large-scale-ftqc)

## Testing an actual oracle in a classical simulation

For the small experiments use \(k_j=5+6j,\ n_j=2^m k_j-1\).
The oracle marks the zero of \(C_{k_j}(C_{2^{m-2}}(4))\bmod n_j\)
using the [deterministic Lucas criterion](../folded-square/batch.md).
Starting with an equal superposition of indices, XOR each modular
result into a fresh register. First do the doublings and then a ladder
for the bits of \(k_j\). Flip the phase if the final value is zero.
Undo the ladder and every doubling with the same reversible XORs.
Apply Hadamards on the index, reflect about the zero state and apply
Hadamards again. This implements reflection about the equal superposition.

The [simulator](quantum.py) uses exact rational amplitudes in units
of the starting amplitude, with one scratch trajectory per index.
It checks that scratch returns to the initial values in every branch
and every iteration. The arithmetic steps are reversible functions
at the register level. Physical gate decomposition and noise are
outside this simulation. The simulator processes every index on the
CPU. It uses trial division only after all four rounds.

At \(m=8\), among eight inputs only \(5\cdot256-1=1279\) is prime.
Its measurement probability changed from \(1/8\) to \(25/32\) to
\(121/128\) after two iterations, then down to \(169/512\) after three.
All six experiments, ranging from 8 to 128 inputs, matched the
predicted probabilities in every round. The [record](quantum.json)
also includes the phase and resource checks.
[Grover circuit description](https://quantum.cloud.ibm.com/docs/en/tutorials/grovers-algorithm)

## A tight query count for this probability model

Take \(N=12082520\) [survivors](sieve.json), \(m=332192808\).
Assume independently marked positions with a common probability
\(p=e^\gamma 27/b\), \(m+30\le b\le m+31\). This is the existing
rough-number heuristic. It gives about 82.61% probability that at
least one prime is present. Conditional on \(h\) hits, the hit set
is uniform among all subsets of that size. An algorithm may return
one index after at most \(J\) queries. Allow free state preparation,
arbitrary intervening quantum operations independent of the marks,
error-free logical gates and a free final check of the returned index.
No postselection is granted. The bound concerns access through a
primality bit or phase. Additional mathematical information about the
individual marks can change it.

Put \(\theta_h=\arcsin\sqrt{h/N}\). Standard Grover search achieves
\(\sin^2((2J+1)\theta_h)\) conditional success, even though it has
to choose \(J\) before learning \(h\). The reflection rotates the
initial vector in the plane spanned by the uniform good and bad
vectors by \(2\theta_h\) each round.
[Search probabilities](https://arxiv.org/abs/quant-ph/9605034)
· [Quantum search optimality](https://arxiv.org/abs/quant-ph/9711070)

For this application a short upper bound handles arbitrary \(h\).
Keep the hidden set in an extra inaccessible register in uniform
superposition over sets of size \(h\). Joint success probabilities
now average over those sets. Let \(U\) be the subspace with this
register still uniform and unentangled. The initial state is in \(U\).
Operations independent of the set preserve the angle to \(U\), using
pure states with deferred measurements. The angle between states is
the arccosine of the absolute inner product.

On any unit vector of \(U\), the overlap with its image under a
phase query is \(1-2h/N\) since each index is marked in exactly
the fraction \(h/N\) of sets. For a bit query the answer qubit has
a phase-sensitive minus component and an invariant plus component,
so the overlap is at least this large. The angle moved from such a
vector is at most \(2\theta_h\), trivially so for \(h/N\ge1/2\).
Applying the query to a closest vector of \(U\) and using the triangle
inequality shows that each query increases the angle to \(U\) by at
most \(2\theta_h\). A state of \(U\) succeeds with probability at
most \(h/N\). Hence the angle from \(U\) to the success subspace
is at least \(\pi/2-\theta_h\). Conditional success is bounded by
\[
 \sin^2\big(\min(\pi/2,(2J+1)\theta_h)\big).
\]
This bound also permits algorithms which control whether to query
in a given round.

Average over \(h\sim{\rm Binomial}(N,p)\). Arb interval arithmetic
sums \(h=0\) through 26. The omitted probability is below
\(4\cdot10^{-22}\) by bounding the ratios after term 27 by
\(Np/(28(1-p))\). Even the upper bound at 1,126 queries is below
**49.976260%**. Grover at 1,127 queries achieves at least **50.023091%**.
A classical search reaches 50% at 4,788,179 distinct positions under
the same model. This is a factor of about 4,249 in the number of
queries or guesses. Converting that factor to time requires real
oracle costs. The separate Mersenne baseline uses a different
candidate distribution.

## Why the arithmetic matters

The direct compute, phase, uncompute schedule spends at least
\[
 2(332192808-2)\cdot1127=748762584724
\]
Lucas doublings, before the odd multipliers. This allows **42.1
microseconds per update** at 365 days. A single full binary residue
needs 332,192,839 logical qubits. Keeping the whole trajectory in the
simulated manner would need over \(10^{17}\) qubits. Checkpointing
can trade storage for recomputation.

One standalone exact update \(x\mapsto x^2-2\bmod n\) on arbitrary
valid residues has a further constraint. Output bit \(m-1\) is one
at zero since \(n-2=k2^m-3\). Changing input bit \(i\) alone makes
it zero for \(1\le i<m/2\), by direct size. For
\(m/2+16\le i\le m-1\), the quotient
\(z=\lfloor(2^{2i}-2)/n\rfloor\) satisfies \(2\le z<2^{m-1}\)
using \(2^{m+30}<n<2^{m+31}\). The low \(m\) remainder bits
therefore encode \(z-2\), again with bit \(m-1\) zero.
Thus at least \(m-17>2^{28}\) input bits influence one output.
With one- and two-qubit gates the backward cone of one output
can at most double per layer, requiring 29 layers and at least
\(m-18\) two-qubit gates to connect the inputs. For serial complete
update circuits this totals at least 21,714,114,956,996 layers
and \(2.48\cdot10^{20}\) two-qubit gates. This analysis assumes
separate full-domain updates. It leaves open fused or specialized
algorithms.

Sending the ordinary intermediate values to a classical processor
also loses the index interference. Let
\(X=(2+\sqrt3)^{2^{28}}+(2-\sqrt3)^{2^{28}}\).
Then \(2^{3\cdot2^{27}}<X<2^{2^{29}+1}\) since
\(\sqrt8<2+\sqrt3<4\). This exceeds every candidate but is below
the product of any two. The screened survivors are pairwise coprime.
If two residues after just 28 doublings were equal to \(a\), their
product would divide \(X-a\), a positive smaller number. Hence all
12,082,520 residues are distinct. Measuring this register or leaving
an orthogonal copy in the environment reveals the index. Starting
from uniform amplitudes, the reduced index state then equals \(I/N\),
unchanged by a phase flip and diffusion confined to that index.
A coherent reversible data lookup would have different behavior,
with the cost of computing or loading its contents.

## Can quantum order finding skip the power?

For \(\alpha=2+\sqrt3\) let \(r\) be its order in the quadratic
ring modulo an input. On primes \(v_2(r)=m\) by the Lucas criterion.
On the noncube composite survivors \(v_2(r)<94912240\) by the
[divisor exclusion](proof.md#a-shorter-certificate-for-the-survivors).
At each prime \(q\), the order divides \(q\pm1\). Lifting to a power
of \(q\) adds only a power of the odd prime \(q\), since the kernel
of reduction consists of elements congruent to 1 modulo \(q\).
The global order is the least common multiple.

There is a short Fourier test once a large power is available.
Set \(z=\alpha^{k2^{m-1}}\) so that \(z=-1\) on primes and \(z\)
has odd order \(w\) on composites. Prepare
\(L^{-1/2}\sum_{t=0}^{L-1}|t\rangle|z^t\rangle\) with \(L\) an
integer power of two greater than one. Measure the first register in the Fourier basis.
The probability at frequency \(L/2\) is
\[
 \frac1{L^2}\sum_{a=0}^{w-1}
 \left|\sum_{\substack{0\le t<L\\t\equiv a\bmod w}}(-1)^t\right|^2.
\]
It equals \(1/2\) for \(w=2\). For odd \(w\) the signs alternate
inside each nonempty group, giving at most \(1/L\). All 288 small
checks agreed. Producing \(z\) already requires the long chain in
this construction, and comparing it directly with \(-1\) gives an
exact test.

Alternatively, use the product \(P\) of all sieved inputs. The order
\(R\) of \(\alpha\bmod P\) has \(v_2(R)=m\) exactly when the block
has a prime. In this case \(\alpha^{R/2}\) equals \(-1\) on the prime
inputs and \(+1\) on every composite factor. Thus the gcd of \(P\)
with \(C_{R/2}(4)+2\) recovers the whole prime product. The verification
used 18 independent small blocks including three empty ones. A direct
order calculation on \(P\) needs over **four quadrillion logical
qubits** just for one full binary residue. Preparing a uniform index
and applying separate controlled order calculations instead yields a
mixture of the local phase distributions when the index is ignored.
The rare good indices retain their original probability.

Run the exact small simulation, interval estimates and order checks in this directory.

    rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B quantum.py
