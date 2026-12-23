# A randomly rounded readout for a pooled Proth power

Suppose a stream supplies an arbitrary binary integer of the same
length as the expanded power below. Even the question “does any label
divide it?” requires over **77.386 TB** of one-pass state at worst-case
error \(1/3\). At error \(2^{-40}\) the lower bound is **232.274 TB**.
A construction recovering all 11,187,444 flags fits in **232.276 TB**.

If the input stream instead supplies the power already reduced modulo
the whole product, the same construction needs just **97 bits per
counter**, or 136 MB of counters and under 1.473 GB including seeds,
scratch and eligibility mask. The reduced residue still needs to be
generated. On the small controls direct divisibility took 0.615 ms
against 176 ms for the wider rounded readout. This gives a space
tradeoff for the last step. Computing the actual power quickly
remains open. [Replay](grid_parallel_readout.py)

## Input and scope

Use the [archived quadratic sieve](proth_cm58wraptorus.md) with
\(M=332192807,\ s_i=3073+6i,\ k_i=29s_i^2,\ n_i=1+k_i2^M\).
Among \(2^{26}\) indices there are \(K=11187444\) survivors. Their
prime factors exceed 947,918,838. Thus their labels are pairwise
coprime, since any common prime divides \(s_i-s_j\) or \(s_i+s_j\)
and these nonzero integers have absolute value below the cutoff.

Write \(H=\prod_i n_i,\ B=\lceil\log_2 H\rceil<2^{52}-1\).
Choose \(H\le a<2H\) satisfying \(a=3^{k_i}\bmod n_i\) for every i.
The [pooled test](proth_cm58wrappooled.md) becomes
\[
 Z=1+a^{2^{M-1}},\qquad n_i\mid Z\ \Longleftrightarrow\ n_i\text{ prime}.
\]
At a prime \(n_i\equiv17\bmod24\), Euler's criterion gives minus one.
A prime divisor of a label dividing Z would be one modulo \(2^M\)
by the order of a. Its cofactor would also be one modulo \(2^M\).
Since \(n_i<2^{2M}\), the cofactor is one. The length L of Z obeys
\[
 (B-1)2^{M-1}<L\le (B+1)2^{M-1}+1\le2^{M+51}.
\]

The lower bound concerns readers correct with probability at least
\(1-\epsilon\) on **every** L-bit integer, in either ordinary digit
order. It allows state transitions depending on the position and
free fixed advice. The proof uses off-target inputs, including ones
with partial common divisors. Algorithms using the algebraic input
description, the special zero-or-unit promise, multiple passes,
or streams of already reduced residues have different requirements.
The earlier [least-period bound](grid_run_parity.md) concerns exact
readers on another family.

## A one-pass upper bound

For a bit stream of length at most \(2^{2u}\), put
\(h=2^{u+3},\ w=u+71\). Use \(u=166096429\) for the expanded length
and \(u=26\) for the reduced length. Draw 16 independent common
integers uniformly below \(2^{M+180}\). For label i choose the first
one coprime to \(n_i\), denoted \(A_i\). Charge failure if none works.

For each one bit at position j add to counter i, modulo \(2^w\), a
random unbiased rounding of
\[
                 2^w\{A_i2^j/n_i\}.
\]
Round to the next integer with probability equal to the fractional
part, independently at each addition. The fractional part is available
by integer division after reducing modulo \(n_i\). At the end flag i
if the distance of the counter to zero on the cycle is at most h.

* Conditional on the seeds, each rounding error has mean zero and
  lies in an interval of width one. Hoeffding bounds the probability
  of net absolute error above h by \(2e^{-128}<2^{-180}\). A true
  divisor then always passes except for the charged errors.
* A label has at most \(\lfloor(M+63)/29\rfloor\) distinct prime
  factors, all above \(2^{29}\). The nonunit fraction is at most
  this count divided by \(2^{29}\). A common seed's distribution
  modulo the label has relative error at most \(2^{-117}\), since
  \(n_i<2^{M+63}\). The probability that all 16 fail is therefore
  below \(32^{-16}=2^{-80}\). Conditional on success the first
  unit has density at most \((1+2^{-117})/(1-2^{-117})\) times the
  uniform unit density.
* For a nondivisor of input x let \(d=n_i/\gcd(n_i,x)>1\). A uniform
  unit gives \(\{A_i x/n_i\}\) uniform on reduced fractions of
  denominator d, by reduction of units. A false flag within the
  rounding allowance needs distance at most \(2h/2^w\) to an integer.
  At most \(4hd/2^w\) numerators qualify, since zero is excluded.
  Multiplying \(4h/2^w=2^{-66}\) by \(d/\varphi(d)<32/31\) and
  the seed density correction gives a probability below \(2^{-65}\).

A union bound over \(K<2^{24}\) counters gives error below \(2^{-40}\).
One may process the labels serially for each digit, recomputing the
seed choice and the modular coefficient from j. The budget reserves
16 seed words and 16 scratch words each of \(M+180\) bits, plus the
packed \(2^{26}\)-bit mask. Ordinary shift-and-add modular products,
Euclidean gcd, an index and rejection sampling of a uniform residue
fit in that scratch space. This construction prioritizes storage.
It can perform a modular power per label and input bit.

## Why high precision accumulates in the expanded stream

Put \(T=2^{M-2}\). Reserve \(T+1\) disjoint B-bit blocks after
allowing for a fixed leading bit. They fit by the length inequality.
A block at positional offset j can contribute any residue modulo H
by encoding its product with \(2^{-j}\bmod H\). By CRT each block
can supply an independent uniform vector of increments
\(U_j\in\prod_i\mathbb Z/n_i\). Index these blocks in read order.

Let R include all algorithm randomness. Let \(D_j\) be its state after
j uniform blocks and \(V_j=(R,D_j)\). Let \(S_{ij}\) be the running
sum in coordinate i, including the fixed contribution of the
leading bit. For a value of \(V_j\) write P for the conditional law
of \(S_{ij}\).

**Required separation.** For every nonzero shift t in coordinate i
and any cut \(0\le j<T\), complete the next block with coordinate
\(-S_{ij}\) in one experiment and \(t-S_{ij}\) in the other.
Use independent uniform residues in the other coordinates and zero
all remaining variable bits. The first experiment always contains a
divisor. The second has one with probability at most \(K2^{-M}\).
Since the remaining stream is determined by that block, the state
and the fixed bits, distinguishing the answers requires
\[
 \mathbb E_{V_j}\operatorname{TV}(P,P+t)
 \ge 1-2\epsilon-K2^{-M}.
\]
Indeed, given \(V_j\), the two block laws differ precisely by that
translate of the reflected posterior. The input distributions are
independent of R.

**An almost lossless transition.** With the first T blocks uniform,
let Q be the law of \(S_{i,j+1}\) given \(V_{j+1}\). Its law given
\(V_j,U_{j+1}\) is \(P+U_{i,j+1}\). With binary entropy units,
\[
 \mathbb E D_{\rm KL}(P+U_{i,j+1}\Vert Q)
 =H(S_{i,j+1}\mid V_{j+1})-H(S_{ij}\mid V_j).
\]
This is conditional mutual information since \(V_{j+1}\) is determined
by \(V_j,U_{j+1}\). Summing over j and i costs at most B. By Pinsker
there exists a single cut where the sum over i of expected squared
TV distances is at most \(B/T\). Put
\(s=(M-1)/2-52=166096351,\ \delta=2^{-s}\).
At that cut the probabilities \(\sigma_i\) that the distance exceeds
\(\delta\) satisfy
\[
                      \sum_i\sigma_i\le B/(T\delta^2)<2^{-51}.
\]

**Approximate periods.** For a fixed previous state and coordinate
let \(C_i=\{t:\operatorname{TV}(P,P+t)\le2\delta\}\).
For a fixed next state all increments with distance at most
\(\delta\) to Q lie in one translate of \(C_i\), by the triangle
inequality. Put \(\eta=1/4096\). If \(|C_i|\le6n_i\delta/\eta\),
then \(\log_2(n_i/|C_i|)\ge s-15\). Otherwise let \(D=\langle C_i\rangle\).
Every element of D is a sum of fewer than \(3|D|/|C_i|\) members of
\(C_i\). On a shortest path from zero, translates of the symmetric
set \(C_i\) at every third vertex are disjoint, which proves the bound.
Thus all shifts in D have TV distance at most \(\eta\).

In the small-set case define D to be trivial. For any prime \(p\mid n_i\),
the event \(p\mid |D|\) puts \(n_i/p\) in D. Required separation for
this fixed shift bounds that event's probability by
\(\rho=(2\epsilon+2^{-100})/(1-\eta)\). Consequently
\(\mathbb E\log_2|D|\le\rho\log_2 n_i\), weighting each such event
by the full prime-power contribution in \(n_i\). In both cases
\[
 \log_2(n_i/|C_i|)\ge(s-15)(1-\log_2|D|/\log_2 n_i).
\]
This step allows composite labels with repeated factors.

**Information retained.** Given both states and R, encode a flag for
the distance test above and then the increment. Its conditional entropy
is at most \(1+\mathbb E\log_2|C_i|+\sigma_i\log_2 n_i\).
The fresh increment vector is uniform and independent of \(V_j\).
Subtracting these conditional entropy bounds from \(\log_2 H\) gives
the following lower bound on the required number b of state bits.
\[
 b\ge I(U_{j+1};D_{j+1}\mid V_j)
 \ge K((s-15)(1-\rho)-1)-1.
\]
Here the total \(\sigma_i\) penalty costs less than one bit. For
errors \(1/3,\ 1/100,\ 2^{-40}\) the resulting lower bounds rounded
down in decimal bytes are respectively 77,386,911,727,108,
227,627,562,729,964 and 232,274,180,801,794.

## Controls

The replay checks the survivor-mask digest and population, the
diameter argument on all 2,046 symmetric step sets containing zero
on odd cycles of size 3 through 21, and 45 direct conditional entropy
identities. A scaled \(M=13,\ s=1,7,13\) control had one prime.
The same flags came from the 273,424-bit expanded power and its
64-bit residue. The small programs process bytes as individual
terms and use exact uniform units. For \(M=31\), 16 labels and 100
inputs including the actual reduced power gave 1,600 decisions.
At \(w=u+7\) there were 165 false flags. At \(w=u+20\) all 196
true flags were recovered with zero extras. The replay used
0.558 CPU seconds on a single low-priority thread.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_readout.py
~~~
