# Noise limits for twenty adaptive parity answers

Use the [independent winner model](proth_diffusion_fareyadaptive.md)
with \(N=15\,875\,415\), \(p=1.78825/N\). Suppose each parity answer
is independently flipped with probability \(0\le e\le1/2\) before
it is used by the decoder. Twenty adaptive answers followed by at
most \(K\) guesses have success probability strictly below 50% at
the following noise levels and above.

| \(K\) | Noiseless success upper bound | Sufficient flip probability to rule out 50% | Using coverage alone |
|---:|---:|---:|---:|
| 7 | 0.510982428457 | 0.001120377052649 | 0.006017731239533 |
| 12 | 0.670539250074 | 0.015418161279319 | 0.021493640884809 |

These are necessary accuracy conditions for independent bit flips.
The actual success threshold could require still more accurate
answers. For repeated independent flips of rates \(e_j\) on the
same answer, use \(e=(1-\prod_j(1-2e_j))/2\) since the signs
multiply. [Numerical certificate](proth_diffusion_fareynoisecap.py)

## A conservation identity for noisy transcripts

Fix the decoder's private coins. Pad the tree to depth \(d\)
and assign each possible transcript its set of at most \(K\)
terminal guesses along the all-failure path. For a fixed vector
\(z\in\mathbf F_2^d\) of flips, write \(P_z\) for the success
probability over hidden flags. An exact decoder can simulate this
tree by inserting the prescribed flips, so \(P_z\le U\) for any
noiseless upper bound \(U\).

For every fixed hidden assignment the map from \(z\) to observed
transcripts is a bijection. Knowing each previous observed answer
fixes the next query, and its exact answer fixes the flip needed
to produce the next observed bit. Summing over noise vectors first
therefore tests every terminal guess set once. Averaging over
the independent Bernoulli flags gives
\[
   \sum_z P_z\ \le\ S=2^d[1-(1-p)^K].
\]
The all-zero vector has probability \((1-e)^d\). Every nonzero
vector has probability at most \(e(1-e)^{d-1}\). Consequently
\[
   P_{\rm hit}\ \le\
   (1-e)^{d-1}\big[(1-2e)U+eS\big].                            \tag{1}
\]
Averaging private randomness preserves this bound. For the
parameters in the table the right side strictly decreases on
\([0,1/2]\). After dividing its derivative by \((1-e)^{d-2}\),
the result is affine and negative at both endpoints since
\(S<(d+1)U\) and \(d\ge2\).

The coverage choice \(U=1-(1-p)^{K2^d}\) charges only for
whether any possible guessed label wins. The next argument
uses the structure of adaptive parity queries. It also covers
the twelve-guess case where \(K2^{20}p>1\).

## A stronger penalty for missing leaf labels

Write \(q=1-p\), \(0<p\le1/2\), \(E(j)=[1+(1-2p)^j]/2\),
\(O(j)=1-E(j)\), \(\phi(j)=E(j)/q^j\), and \(n=K2^d\).
Define the failure profile on integer deficits \(0\le w\le n\)
by
\[
   B_d(w)=q^{n-w}\prod_{j=0}^{d-1}\phi((K2^j-w)_+),
   \qquad (x)_+=\max(x,0).
\]
When \(np\le1\), a tree whose possible guesses use at most
\(n-w\) distinct labels fails with probability at least \(B_d(w)\).
Outside flags may be fixed arbitrarily. When the weaker condition
\(np/2\le1\) holds, the unrestricted failure probability is at least
\[
                 \min_{0\le x\le n/2}B_d(x).                    \tag{2}
\]
Here \(d\ge1\) in (2). For zero deficit, \(B_d(0)\) agrees with
the [balanced construction](proth_diffusion_fareyadaptive.md).
The seven-guess optimum follows as in that construction. The
twelve-guess bound leaves a gap between achievable success
\(0.667953953564\) and the upper bound in the table.

### Induction at the root

At depth zero \(B_0(w)=q^{K-w}\), as claimed. At positive depth
let \(C=n/2\). Work first with the actual deficit \(w\).
If \(w\ge C\), the event that all \(n-w\) available labels are
zero has probability \(q^{n-w}=B_d(w)\), at least \(B_d(C)\).
Now suppose \(w\le C\).

The default root outcome is the one obtained with all possible
leaf labels set to zero. After freezing outside flags, the root
departs from this outcome exactly when the queried labels in
the union have odd parity. Classify labels by the two possible
subtrees and root membership as in the adaptive proof.

| Available guesses | In root query | Count |
|---|---|---:|
| Default side only | No | \(a\) |
| Other side only | Yes | \(b\) |
| Default side only | Yes | \(c\) |
| Other side only | No | \(r\) |
| Both sides | Either | \(v\) |

Put \(x=C-a,\ s=v+c\). Then \(s\le x\),
\(b+r+v\le C\), and \(b+r=C-w+x-s\).
Only the child condition \(Cp\le1\) is needed to apply induction
at depth \(d-1\). Two disjoint events yield the lower bound
\[
   \Pr({\rm failure})\ \ge\
       q^s E(b)B_{d-1}(x)+q^{v+b+r}O(c)
       \ \ge\ q^s E(b)B_{d-1}(x)+q^C O(c).                    \tag{3}
\]

* When \(v,c\) are zero and \(b\) is even, freeze everything
  except the class of size \(a\). Its entries stay independent.
  The default subtree has at most \(a\) usable labels.
* When \(v,b,r\) are zero and \(c\) is odd, the other subtree
  can only guess zeros.

The profile \(B_{d-1}(x)\le1\) follows from the induction claim
applied to a tree using exactly \(C-x\) labels. It also follows
directly by \(\phi(j)\le q^{-j}\) and
\(\sum_{i<d-1}(K2^i-x)_+\le C-x\).

For \(w\ge x\), \(b\le C-w+x-s\).
Since \(E(j+1)\ge qE(j)\) and \(E\) decreases, (3) is at least
\(q^x E(C-w)B_{d-1}(x)\).
For \(w<x\), \(b\le C-s+c\), and
\[
 E(C-s+c)=E(C-s)-(1-2p)^{C-s}O(c).
\]
The second term of (3) covers this subtraction because
\(q^C\ge q^s B_{d-1}(x)(1-2p)^{C-s}\).
Using \(s\le x\) and the same inequality on consecutive even
probabilities, (3) is at least \(q^x E(C-x)B_{d-1}(x)\).
Thus in both cases
\[
   \Pr({\rm failure})\ \ge\
      q^x B_{d-1}(x)\,E(C-\max(w,x)).                           \tag{4}
\]

The function \(q^x B_{d-1}(x)\) is nonincreasing because
\(\phi(j)\) is nondecreasing. Hence if \(x\le w\), replace \(x\)
by \(w\) in (4), giving \(B_d(w)\). Otherwise (4) gives
\(B_d(x)\). This proves (2) once the induction for the sparse
regime is completed.

### Monotonicity and the minimizing deficit

Let \(t=p/q,\ h=-\log q\). The incremental logarithm
\[
  \delta(j)=\log\frac{\phi(j+1)}{\phi(j)}
           =\log\!\left(1+t\,\frac{O(j)}{E(j)}\right)
\]
is nonnegative and nondecreasing. It satisfies
\(\delta(j)\le jt^2\) because \(O(j)\le jpE(j-1)\)
by marking a winner in an odd set, and \(E(j)\ge qE(j-1)\)
for \(j\ge1\). Also \(\delta(0)=0\). Consequently
\[
 \log B_d(w+1)-\log B_d(w)
   =h-\!\sum_{j:K2^j>w}\delta(K2^j-w-1)
   \ \ge\ h-(n-K-d)t^2 .
\]
This is positive when \(np\le1\) and \(d\ge1\), since
\((n-K-d)t^2\le(1/p-2)t^2<p\le h\).
The depth-zero profile increases directly. This proves the
sparse induction and extends it from the actual deficit to any
lower bound on that deficit. For the general last level,
the successive log increments are nondecreasing, so binary
search over integer deficits suffices for (2).

## Certificate and checks

At depth 20 the replay brackets each 50% crossing of (1)
between consecutive multiples of \(10^{-15}\). The table reports
the upper endpoint of each bracket. The minimizing deficits are
0 for seven guesses and 537,940 for twelve. The latter gives
\(U\) between 0.6705392500731468878 and 0.6705392500731468880.
All comparisons use 192-bit Arb interval arithmetic.

For four hidden flags and two adaptive queries, the independent
control optimized the second query separately for each first answer.
All 15 equality patterns of four single-guess leaves were tested
under \(p=1/4,1/2\) and \(e=0,1/8,1/2\). The 90 exact integer
optimizations passed (1), with a separate check of each sparse
noiseless deficit and of the completely random channel. The
one-thread nice-19 M4 replay used 0.0588 internal CPU seconds,
0.23 elapsed and 27,836,416 peak resident bytes. GPU and Colab
use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_fareynoisecap.py
~~~
