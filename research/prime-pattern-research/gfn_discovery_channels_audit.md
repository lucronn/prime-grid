# How much the survival event changes separate messages

## Fixed rows and independent columns · December 21, 2026

Condition on the public history in the [neighbor model](gfn_discovery_neighbors.md#observation-law-and-matched-control).
For each column k the odd-seed coordinates are independent uniform
in \(\mathbb Z/k\), and columns are independent. Fix r rows before
reading any messages. A row active at k requires avoiding one
congruence \(v_i\cdot X=c_{ik}\). Let H be the intersection of
these requirements. Independent terminal coins may also have to
pass. Require positive survival probability. Use finite cutoffs
as in the model.

Each seed j sends one message \(M_j\) with at most \(2^b\)
possible values based on its own entire sequence and public data.
Condition on all encoding coins independent of the hidden table.
Removing the coins later can only decrease relative entropy.
The messages under the unconditioned law P are then independent.
Write Q for the law given H.

For support \(S_i=\{j:v_{ij}>0\}\), require \(|S_i|\ge2\).
In the [shift-four grid](gfn_shift_four.md#inventory-and-the-shared-calculation)
each axis has odd part greater than one, and a product supported
on one odd prime would have been removed as a perfect power.
All odd components are at least five and \(D<5^{16}\), so
\(w_i=\sum_j v_{ij}\le15\).
Define
\[
a_{ij}=\begin{cases}\min_{\ell\in S_i\setminus\{j\}}v_{i\ell},
   &j\in S_i,\\0,&j\notin S_i,\end{cases}
\quad A_j=\sum_i a_{ij},\quad B=\sum_i\max_j v_{ij}.
\]
Take \(k\ge K>B\). In the physical model \(B\le15r\).
By bounding the minimum by the mean on the other coordinates,
\(\sum_j a_{ij}\le\sum_{j\in S_i}(w_i-v_{ij})/(|S_i|-1)=w_i\).
Thus \(\sum_j A_j\le15r\) regardless of the number of seeds.

### One column

Fix a pivot j. Write X for its value at k and Y for the other
coordinates there, with original laws \(\mu,\nu\). For each x,
let \(C_x\) be the set of y surviving all active rows when \(X=x\).
Holding other entries fixed, solving for a nonpivot variable of
coefficient a excludes at most \(\gcd(a,k)\le a\) positions.
Thus \(s_x=\nu(C_x)\ge1-B/k\). A point of \(C_x\setminus C_z\)
must violate a row involving j when the pivot changes to z.
Its measure is at most \(A_j/k\). No division by a nonunit is needed.

Under Q the channel has rows \(W_x=\nu(\cdot\mid C_x)\).
Their total variation distance is
\[
 1-\frac{\nu(C_x\cap C_z)}{\max(s_x,s_z)}
 \le \alpha_{jk}=\frac{A_j}{k-B}.
\]
For the pivot marginal \(dQ_X/d\mu=s_X/E_\mu s_X\), the
oscillation of s is at most \(A_j/k\). The variance of a variable
in an interval of length h is at most \(h^2/4\), by comparison to
its midpoint. Therefore
\[
D(Q_X\Vert\mu)\le\chi^2(Q_X\Vert\mu)
 =\mathrm{Var}_\mu(s_X)/(E_\mu s_X)^2\le\alpha_{jk}^2/4.
\]

### Relative entropy and joint messages

For laws p and q put \(E_t(p,q)=\sum_x(p_x-tq_x)_+\).
For \(t\ge1\), write \(p-tq=aP_+-cP_-\) for the normalized
positive and negative parts. Here \(c\ge a=E_t(p,q)\).
After applying W the positive mass is at most
\(a\,\mathrm{TV}(P_+W,P_-W)\le a\alpha_{jk}\)
by convexity. The zero-mass case is immediate. Integrating
this inequality in both directions proves KL contraction because
\[
 D(p\Vert q)=\int_1^\infty
 \left(\frac{E_t(p,q)}{t}+\frac{E_t(q,p)}{t^2}\right)dt .
\]
Indeed the scalar integral for the likelihood ratio u is
\(u\log u-u+1\).

Conditioning on H preserves independence between columns.
Write \(X_{<k},Y_{<k}\) for preceding pivot and nonpivot values.
Conditional KL contraction followed by data processing gives
\[
\begin{aligned}
 I_Q(M_j;Y_k\mid Y_{<k})
 &\le\alpha_{jk} I_Q(M_j;X_k\mid Y_{<k})\\
 &=\alpha_{jk} I_Q(M_j,Y_{<k};X_k)\\
 &\le\alpha_{jk} I_Q(M_j,X_{<k};X_k)\\
 &=\alpha_{jk} I_Q(M_j;X_k\mid X_{<k}).
\end{aligned}
\]
The first line uses conditional independence of \(Y_k\) from
the message and history given \(X_k\). The second inequality
uses that \(Y_{<k}\) can be sampled from \(X_{<k}\) independently
of the remaining pivot inputs and message once the pivot history
is fixed. Sum over k and use \(H_Q(M_j)\le b\log2\).
Summing prior drift uses the product law of the pivot sequence.
With M the whole message vector, the chain rule now gives
\[
\begin{aligned}
D(Q_M\Vert P_M)
 &=\sum_j \big[I_Q(M_j;M_{<j})+D(Q_{M_j}\Vert P_{M_j})\big]\\
 &\le \frac{b\log2}{K-B}\sum_j A_j
       +\frac14\sum_j A_j^2\sum_k (k-B)^{-2}.
\end{aligned}
\]
Other messages are functions of the nonpivot sequence. For the
physical table replace \(\sum_j A_j^2\) by \((15r)^2\)
and \(\sum_k(k-B)^{-2}\) by
\((1-B/K)^{-2}\sum_k k^{-2}\). This is a fixed-row statement.
Using it for a selected slate requires a separate argument.

### Exact checks and counterexamples

The [checker](gfn_discovery_channels_audit.py) uses two columns
with moduli 8 and 10. Three geometries cover one-sided constraints
at a cut, a triangle, a repeated row and a nonprimitive pair.
The survivor counts were 392/810, 342/728 and 336/720. For every
pivot it checked all pairs of channel rows and both prior drifts.
The first pivot of \(x+2y=0,\ y+z=1\) at k=8 had marginal
\(\chi^2=1/49\), so discarding drift would need justification.

Each of three seeds reports any Boolean function of its two
parities. The checker compares every pivot message with the
**full** nonpivot inputs, then enumerates all \(16^3\) joint
encodings per geometry, using output-complement symmetry.
The maximum joint chi-squares were \(26357/583443,\ 1327/29241\)
and \(59/441\). All 12,288 comparisons passed with exact rationals,
using \(D\le\chi^2\) and \(\log 2>2/3\).

These counterexamples use general finite column sets.

* For \(k=1024,\ldots,2046\) impose one row excluding
  \(x+y=0\bmod k\). A joint one-bit encoder can report H itself.
  Its prior success probability telescopes to \(1023/2046=1/2\)
  and the conditioned bit is constant. Allowing a row excluding
  \(x=0\) permits the same disclosure with one local encoder.
  Either gives \(D=\log2\), exceeding even the loose
  \(15/(1024-15)+1023(15/(1024-15))^2/4<1/2\).
* For \(k=2t,\ 512\le t\le1022\), give each seed a separate
  fair parity reused across all its columns. Draw all values
  independently inside their parity classes. Each column has
  the required independent uniform coordinates. For the same
  two-seed row survival is certain under opposite parities
  and \(\prod_t(1-1/t)=1/2\) under equal parities. The two local
  parity messages thus move the equality probability from
  \(1/2\) to \(1/3\). Pinsker gives \(D\ge1/18\), exceeding the
  same loose ceiling with 511 columns. Cross-column independence
  matters.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B -u gfn_discovery_channels_audit.py
~~~

Two passes on one offline M4 thread took .10 CPU seconds,
.14 elapsed and 18,153,472 bytes peak RSS. The final pass
multiplied out both survival products. The finite controls concern the
observation law. Physical prime yield remains unmeasured.
