# The quarter-power permutation and the twelfth root

On each [screened balanced label](grid_parallel_sqlines.md), one
permutation uses a power of five taking **83,048,202 or 83,048,203
modular squarings**. The explicit twelfth root preserves all its
nonzero cycles at a prime and none at a composite. Four orbit counts
modulo \(5^{28}\) encode the exact prime mask of 64 labels.

Computing those counts is the unresolved step. Direct traversal worked
on 746,497 and 3,779,137. Factoring smaller labels let me test the
64-bit readout. Scalar powering to exhibit a preserved cycle returns
to the full exponent. A separate four-trace calculation with ordinary
fixed points recovered all three primes in a 25-label group using
four 161-bit residues.

[Replay](grid_parallel_sqrootbridge.py) · [Primitive root and endpoint](grid_parallel_sqgenerate.md)

## Excluding all proper splits at order \(6U\)

Consider \(N=1+36U^4\), \(U=2^v3^r\), \(r,v\ge1\), \(r+v\) odd,
\(\gcd(2r+1,2v+1)=1\). These conditions hold on the surviving grid.
In particular \(N-1\) is not a cube. Let D be a positive integer
supported on two and three, with
\[
                 H=D^4/(N-1),\qquad 36\mid H,\quad H\mid D^2.
\]
Then **no proper divisor greater than one is 1 modulo D**.
The individual choice \(D=6U\) gives \(H=36\).

Suppose a split exists. Since \(D^2\mid N-1\), it has the form
\[
 N=(1+DX)(1+DY),\qquad X+Y=tD,\qquad XY+t=D^2/H
\]
with positive integers X, Y, t. Thus \(0<X<tD\) and
\[
                    X^2-tDX+D^2/H=t.                         \tag{1}
\]
Use the two integral reflections from the [mixed descent](mixed_suffix.md)
\[
                   X\gets tD-X,\qquad D\gets HtX-D
\]
with H and t held fixed. Neither takes a positive solution negative.
If \(X>tD\), then \(X(X-tD)>t\). If \(D>HtX\), then
\((D/H)(D-HtX)>t\). Each contradicts (1). At least one reflection
strictly decreases a coordinate. Otherwise \(2X\le tD\) and
\(2D\le HtX\) would make the left side nonpositive. Descend to an
axis and reverse the path. The reflections now alternate and strictly
increase their respective coordinates.

* From \(X=0,\ D=D_0>0\), both coordinates stay multiples of \(D_0\)
  and \(D/D_0=\pm1\bmod H\). At the target, D has only the primes
  two and three, both dividing H, so \(D=D_0\). The one possible
  move gives \(X=tD_0\), outside the required interior.
* From \(D=0,\ X=X_0>0\), \(t=X_0^2\). The first positive D is
  \(D_1=HX_0^3\). Eliminating X in each successive pair of
  reflections gives
  \[
   D_j=D_1 u_j,\quad u_0=0,\quad u_1=1,\quad
   u_{j+1}=c u_j-u_{j-1},\qquad c=Ht^2-2.
  \]
  Let \(w_j\) follow the same recurrence from \(2,c\).
  Modulo 36, \(u_j=(-1)^{j-1}j,\ w_j=2(-1)^j\). The standard
  identities \(u_{2j}=u_j w_j\) and
  \(u_{3j}=u_j(w_j^2-1)\) follow from the two roots of
  \(z^2-cz+1\). In particular \(v_2(w_j)=1\) and
  \(v_3(w_j^2-1)=1\). Applying these identities repeatedly gives
  \(v_2(u_j)=v_2(j),\ v_3(u_j)=v_3(j)\). For \(j>1\) we have
  \(u_j>j\) because \(c\ge34\). Such a term cannot divide the
  target D. At \(j=1\), \(N-1=(HX_0^4)^3\), excluded by hypothesis.

The replay checked 1,085 small parameter choices by complete
factorization, including 122 cube exceptions. All 28 labels with
a forbidden divisor lay among the exceptions. For example,
\(U=48,\ D=288\) gives \(N=1+576^3\) with divisor \(577=1+2D\).

## Recognizing primality from the action of one known root

Let \(I=6U^2\) and use \(\epsilon=+1\) at \(U=3\bmod5\),
\(-1\) at \(U=2\bmod5\). The Gaussian and Eisenstein roots
give the [explicit endpoint](grid_parallel_sqgenerate.md)
\[
      2L=\epsilon\,3U(I-1)-I\bmod N .
\]
It has exact order twelve at every prime factor of N.
Put \(K=(N-1)/D,\ q=5^{D/12}\bmod N\). The hypotheses imply
\(12\mid D\). On **all nonzero residues** define commuting
permutations \(Q(x)=qx,\ J(x)=Lx\bmod N\).

At a prime, five is a primitive root and \(Q^K=J\).
Thus Q has \(D/12\) cycles each of length \(12K\), and J preserves
each cycle. Conversely, if one Q-cycle is preserved, take a nonzero x
in it, so \(Lx=q^j x\bmod N\) for some j. Choose any prime
\(p\mid N/\gcd(N,x)\). Then \(q^j=L\bmod p\), forcing the order of q
modulo p to be a multiple of twelve. Raising five to \(D/12\)
removed \(v_2(D)-2\) factors of two and \(v_3(D)-1\) factors of
three from its order there. Thus \(D\mid p-1\). The split exclusion
forces \(p=N\). The argument includes x divisible by every prime
factor of N.

The use of J puts both order requirements at **one** prime. A cycle
length alone can combine its two-part and three-part from different
prime divisors.

### Sharing the setup

For a group of labels use \(v_*=\max v,\ r_*=\max r\) and
\(D=6\cdot2^{v_*}3^{r_*}\). Each H is
\(36\cdot2^{4(v_*-v)}3^{4(r_*-r)}\). The descent applies whenever
\(v_*\le2\min v,\ r_*\le2\min r\).
This covers every 64-position interval in
\(64\le r\le52397582-64\). Across 63 increments v decreases by
at most 101, and v at the right boundary is at least 101. The
individual choice also works at the grid edges.

On the balanced grid \(2^{83048203}\le U<2^{83048205}\).
Individual setup uses the exponent \(U/2\). A shared setup over
such an interval has
\(\log_2(D/12)<83048204+63\log_2 3<83048304\).
A joint power on a product modulus still carries the size of that
modulus. The counts are for the explicit binary exponent, with
multiplication by five implemented using shifts and addition.

## Four small traces determine every position

Let \(C_j\) be the number of joint orbits under \(Q,J^j\), for
\(j=1,2,3,6\). Equivalently this is the dimension of the common
invariant functions, one independent value per joint orbit.
On the set of Q-cycles, J acts in cycles of lengths \(s\mid12\).
Each such cycle contributes \(\gcd(s,j)\) to \(C_j\). Since
\[
 6-3\gcd(s,2)-2\gcd(s,3)+\gcd(s,6)
   =(2-\gcd(s,2))(3-\gcd(s,3)),
\]
the result is two for \(s=1\), zero otherwise. Consequently
\[
              6C_1-3C_2-2C_3+C_6
                 =(D/6)\,[N\text{ prime}].                     \tag{2}
\]

For up to 64 labels indexed by i starting at zero, take \(M=5^{28}\)
and \(w_i=2^i(D_i/6)^{-1}\bmod M\). Allow distinct thresholds.
The four values \(T_j=\sum_i w_i C_{i,j}\bmod M\) are traces of
the diagonal weights on the direct sums of invariant functions.
The orbit-indicator bases work over \(\mathbf Z/M\) as well.
Then
\[
           (6T_1-3T_2-2T_3+T_6)\bmod M
                   =\sum_{i:N_i\ \mathrm{prime}} 2^i
\]
as integers, since \(M>2^{64}\). Each \(T_j\) takes 66 bits.

### Experiments

The direct traversal assigned each nonzero residue to a Q-cycle,
then applied each \(J^j\) on the cycle representatives.

| U | N | Q-cycles | \(C_1,C_2,C_3,C_6\) | Score |
|---:|---:|---:|---|---:|
| 12 | 746,497 | 6 | 6, 6, 6, 6 | 12 |
| 18 | 3,779,137 | 729 | 63, 123, 189, 369 | 0 |

For larger controls I factored N and used all additive orders
\(d\mid N,\ d>1\). There are \(\varphi(d)\) residues of order d.
Each contributes to a joint orbit of size
\(\lvert\langle q,L^j\rangle\bmod d\rvert\). The program found
this size by computing the order of q, then checking intersections
with the subgroup of order \(12/j\). It reproduced the two direct
counts and checked all packets against FLINT and the direct scalar
test. This evaluation uses the factors as input to the orbit count.

The 69 labels came from \(1\le r\le14,\ 1\le v\le22\), applying
the parity and gcd conditions and retaining \(36U^4\) of at most
105 bits. In ascending U order the first 64 gave
~~~
28160236858203927466    34374044639162858708
 9974763796984332688    28616187137713344643
~~~
in order \(1,2,3,6\). The exact mask was 0x8010020000c1.
The last five labels gave zero. Fourteen additional triples shared
one D per triple. Six contained no prime, six contained one and
two contained two.

## The remaining production cost

A scalar witness \(Q^j(1)=L\) at a prime requires
\(j=K\bmod12K\), since Q has order \(12K\) and \(Q^K=J\).
The least absolute exponent is K. The individual choice gives
\(K=6U^3>2^{249144611}\). Starting from q, a direct addition chain
for that exponent costs at least 249,144,612 products. It restores
the work saved in the shorter setup.

An orbit sampler also has a limitation. Give an algorithm J and
oracle queries for Q and its inverse. At a prime, partition each
Q-cycle into K sets of twelve elements connected by J. On each
cycle independently choose one such set uniformly. Change Q on
the chosen set to \(J^{-1}Q\), leaving the other edges alone.
The resulting permutation still commutes with J. It closes after
K steps and each old cycle becomes twelve K-cycles rotated by J.
Equation (2) now gives zero. At 746,497 the replay changed 72 of
746,496 edges and found exactly 72 cycles with counts
\((6,12,18,36)\).

Under this coupling, each query on the original execution path
has probability \(1/K\) of touching a changed forward edge or
a changed inverse edge. Thus q queries give distinguishing advantage
at most \(q/K\) in acceptance probability. Error at most a third
on both types requires \(q\ge K/3\ge2^{249144610}\) for the
individual threshold. This is a black-box permutation bound.
The modified permutations need not be scalar multiplications.
An arithmetic way to compute the four traces from the actual
multipliers remains open.

## Independent fixed-point calculation without input factors

There is also a direct four-trace calculation using a larger
threshold. Write \(N-1=ABK\) with A a positive power of two and
B a positive power of three. Assume \(K(1/A+1/B)\le1\).
Then a multiple of AB as the order of any invertible residue
modulo any divisor of N forces primality. To see this, all prime
divisors exceed three. The order requirement gives some prime
\(p=1+uA\) and some \(q=1+wB\) dividing N, since reducing a unit
modulo a prime removes at most a power of that prime from its
prime-power component order. If they coincide, AB divides both
\(p-1\) and the cofactor minus one. A nontrivial cofactor is
impossible by \(K<AB\). Otherwise \(N=pqz\) and
\[
               K>uwz=\frac{N}{AB}(1-1/p)(1-1/q)>K-1,
\]
a contradiction to integrality.

For a group of labels \(N_i-1=2^{a_i}3^{b_i}\), take
\(A=2^\alpha,\ B=3^\beta\) dividing all the corresponding powers
and satisfying this inequality for each. Define
\[
 F(a,b)=\sum_i\gcd(N_i,5^{2^a3^b}-1).
\]
This is the total number of fixed points on all residues, including
zero, of multiplication by five iterated \(2^a3^b\) times.
For \(a_*=\max_i a_i,\ b_*=\max_i b_i\), the four traces
\[
 F(a_*,b_*)-F(\alpha-1,b_*)-F(a_*,\beta-1)+F(\alpha-1,\beta-1)
                    =\sum_{i:N_i\ \mathrm{prime}}(N_i-1)
\]
select precisely the points whose periods divide \(2^{a_*}3^{b_*}\)
and are divisible by AB. A composite contributes none by the
preceding argument. At a prime every nonzero point contributes.

Divide by the group gcd \(G=2^{\min a_i}3^{\min b_i}\).
The result can be recovered from the four traces modulo any power of
five larger than \(\sum_i(N_i-1)/G\), using \(G^{-1}\) there.
The least three-adic valuation gives the smallest prime r since
\(b_i=4r_i+2\) and v is strictly decreasing. Subtract that term and
repeat to recover the entire prime set. For the reduced height 117
this used four 161-bit residues to return positions 25, 27, 44
among 25 labels. FLINT verified those three primes.

At full height the same proof works for
\(\alpha=110730943,\ \beta=69863447\), on all 17,465,860 positions
from 17,465,862 through 34,931,721. Here \(B>A\) and
\(N-1<2^{332192826}<A^3/2\). The direct producer still computes
long modular powers. No full-size trace or primality result is
claimed.

~~~sh
rtk proxy nice -n 19 env VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_sqrootbridge.py
~~~
