# At most 23 binary coefficients of a common series

With exact answers and Dirichlet GRH, the eight-line experiment below
selects a prime with probability at least **50.01136%**. It takes at most
23 binary questions, one proof attempt and one independent confirmation.
Stopping one level earlier allows two proof attempts with 22 questions.
A new draw uses a single slope, a single low residue, and eight starts.

The common stride, eight starts and two synthetic query paths were built
at full size. The exact calculation has been run on reduced inputs.
Under Dirichlet GRH, for almost every slope and residue, the
[rank bound](proth_diffusion_pascalprefixrank.md) excludes a small
linear table reading the low address bits and then the high bits across
all valid first questions. An efficient single-address evaluation is
still missing. The direct estimate stays at
[165,480 T4 GPU-years](grid_inspector.md) before confirmation.

[Replay](proth_diffusion_pascalprefix.py) ·
[Limits on predicting the answers](proth_diffusion_pascalprefixpredict.md) ·
[Previous shared series](proth_diffusion_pascalshared.md)

## Sampling and verification

Use the [wheel parameters](proth_diffusion_pascalsharedodds.md#parameters)
with the following changes to the start and step.
\[
\begin{gathered}
 m=332192809,\quad s=110730951,\quad h=173060000,\quad P=2^h,\quad Q=8P,\\
 Z=2^{24},\quad W=\prod_{5\le p\le Z,\ p\ {\rm prime}}p,\quad F=2^s W,\\
 A=Q/2^s=2^{62329052},\quad J=2^{134935667},\quad U=AJ,\quad V=J/1024 .
\end{gathered}
\]
Take independent uniform integers \(e\in[0,A),\ v\in[0,V)\) once for the
whole draw. Independently for each line choose \(y\in[J/2,J)\) uniformly.
A line of length T consists of
\[
 N_i=1+F(1+3e+3Ay+3iA(J+v)),\qquad 0\le i<T .
\]
Here \(F=1\bmod3\). Thus \(N_i=17\bmod24\) and all primes through Z
are excluded. Since \(2.58\cdot2^m<FU<2.60\cdot2^m\), we have
\[
 10^{100000000}<2^{m+1}<1.5FU<N_i<2^{m+27}=X<2^{3s-1}.
\]
The upper bound includes a spare progression step. Proof uses the
[base-three test and discriminant](proth_diffusion_pascalwheel.md#certificate-for-this-family)
with s as above. A passing proof is unconditional. The probability
calculation assumes fresh uniform draws and exact screening. Priority,
verification and publication are separate [prize conditions](https://www.eff.org/awards/coop/rules).

## One exact series

Write \(p_H(N)\) for the parity of positive representations
\(N=x^2+y_0^2\) with \(2\le\nu_2(y_0)<H+2\). In the binary field put
\[
 \psi(z)=\sum_{i\ge0}z^{i(i+1)/2},\quad
 \Delta(z)=z\psi(z)^8,\quad
 g(t)=\psi(\Delta^{\langle-1\rangle}(t)),\quad
 f_H(t)=\sum_{j=0}^{H-1} t^{2\cdot4^j}.
\]
The inverse is compositional. Since \(\Delta\) sums the positive odd
squares, \(\Delta(z)f_H(\Delta(z))^8\) counts the indicated pairs.
In particular \(p_H(1+8k)=[z^k]\psi(z) f_H(\Delta(z))\).

Define
\[
\begin{split}
 a&=\lfloor W(1+3e)/A\rfloor,\qquad b=2^{s-3}(W(1+3e)\bmod A),\\
 n_y&=a+3Wy,\qquad D=3W(J+v),\\
 S_{P,b}G&=\sum_{j\ge0}[t^{b+Pj}]G(t)\ t^j,\qquad
 C=S_{P,b}\left(g^{1+8b} f_H\right),\qquad
 L(z)=\frac{C(\Delta(z))}{1+z^D}.
\end{split}
\]
We have \(0\le b<P,\ 0\le a<3W,\ 0\le n_y<D\),
and \(N_i=1+8b+Q(n_y+iD)\).

To verify the section identity, set \(t=\Delta(z)\). This change
preserves the constant term since \(dt/t=dz/z\) in characteristic two.
The formal residue formula follows also by lifting the substitution to
integer coefficients before reduction. The inverse is \(z=t/g(t)^8\).
Consequently
\[
\begin{split}
 p_H(1+8b+Qj)
 &= [t^{b+Pj}]\,g(t)^{1+8b}f_H(t)\,g(t)^{8Pj}\\
 &= [t^j]\, C(t)g(t)^{8j}=[z^j]C(\Delta(z)).
\end{split}
\]
The second equality uses Frobenius and the last reverses the substitution.
This direct section needs no neighboring-block test. Expanding the
denominator now gives, for every \(1\le k\le T\),
\[
 \boxed{\ [z^{n_y+(k-1)D}]L(z)=\bigoplus_{0\le i<k}p_H(N_i).\ }       \tag{1}
\]
There is no earlier contribution since \(n_y-D<0\).

## Finding a marked position

Use \(T_i=2^{23-i}\), starting at line \(i=1\), and stop after six,
seven or eight lines as in the table below. Read the full prefix on
each line until the first odd answer. All even gives an empty result.
On the odd line keep endpoints with even and odd prefix values,
initially zero and \(T_i\). Read the middle prefix and replace the
endpoint of matching parity. The remaining interval always has an
odd number of marks, including when there are many marks on the line.
One remaining position is marked. With two remaining positions exactly
one is marked and we can try both. The worst nonempty path uses
\(i+\log_2 T_i=23\) answers for one position, or 22 for two.

For comparison, with 22 answers and one proof, a schedule that first
tests whole lines and then bisects the first odd line can fit at most
\(2^{22-i}\) positions on its i-th line if it must isolate any singleton.
Even the chance of containing any prime is at most
\(1-\prod_{i=0}^{21}(1-2^ip_+)+2^{-1000}<0.450\) for fixed line sizes
and these independent starts. This uses the conditional first-moment
bound below. Other decoders need their own analysis.

## Shared-slope probability

Assume Dirichlet GRH. Use the [common-interval bound](proth_diffusion_pascalsharedodds.md#a-common-interval-for-distinct-residue-classes)
on the Euclidean norm of progression errors, \(2^{81}\sqrt X\). Put
\[
 \xi=2^{81}\sqrt{X/A}/J=2^{-3694},\qquad
 p_-=\frac1{.033751(m+27)\log 2},\qquad
 p_+=\frac1{.033746(m+1)\log 2}.
\]
At fixed v and position i, as y varies we have \(J/2\) terms of
step \(3FA\). The \(3Fe\) shifts are less than a step. The same
half-open interval works simultaneously across A distinct reduced
residues. By Cauchy, either positive deviation of the conditional prime
probability outside \([p_-,p_+]\) has mean over e at most \(2\xi\).
The endpoints used in the logarithmic integral can be moved back one
unit within the displayed size bounds.

For the pair at \(i<j\) on a line, fix \(z=y+iv\) and average over
both v and y. The allowed v form an integer interval and \(N_i\)
is fixed given e and z. For \(N_j\) the new step is \(3FA(j-i)\);
all its prime divisors divide \(3F\). The common-interval argument
again applies since the same e-shifts give A distinct reduced classes.
Keep the indicator for \(N_i\) on the main term and drop it when
bounding the absolute error. There are at most \(J/2+iV\) choices of z.
Dividing by \(JV/2\) bounds the joint prime probability by
\(p_+^2+(1024+2i+2p_+)\xi\). The pair estimate averages over v.
It need not hold at a prescribed slope.

For a line of length T write \(h_T(e,v)\) for its probability of an odd
prime count conditional on e and v. If B counts its primes,
\(1_{B\ {\rm odd}}\ge B-B(B-1)\) for all nonnegative integers B. Hence
\[
 \mathbb E h_T\ge a_T-\left(2T+T(T-1)(1024+2T+2p_+)\right)\xi,
 \quad a_T=Tp_--T(T-1)p_+^2,\qquad
 \mathbb E(h_T-Tp_+)_+\le2T\xi .
\]
The lines are independent conditional on e and v because each y is
independent. Expand the union by its **last** odd line. Its probability
is \(\sum_i\mathbb E[h_{T_i}\prod_{j>i}(1-h_{T_j})]\).
Replace each later factor by \(1-T_jp_+\), charging the positive
deviation whenever this raises the product. All factors lie in
\([0,1]\). This gives the lower bound
\[
 \sum_i a_{T_i}\prod_{j>i}(1-T_jp_+)
\]
up to a loss below \(2^{-3600}\). No joint assumption on the pair
probabilities for different lines enters this calculation.

### Charging incorrect marks

At fixed slope, \(u=e+Ay\) is uniform on \([U/2,U)\). Use the
[wheel losses](proth_diffusion_pascalsharedodds.md#losses) with
this half-length interval. An odd full mark on a composite requires
a prime times \(l^2,\ l>Z\) since squares are excluded modulo three.
For \(l\le 2^{50}\) divide the interval by \(l^2\) and apply the
progression estimate modulo \(3F\). Larger l cost at most
\(U/(2l^2)+1\) starts per l. Summing gives the per-position charge
\[
 f=\frac1{.033746(m+1-100)\log 2\,Z}+2^{-50}
\]
up to negligible boundary and progression errors. Across n positions
these errors are bounded by \(2n(2^{50+81}+1)\sqrt X/U\).

Charge every omitted point with \(2^{H+2}\mid y_0\) in the
[signed half-annulus](proth_diffusion_pascalwheel.md#bounding-the-effect-of-every-omitted-level-at-once)
of norm width \(3FU/2\) for each position. Dividing by \(U/2\) gives
\(u_H=\pi\cdot.955/(3\cdot2^H)\). The lattice period \(3W2^{s-1}\)
is more than 31 million bits shorter than the radius. The tile boundary
errors together with all the preceding tiny errors fit in \(2^{-1000}\).
Subtract \(n(f+u_H)+2^{-1000}\) from the displayed union bound.
On the event of no mismatches each mark is a prime and vice versa.

| Lines | Positions | H | Odd prime count somewhere, floor | Selection floor |
|---:|---:|---:|---:|---:|
| 6 | 8,257,536 | 33 | 50.17003% | 50.07389% |
| 7 | 8,323,072 | 31 | 50.58307% | 50.19546% |
| 8 | 8,355,840 | 30 | 50.78962% | 50.01136% |

## Measurements and time budget

On one low-priority M4 thread, forming the common stride and all eight
full-width starts and checking 96 modular identities took 3.877536 CPU
seconds. The stride has 159,132,809 bits. A supplied singleton in the
last line made the two versions take 0.077236 and 0.073322 CPU seconds.
These paths used synthetic answers.

The decoder passed 32,768 exhaustive cases on line widths 8, 4, 2,
including 19,456 returns on lines with multiple marks. On 192 reduced
draws the series calculation and direct counts agreed at all 768
positions, including their cumulative parities. The 146 nonempty
brackets yielded a prime 106 times with one attempt and 109 times with
two. The small wheels and cutoffs differ from the large ones.
Direct proof decisions agreed with FLINT. CPU seconds were 0.333415
for series construction, 0.000043 for cumulative XOR, 0.001747 for
direct counts and 0.000385 for direct proof attempts. Total Python
CPU was 4.425758 seconds and peak resident memory 620,986,368 bytes.
The checks used no GPU or Colab.

The [time model](proth_diffusion_pascalrow.md#one-attempt-over-independent-rows)
reserves 1,000 setup seconds, one attempt per slot and one independent
repeat. Multipliers scale a 2,256,001-second reference. The resulting
ceilings cover the whole remaining evaluation, including shared work.

| Slots | Questions | Seconds per question at 3× proof time | At 4× |
|---:|---:|---:|---:|
| 1 | 23 | 782,564 | 586,390 |
| 2 | 22 | 510,499 | 202,863 |

Neither prize-size proof time nor coefficient time has been measured.
The reduced series implementation expands through \(P\) times the
requested precision. For the first full-size request that alone would
exceed \(2^{332192800}\) bits. Shared evaluation must avoid that expansion.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u proth_diffusion_pascalprefix.py
~~~
