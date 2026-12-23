# Inverting the switch between two repeating patterns

The [replay](grid_record_ternary_words.py) counted **4,081,985,323,008 distinct sign paths** of the full [sphere tree](grid_sphere_tree.md) using a congruence for the switch position. Exactly one path satisfied \(N=1\bmod3^{28}\) and none satisfied \(N=1\bmod3^{29}\). The [prize family](grid_record_ternary_center.md) needs 104,795,162 base-three digits. Different paths can give the same value. This experiment counts paths and performs zero full-size primality tests.

## A unique switch class

Use the [normalized moves](grid_record_ternary.md) \(T_\pm\). Of 256 blocks of length eight, nine have matrix \(I\bmod3\). Their bottom rows are \((3c,0,1)\bmod9\) with multiplicities 4, 4 and 1 among the three possible \(c\)'s. Choose ordered blocks \(B,A\) with different \(c\)'s, giving 48 choices. Start with any 12 signs and call the normalized result \(v\). Follow this by \(n-i\) copies of \(B\) then \(i\) copies of \(A\), where \(n=20762052,\ 1\le i<n\). Both blocks occur, so the prefix and switch identify distinct words. The depth is \(m=12+8n=166096428\). Write
\[
 z(i)=(A^iB^{n-i}v)_3,\qquad \lambda=8-4^{-m}.
\]

For \(k=3^a d,\ 3\nmid d\), including negative \(k\), binomial expansion and induction by cubing give
\[
 (I+3L)^k=I+3^{a+1}dL\bmod 3^{a+2}.
\]
Insert \(A^kB^{-k}\) between \(A^i\) and \(B^{n-i}\). Both exterior matrices reduce to \(I\bmod3\), so
\[
 z(i+k)^2-z(i)^2=3^{a+1}d\,2(c_A-c_B)x_v z_v\bmod3^{a+2}.
\]
The coefficient after removing \(3^{a+1}\) is a unit. Starting with \(z(i)^2=\lambda\bmod3\), exactly one of the three extensions of the switch solves each next digit. Thus at height \(h\) a single class modulo \(3^{h-1}\) describes all solutions, whose multiplicity in the allowed interval follows by integer division. At \(h=17\), the period 43,046,721 exceeds \(n\).

| Height \(h\) | Paths remaining |
|---:|---:|
| 1 | 4,081,985,323,008 |
| 8 | 1,866,476,511 |
| 17 | 95,381 |
| 19 | 10,639 |
| 24 | 53 |
| 27 | 3 |
| 28 | 1 |
| 29 | 0 |

The replay exhaustively verified 3,072 smaller paths with integer moves. For all 10,639 remaining at height 19 it recomputed the original unnormalized matrices with FLINT modulo \(3^{40}\). One low-priority thread took about 0.71 CPU seconds including checks.

The longest match has 12-bit prefix index 648 with zero for a minus sign, most significant bit first. The prefix gives \((u,y,z)=(2741,5869,-911)\). The two eight-sign blocks are \((-++-)^2\) repeated 1,610,723 times followed by \((+--+)^2\) repeated 19,151,329 times. The physical final \(z\) is 247862858439186679 modulo \(3^{40}\). Independently replaying the signs modulo 49 gives \(z=29\) and \(2^{332192859}-z^2=21\bmod49\). Seven divides this result exactly once.

## A limit on retaining individual steps

Repeatedly use the single block \(G=T_+^4\). Its matrix is
\[
 G=\begin{pmatrix}1&0&3\\3&1&6\\6&0&1\end{pmatrix}\bmod9.
\]
Beginning at \(v=(2,1,1)\), the same difference argument shows the normalized \(z(G^iv)^2\) visits every residue 1 modulo three once per \(3^{h-1}\) iterations modulo \(3^h\). For the physical value \(4^{4i}(8-z(G^iv)^2)\), use \(4^4=1+3\bmod9\). The difference coefficient after dividing by \(3^{a+1}d\) is \(1-4x_vz_v=2\bmod3\), again a unit. The replay checks both permutations through period 19,683.

For the fixed target 1, each output bit sequence has exactly one 1 per period \(b=3^{h-1}\). Its \(b\)-by-\(b\) Hankel matrix is a permutation matrix. Any fixed linear representation evolving the individual moves and recovering the bit at every length therefore has dimension at least \(b\). The [summed transfer](grid_record_ternary.md) and an isolated-depth calculation have different requirements.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_record_ternary_words.py
~~~
