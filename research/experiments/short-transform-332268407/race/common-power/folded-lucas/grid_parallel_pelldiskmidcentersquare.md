# Signed squaring for the centered quadratic family

At **2,097,172 bits** for \(j=19\), a reduced version of the
first surviving label, the median signed square took **3.10 ms**
versus **8.29 ms** for the FLINT square and remainder in the
[original generator](grid_parallel_pelldiskmidcenterproof.py).
That is **2.67×** on this CPU trial. The
[new generator](grid_parallel_pelldiskmidcentersquare.py)
reproduced all 80 reduced checkpoints, including the 14 accepted
checkpoints from three prime labels. These timings cover the inner
loop at reduced sizes. The full proof schedule still requires
242,410,950 squarings to save and 332,192,813 to finish.
The [full-size check](grid_parallel_pelldiskmidcenter.md#two-full-size-squarings)
compares two early steps with a separate recurrence.

## A signed reduction with three quotient digits

Put \(Q=2^q,\ D=Q^2,\ d=27+50j,\ c=d^2-10\).
The [centered modulus](grid_parallel_pelldiskmidcenterproof.md#witness-and-verification)
has the monic multiple
\[
                      P=25N=D+cQ+25.
\]
Assume \(q\equiv8\bmod20,\ 0\le j<2^{27}\) and
\(q\ge3\,\mathrm{bitlength}(c)+5\). Thus \(Q>32c^3\) with
\(719\le c<2^{66}\). Keep a signed residue \(|v|<2D\).
After one ordinary square, split at two bit boundaries
\[
       v^2=z_0+D(z_2+Qz_3),\qquad
       0\le z_0<D,\quad 0\le z_2<Q,\quad 0\le z_3<4Q .
\]
Use \(Q^2\equiv-cQ-25\bmod P\) to eliminate the cubic and
quadratic terms. Set
\[
        w=z_2-cz_3,\qquad A=-cw-25z_3 .
\]
Then \(v^2\equiv z_0-25w+QA\bmod P\).
Take the **ceiling** quotient \(h=\lceil A/Q\rceil\) with
\(s=A-hQ\) in \((-Q,0]\). The new representative is
\[
                   v'=z_0+Q(s-ch)-25(w+h).
\]
In fact \(v^2-v'=P(Qz_3+w+h)\). These three quotient digits
come from shifts, additions and products with c or 25. The last
carry h fits in 135 magnitude bits throughout the target family.

The nonpositive remainder s ensures \(|z_0+Qs|<D\).
Since \(|w|<4cQ,\ |A|<(4c^2+100)Q<5c^2Q\), we have
\(|h|\le5c^2\). The absolute correction is below
\[
     5c^3Q+100cQ+125c^2<6c^3Q<D .
\]
Thus \(|v'|<2D\) and the update can repeat. To double at a set
bit, write \(2v=b+Dk\) with \(0\le b<D,\ |k|\le4\).
Use \(b-(cQ+25)k\), also below \(2D\) in magnitude.

## Checkpoint and replay

The producer follows the existing squaring runs and doublings for
the exponent \(Q+c\). After \(q-r-1\) more squarings it takes the
ordinary nonnegative remainder modulo N to save
\(2^{25(N-1)/2^{r+1}}\bmod N\). It continues with the signed state
for another \(r-1\) squares and reduces modulo N for the final test.
The function **produce(q, j, r)** returns the two canonical integers.
The step interface is **Scalar(q, j).square_run(value, steps)**,
where value is a signed GMP integer satisfying the input bound.

For the 22 labels and 80 admissible triples from the
[certificate replay](grid_parallel_pelldiskmidcenterproof.py),
both returned integers matched independent GMP powers. The separate
FLINT verifier accepted all 14 checkpoints from
\((q,j)=(1708,2),(1808,16),(2168,0)\) and rejected the other 66.
The replay also checked squares and doublings modulo the full P on
276 signed inputs, plus 24 direct checks of the reduction near
block boundaries.

Each row gives median CPU microseconds per step in three trials.
Both methods start from the same deterministic residue and execute
the same number of consecutive squares. Conversion and verification
against a GMP power are outside the timers. The last row uses the
largest allowed coefficient. One replay used 2.12 CPU seconds.

| Bits of N | j | Steps | FLINT | Signed | Ratio |
|---:|---:|---:|---:|---:|---:|
| 8,212 | 19 | 128 | 8.07 | 3.37 | 2.39× |
| 32,772 | 19 | 64 | 72.27 | 18.30 | 3.95× |
| 131,092 | 19 | 32 | 392.25 | 127.53 | 3.08× |
| 524,292 | 19 | 16 | 1,667.19 | 605.87 | 2.75× |
| 2,097,172 | 19 | 8 | 8,294.50 | 3,103.00 | 2.67× |
| 2,097,172 | 134,217,727 | 8 | 8,457.63 | 3,287.13 | 2.57× |

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmidcentersquare.py
~~~
