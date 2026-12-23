# When to change screening depth as GPU speed changes

The [twelve-release plan](prime_norm_window_wheel_quarticreserve.md)
takes at most **0.196818% longer** than the
[nineteen-release plan](prime_norm_window_wheel_quarticramp.md)
at any shared nonnegative primary square price, if every CPU
phase costs between .8 and 1 ns per exponent per prime.
At 1 ns throughout and 5.44425 ms per square it saves **14.12%**
against that plan. The [uniform TF57 schedule](prime_norm_window_wheel_quarticdense.md)
wins against both below 4.18381 ms, even charging it the slow
end of that CPU interval and both alternatives the fast end.

These comparisons freeze the original slots, proof charges and
conditional probability models. They concern four existing schedules.
The CPU interval is a sensitivity test. Short batches have exceeded
1 ns when charged separately from setup. Neither production GPU
throughput nor deep survival and prime rates have been established.

## Timing model

Use one T4 and one concurrent M4 CPU thread. Write \(g\) for the
common price in milliseconds of the wider panel's primary square,
including its threshold read. The [earlier TF56 panel](prime_norm_window_wheel_quarticfifo.md)
retains its 0.0049152 ms smaller read charge, so that comparison
requires \(g\ge0.0049152\). Vary the common arithmetic time while
holding each plan's own setup, proof and transfer prices fixed.

With \(s\) ns per CPU phase, \(a_i\) fixed costs plus cumulative
CPU setup through release \(i\), \(b_i\) cumulative CPU scan seconds
at 1 ns, and \(S_i\) remaining primary squares including release
\(i\), the forward waiting-time recursion gives elapsed seconds

\[
 T(s,g)=\max_i\left[a_i+b_i s+S_i(g-\delta)/1000\right].
\]

Here \(\delta=0\) except for TF56. The [replay](prime_norm_window_wheel_quarticswitch.py)
uses rational arithmetic on the recorded prices. It reproduces the
source reverse calendars at nominal GPU speed to within \(10^{-20}\)
year and matches forward simulation exactly at all 32 points below.
The nominal column uses the original unrounded price.

| Schedule | CPU ns | 4 ms | 5.44425 ms | 6 ms | 7 ms |
|---|---:|---:|---:|---:|---:|
| Early TF56 | .8 | 107,620 | 137,362 | 151,253 | 176,247 |
| Early TF56 | 1 | 116,642 | 142,127 | 153,536 | 176,446 |
| Uniform TF57 | .8 | 101,304 | 133,710 | 147,156 | 171,350 |
| Uniform TF57 | 1 | 104,031 | 134,919 | 147,558 | 171,545 |
| 19 releases | .8 | 129,593 | 130,134 | 143,411 | 167,302 |
| 19 releases | 1 | 151,420 | 151,832 | 151,990 | 167,309 |
| 12 releases | .8 | 107,762 | 130,384 | 143,686 | 167,623 |
| 12 releases | 1 | 128,079 | 130,390 | 143,693 | 167,629 |

## Exact switching tests

At a fixed CPU price each schedule is a maximum of affine
functions of \(g\). Intersect every pair of lines across schedules
and keep intersections attaining both maxima. There is one tie per
comparison below. The left schedule wins for smaller \(g\), the
right one for larger \(g\). Fixing nominal \(g\) and varying \(s\)
instead gives the last column, where the left schedule wins for
**larger** \(s\).

| Left | Right | Tie ms at .8 ns | Tie ms at 1 ns | Tie ns at nominal GPU |
|---|---|---:|---:|---:|
| Uniform TF57 | 19 | 5.286080 | 6.194037 | .834802 |
| Uniform TF57 | 12 | 4.318176 | 5.184803 | 1.059875 |
| 12 | 19 | 5.430732 | 6.374416 | .802864 |

Allow each release to have a different phase price within the
interval, with arbitrary dependence. Completion time is monotone
in every phase price. Thus an upper bound on the 12-to-19 cost ratio
uses all 1 ns for 12 and all .8 ns for 19. Between consecutive
kinks of the denominator every numerator line divided by that
positive denominator is monotone. The maximum over the lines on
that interval is bounded by their endpoint values. Checking all
denominator kinks, zero and the ratio of limiting slopes gives
**1.001968178628** at **5.443812852 ms**. A separate implementation
reconstructed the release times and reproduced both figures.

The same extreme-price test puts the 12-release schedule ahead
of uniform TF57 above **5.264352041 ms** and ahead of TF56 above
**5.052534786 ms**. At nominal GPU speed it saves at least 2.48277%
and 5.07563% respectively under those phase limits. In the opposite
direction, uniform at 1 ns beats 12 at .8 ns below 4.183811555 ms
and 19 at .8 ns below 5.211355430 ms. Between these thresholds
use measured timing estimates for each specific batch width.

On the 12-release plan at 1 ns and nominal GPU speed, primary
work occupies 130,315.06 of 130,390.42 modeled years. Eliminating
all CPU waiting at fixed primary work saves less than .058%.
Changes to full tests per discovery or price per square have much
more scope. Revisit screening depth if a faster GPU kernel is verified.

## Reproduction · December 20, 2026

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_wheel_quarticswitch.py
~~~

Final replay used .36 M4 CPU and .39 wall seconds, peak RSS
40,943,616 bytes. The independent ratio check took .13 seconds.
All calculations were CPU-only. No target powers or cloud allocation.
