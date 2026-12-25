"use strict";

const repository = "https://github.com/lucronn/prime-grid";
const indexUrl = repository + "/blob/main/research/INDEX.md";
const resultsUrl = repository + "/blob/main/PROGRESS.md";
const magicReport = repository + "/blob/main/research/prime-pattern-research/prime_thirteen_magic_wheel.md";

// Keep the reviewed comparisons independent of the live journal's activity counts.
// The optional third field in a chart row highlights the series under test.
const milestones = [
  {
    id: "current-cost", date: "2026-12-24", kind: "Modeled",
    label: "Current estimate", value: "91,888 yr",
    headline: "A 50% chance of discovery and proof",
    metric: "91,888", unit: "years on one NVIDIA T4",
    chart: "Estimated work · T4-years",
    rows: [["December 23", 93490.705158], ["December 24", 91887.629500, true]],
    finding: "The model budgets 1,545,020 primary tests and 3,077,925 grants for retries. It includes proof and independent verification. The change is a projection. We have yet to measure a saving across a full search.",
    limit: "The estimate depends on candidate supply, prime yield, correlations between candidates, sustained GPU speed and the generalized Riemann hypothesis for the number fields used in the calculation.",
    source: magicReport + "#search-cost", related: "middle-transform", link: "Compare the two trials",
  },
  {
    id: "divisor-replay", date: "2026-12-24", kind: "Validation",
    label: "Divisor scan", value: "180,920",
    headline: "Three positions have factors on all three grids",
    metric: "180,920", unit: "distinct 100-million-digit numbers proved composite",
    chart: "Composites found on the two outer grids",
    rows: [["Through 150 million", 104], ["Through 200 million", 172, true]],
    finding: "The two outer grids lost 82 and 90 candidates. The five-million list lost 180,749. The tenth position on the original line of 13 occurs in both counts. Two programs agreed on every divisor.",
    limit: "On the five-million list we can schedule 175,901 fewer tests with at least the same chance of finding a prime by uniform sampling. The remaining 4,819,251 numbers could still have larger divisors.",
    source: repository + "/blob/main/research/prime-pattern-research/prime_thirteen_tail.md",
    viewer: "https://lucronn.github.io/prime-grid/shared/#sieve", link: "Replay the scan",
  },
  {
    id: "shared-bits", date: "2026-12-24", kind: "Validation",
    label: "Shared bits", value: "21 bits",
    headline: "One calculation splits into 4,732 patterns",
    metric: "21", unit: "adjacent bits distinguish all 4,732 remainders",
    chart: "Distinct patterns in the best strip at each width after step 29",
    rows: [["20 bits", 4730], ["21 bits", 4732, true]],
    finding: "At step 28 the remainders agreed across 183,587,145 consecutive bits. One squaring and a multiplication by three later, two adjacent strips of 21 bits each told every row apart.",
    limit: "The minimum width applies to the 256 bits we inspected. A unique pattern identifies a row. The number still needs a separate primality test.",
    source: repository + "/blob/main/research/prime-pattern-research/prime_thirteen_shared_power.md",
    viewer: "https://lucronn.github.io/prime-grid/shared/", link: "Move the divider",
  },
  {
    id: "million-boards", date: "2026-12-24", kind: "Validation",
    label: "One million boards", value: "627,643",
    headline: "Only one board lost five numbers from the line of 13",
    metric: "627,643", unit: "proved composites among 41 million candidates",
    chart: "Boards with every listed position clear through 153,380,000",
    rows: [["Line of 13", 818062], ["Line and square", 745603], ["All 41 positions", 531048, true]],
    finding: "Two programs found the same divisors. Shift 88,941 lost five positions on the original line. Starting at shift 777,608, all 41 numbers passed on 21 consecutive boards.",
    limit: "Each number has 100 million digits. The survivors could have larger factors. This screen reduces the sample needed for the same chance of finding a prime in this pool by 1.53%.",
    source: repository + "/blob/main/research/prime-pattern-research/prime_thirteen_magic_scan.md",
    viewer: "https://lucronn.github.io/prime-grid/magic/#scan-88941", link: "Inspect the five factors",
  },
  {
    id: "magic-wheel", date: "2026-12-24", kind: "Validation",
    label: "100M-digit square", value: "41/41",
    headline: "A full column survives on every board",
    metric: "41/41", unit: "candidates clear every prime through 115 million",
    chart: "Distinct positions passing the sieve",
    rows: [["Starting grid through 100M", 28], ["Shift 184,432 through 100M", 41], ["New construction through 115M", 41, true]],
    finding: "The new formula gives every entry exactly 100 million digits. All 13 numbers in the middle column and all nine in the magic square pass. Three positions belong to both.",
    limit: "Two independent calculations verified the construction. The 41 candidates could still have larger factors. Proving primality requires a separate test.",
    source: magicReport, viewer: "https://lucronn.github.io/prime-grid/magic/#wheel", link: "Try the magic square",
  },
  {
    id: "dec-23-cost", date: "2026-12-23", kind: "Modeled",
    label: "December 23 estimate", value: "93,491 yr",
    headline: "A 50% chance of discovery and proof",
    metric: "93,491", unit: "years on one NVIDIA T4",
    chart: "Reductions in the estimate · T4-years",
    rows: [["Shared memory", 1378.99], ["Faster middle transform", 386.2], ["Faster screening", 258.53], ["More accelerated steps", 109.27], ["Deeper screening", 79.96], ["Distinct candidates", 25.27], ["Checkpoint reserve", 21.55, true]],
    finding: "The faster transform saved 1.13% of GPU time across two trials. Counting each candidate once and budgeting for the checkpoints it can use removed 46.83 T4-years of excess reserve.",
    limit: "The model includes 1,582,313 primary tests, retries, recovery and independent verification. It assumes enough candidates survive, the estimated prime rate holds and the GPU sustains its speed.",
    evidence: "december-23-estimate", related: "middle-transform", link: "Compare the two trials",
  },
  ...heptagonStudies,
  {
    id: "rank-crossing", date: "2026-12-23", kind: "Validation",
    label: "Two lines of 13 primes", value: "Gap 4",
    headline: "Two lists of prime ranks meet on row 7",
    metric: "4", unit: "smallest column gap for a crossing with 13 new primes",
    chart: "Select a row to compare its ranks",
    finding: "Rank is a prime’s position in the list starting with 2. For each set of 13 primes, fit two lists of evenly spaced ranks. One minimizes the largest move in rank, the other the largest move in value. The chart shows the first fitted rank minus the second.",
    limit: "The original fits step by 1,815 and 1,814 ranks. The new fits step by 1,537 and 1,538. Their gaps run in opposite directions. In both examples, the fits agree exactly on the chosen middle prime.",
    evidence: "two-rank-crossings", related: "thirteen-primes", link: "See the original square",
  },
  {
    id: "square-clues", date: "2026-12-23", kind: "Validation",
    label: "Find the 13 primes", value: "18 clues",
    headline: "How few clues pinpoint the 13 primes?",
    metric: "18", unit: "square comparisons identify one line",
    chart: "Select a mint square to hide a clue",
    finding: "A dot means the column number has a square root modulo the row number. Of 87 dots on the original line, 18 identify it among all 536,477,785 starts on the grid. Every choice of 17 admits a rival.",
    limit: "The first set of 18 repeats at 670,239,727. Moving five clues pushes the first repeat to 935,483,407, the farthest any 18 can reach. That rival begins with seven straight primes. Positions 8, 9 and 11 are composite.",
    evidence: "eighteen-square-clues", related: "thirteen-primes", link: "See the original primes",
  },
  {
    id: "center-prime", date: "2026-12-23", kind: "Validation",
    label: "Find the center prime", value: "6 digits",
    headline: "Which prime can six digits reveal?",
    metric: "Row 7", unit: "15,113,803 is the only prime you can always track",
    chart: "Pick any primes or enter the end of their cube sum",
    finding: "Among all 8,192 subsets of this line, the last six digits of the sum of cubes always tell you whether the middle prime is present. They identify 8,064 subsets outright. The remaining 128 form 64 pairs.",
    limit: "Every pair swaps the same four rows or that pattern shifted down once. Both versions skip row 7. Try the five-digit tie. Two groups end in 68338 and only one includes the center.",
    evidence: "six-digits-reveal-the-center", related: "three-sum-swaps", link: "Try replacing six primes",
  },
  {
    id: "three-sum-swaps", date: "2026-12-23", kind: "Validation",
    label: "Pin the 13 primes", value: "13 swaps",
    headline: "The smallest swap that keeps three sums",
    metric: "13", unit: "ways to replace exactly six of the original primes",
    chart: "Pin the primes you want to keep",
    finding: "Six is the fewest changes that preserve the sum, squares and cubes. Even the closest six-prime swap crosses a row boundary by 735. Allow seven changes and three swaps fit within the original rows.",
    limit: "The list covers all swaps of six or seven primes, even beyond the original endpoints. With any eight primes pinned, the three totals identify the whole line. Try pinning the first and last three, then add the middle prime.",
    evidence: "pin-the-thirteen-primes", related: "prime-paths", link: "Change all 13 primes",
  },
  {
    id: "four-sum-swaps", date: "2026-12-23", kind: "Validation",
    label: "Six primes, four sums", value: "2 lines",
    headline: "The fifth sum reveals the swap",
    metric: "2", unit: "lines where all six replacements are prime",
    chart: "Toggle the three pairs to compare the spacing",
    finding: "Each pair keeps its sum. Swap all three and the squares, cubes and fourth powers also match. The first line ends at 3,433,270,787. Six is the fewest entries you can change on either line and still match those four totals.",
    limit: "We checked every placement of this pattern on 13-prime lines ending by 4,294,967,296. On the original line, the closest of 122 possible swaps includes one composite, 15,135,253.",
    evidence: "the-first-four-sum-swaps", related: "prime-swaps", link: "Try keeping five sums",
  },
  {
    id: "prime-swaps", date: "2026-12-23", kind: "Validation",
    label: "Six-prime swaps", value: "21 lines",
    headline: "Swap six primes and keep five sums",
    metric: "21/596", unit: "prime lines allow this swap",
    chart: "Choose a line and toggle its mirrored pairs",
    finding: "All 21 swaps move three pairs around a shared prime. Each pair keeps its sum. Together the three pairs also keep the sums of squares, cubes, fourth powers and fifth powers. The sixth sum changes.",
    limit: "The scan covers every 13-term prime progression ending by 536,838,145. On the original line starting at 14,933,623, the same move as in the first example gives two multiples of 17.",
    evidence: "six-prime-swaps", related: "prime-paths", link: "Try the original four sums",
  },
  {
    id: "prime-paths", date: "2026-12-23", kind: "Validation",
    label: "13 primes, four sums", value: "79 paths",
    headline: "Can you recover the 13 primes?",
    metric: "2/4", unit: "sums match the original line",
    chart: "Pick a column or tap the grid",
    finding: "Column A holds the original primes, spaced 30,030 apart. Every other column changes all 13 primes while matching their sum, sum of squares and sum of cubes. Among all sets of 13 distinct primes anywhere, only A matches all four sums.",
    limit: "Of 302,875,106,592,253 paths through this board, 79 match the first two sums. Adding cubes leaves exactly the 13 straight columns. Open Fourth powers. Only column A leaves remainder 5 when you divide that total by 7.",
    evidence: "four-sums-of-thirteen-primes", related: "thirteen-primes", link: "Inspect the original line",
  },
  {
    id: "prime-mirrors", date: "2026-12-23", kind: "Validation",
    label: "Mirrored prime lines", value: "3 grids",
    headline: "Where three prime squares overlap",
    metric: "3", unit: "side positions prime in all three squares",
    chart: "Original square · flip both comparison grids",
    center: 15113803,
    mirrors: [{ start: 2829529607, step: 19549530 }, { start: 3231516647, step: 28828800 }],
    finding: "The original square has 35 primes. The densest squares in two new samples have 30 and 27. Flip their columns to align all five columns that survive division by primes through 13.",
    limit: "With only the columns flipped, ten side positions survive small divisors through 719 in all three squares. Shuffling the remaining prime labels predicts 3.02 matches on average. We found three.",
    evidence: "mirrored-prime-lines", related: "thirteen-primes", link: "Inspect the original line",
  },
  {
    id: "nine-pairs", date: "2026-12-23", kind: "Validation",
    label: "Nine prime pairs", value: "9 × 2",
    headline: "The same gap holds for nine rows",
    metric: "18", unit: "primes in nine consecutive pairs",
    chart: "Left value + 8 · add 30,030 per row",
    center: 713747849123 + 4 * 30030 + 4, columns: [-4, 4], rowRadius: 4,
    finding: "Start at 713,747,849,123 and 713,747,849,131. As in the seven-row run, every left prime leaves remainder 1,583 when divided by 2,730. The numbers at +2, +4 and +6 have factors 5, 3 and 7. Every other number between the primes is even.",
    limit: "Two sieves checked a trillion starts for each even gap from 2 to 12. Of 19 runs reaching seven rows, only this one continued to eight and then nine. Multiples of 17 and 29 break the left column immediately above and below.",
    evidence: "nine-prime-pairs", related: "seven-pairs", link: "Compare the seven pairs",
  },
  {
    id: "seven-pairs", date: "2026-12-23", kind: "Validation",
    label: "Seven prime pairs", value: "7 × 2",
    headline: "Two columns stay prime for seven rows",
    metric: "14", unit: "primes in the highlighted pairs",
    chart: "Left value + 8 · add 30,030 per row",
    center: 13154727, columns: [-4, 4], rowRadius: 3,
    finding: "Start with 13,064,633 and 13,064,641. Add 30,030 to both numbers six times. In every row the two primes are consecutive because 2, 3, 5 or 7 divides every number between them.",
    limit: "Two independent scans found just one seven-row block through 536,838,145 at this row spacing, allowing any pair of columns up to 12 places apart. Three of the four blue primes extend the left run to ten.",
    evidence: "seven-prime-pairs", related: "pair-gaps", link: "Test the gaps on fresh numbers",
  },
  {
    id: "pair-gaps", date: "2026-12-23", kind: "Validation",
    label: "Prime pair gaps", value: "3,484",
    headline: "Which gaps repeat across four rows?",
    metric: "647", unit: "four-row blocks with gap eight",
    chart: "Blocks at a row spacing of 30,030 · two new ranges",
    rows: [["Gap 2", 351], ["Gap 4", 341], ["Gap 6", 745], ["Gap 8", 647, true], ["Gap 10", 736], ["Gap 12", 664]],
    finding: "Gap eight occurred 11.4% more often than the six-gap average. Counting how often small divisors rule out the same starting positions predicted gap six would lead. It finished nine blocks ahead of gap ten.",
    limit: "These counts cover 3,484 four-row blocks. Only one block reached seven rows in the new sample, with gap ten. The sample is too small to rank gaps for seven rows.",
    evidence: "seven-prime-pairs", related: "seven-pairs", link: "View the seven pairs",
  },
  {
    id: "shared-check", date: "2026-12-23", kind: "Modeled",
    label: "Shared checks", value: "0.309%",
    headline: "One final check for four spans",
    metric: "288.85", unit: "T4-years of potential savings",
    chart: "Projected savings by checkpoint spacing · T4-years",
    rows: [["Separate checks · 2,442 steps", 109.345539], ["Shared · 1,584 steps", 109.787102],
           ["Shared · 2,442 steps", 268.596304], ["Shared · 3,102 steps", 288.850271, true]],
    precision: 2,
    finding: "Saving progress less often cuts transfers but makes each check more expensive. Sharing the final calculation across four spans moves the best spacing from 2,442 to 3,102 steps. The model falls from 93,491 to 93,202 T4-years at the same 50% odds.",
    limit: "A 0.352% slowdown in the affected GPU work would erase the saving. The December 23 estimate stayed at 93,491 T4-years pending GPU timing and recovery tests.",
    evidence: "shared-checks", related: "recovery-check", link: "See the recovery tests",
  },
  {
    id: "recovery-check", date: "2026-12-23", kind: "Validation",
    label: "Interrupted checks", value: "171/171",
    headline: "Every interrupted check recovered",
    metric: "171/171", unit: "successful restarts in CPU tests",
    chart: "Correct results in 112 tests with a zero correction",
    rows: [["Original starting bit", 64], ["Corrected starting bit", 112, true]],
    finding: "At the new spacing, the original scan skipped a term and returned 48 wrong results. Starting at the highest required bit passed all 560 arithmetic tests, including the 112 shown here.",
    limit: "A separate CPU test interrupted each of 19 cases at nine points. All restarts matched the expected result. Recovery on a GPU still needs testing.",
    evidence: "interrupted-checks", related: "shared-check", link: "See the proposed savings",
  },
  {
    id: "checkpoint-spacing", date: "2026-12-23", kind: "Modeled",
    label: "Checkpoint spacing", value: "2,442 steps",
    headline: "How often should we save progress?",
    metric: "7.32 s", unit: "potential saving per 1,048,576 steps",
    chart: "Time for checks and transfers per span · seconds",
    rows: [["1,584 steps · current", 88.954863], ["2,442 steps · proposed", 81.636796, true], ["3,168 steps", 83.913623]],
    precision: 2,
    finding: "Of 3,464 options, saving every 2,442 steps had the lowest modeled cost. The GPU would save 431 states per span instead of 663. Fewer transfers more than cover the extra time spent verifying longer intervals.",
    limit: "A CPU replay verified the launch sequence. A 0.133% slowdown in GPU arithmetic would erase the projected 109.35 T4-year saving. The estimate excludes it pending a GPU trial.",
    evidence: "checkpoint-spacing", related: "checkpoint-reserve", link: "See the current checkpoint budget",
  },
  {
    id: "checkpoint-reserve", date: "2026-12-23", kind: "Modeled",
    label: "Checkpoint reserve", value: "−21.55 yr",
    headline: "How many checkpoints can each test use?",
    metric: "21.55", unit: "T4-years removed from the reserve",
    chart: "Reserve released at each assumed prime rate · T4-years",
    rows: [["Expected rate", 21.55, true], ["1% fewer primes", 21.75], ["5% fewer primes", 22.58]],
    precision: 2,
    finding: "The earlier budget charged every test for the longest checkpoint schedule. Counting possible saves, reloads and checks for each candidate reduced the estimate from 93,512.26 to 93,490.71 T4-years.",
    limit: "The same 1,582,313 primary tests take the same time to run. The model still covers 3,152,037 retries and independent verification.",
    evidence: "checkpoint-reserve", related: "current-cost", link: "See the revised estimate",
  },
  {
    id: "packed-reads", date: "2026-12-23", kind: "Validation",
    label: "Packed GPU reads", value: "32 → 45",
    headline: "Saving one write cost 14 extra reads",
    metric: "45", unit: "memory requests per group, up from 32",
    chart: "Requests for 32-byte blocks · four jobs across two rows",
    rows: [["Current · 16 writes + 16 reads", 32], ["Packed · 15 writes + 30 reads", 45, true]],
    finding: "The packed values fit in the available memory. A replay of 684 groups showed that different GPU threads needed parts of the same block, so they read it repeatedly.",
    limit: "The counts come from replaying memory addresses on the CPU. The current layout already minimizes requests under these access rules.",
    evidence: "reading-packed-data", related: "memory-packing", link: "See how the values fit",
  },
  {
    id: "memory-packing", date: "2026-12-23", kind: "Validation",
    label: "GPU memory layout", value: "22 → 21",
    headline: "Why smaller packets didn’t cut traffic",
    metric: "21", unit: "32-bit words per packet, down from 22",
    chart: "32-byte requests for 5,632 values in an aligned stream",
    rows: [["Original", 704], ["Packed · 6 wide fields", 666, true], ["Packed · 7 wide fields", 667], ["Packed · 8 wide fields", 668]],
    finding: "Two implementations agreed on all 32,768 test values. In a simulation, packing pairs of remainders cut memory requests by 5.11% to 5.40% when readers and writers grouped the data the same way.",
    limit: "The current GPU routine splits the data among different readers. Their extra reads offset the savings, leaving 5,767,168 reads and writes per transfer. We credited zero time saved.",
    evidence: "packing-gpu-data", related: "wide-layout", link: "Compare the wider layout",
  },
  {
    id: "pattern-check", date: "2026-12-23", kind: "Validation",
    label: "False prime pattern", value: "4,041",
    headline: "Three different rows pass the same checks",
    metric: "4,041", unit: "positions matched by each constructed row",
    chart: "Matches after squaring each row · test number 266,257",
    rows: [["Actual binomial row", 0, true], ["Constructed · center 0", 4041], ["Constructed · center 2", 4041], ["Constructed · center 266,256", 4041]],
    finding: "For the composite 266,257, the actual row missed the alternating pattern at every position checked. Three constructed rows matched it everywhere while agreeing with the known ends of the row.",
    limit: "The three rows have different middle values. Even a second identity at all 4,041 positions left the middle value ambiguous. These checks alone cannot certify a prime.",
    evidence: "testing-a-prime-pattern", related: "current-cost", link: "See the search estimate",
  },
  {
    id: "search-reserve", date: "2026-12-23", kind: "Modeled",
    label: "Search reserve", value: "−25.27 yr",
    headline: "One primary test per candidate",
    metric: "25.27", unit: "T4-years removed from the reserve",
    chart: "Extra T4-years above the earlier 93,512-year model",
    rows: [["Previous reserve", 25.27, true], ["Earlier routine for d = 512", 9.12], ["Screening at 82.625 bits", 0.71]],
    finding: "The earlier budget repeatedly charged the most expensive eligible test. Each of the 1,582,313 primary tests uses a different candidate. The model budgets separately for 3,152,037 retries.",
    limit: "The adjustment saves zero GPU time on the same tests. Of 14 screening depths, 82.6875 bits still costs the least. The runner-up needs 1,197 extra tests.",
    evidence: "search-reserve", related: "current-cost", link: "See the revised estimate",
  },
  {
    id: "middle-transform", date: "2026-12-23", kind: "Measured",
    label: "Middle transform", value: "12/12",
    headline: "The faster transform won all 12 comparisons",
    metric: "1.13%", unit: "less GPU time across both trials",
    chart: "GPU time saved on 9,504 mixed steps per method in each trial",
    rows: [["First trial", 0.637078], ["Reversed order", 1.710471], ["Combined", 1.131295, true]],
    suffix: "%", precision: 2,
    finding: "The updated routine reuses values from a table of roots of unity. Reversing the order of each run and changing the random seed confirmed the gain. All 36 saved states matched the reference.",
    limit: "Both trials used the same known composite. Including checkpoint recovery, elapsed time fell 1.12%. The projection assumes the speedup carries over to other candidates.",
    evidence: "middle-transform-trials", related: "coverage", link: "See where the savings apply",
  },
  {
    id: "thirteen-primes", date: "2026-12-22", kind: "Validation",
    label: "13 primes in a line", value: "35 in 169",
    headline: "13 primes down the middle",
    metric: "35", unit: "primes in the 13 × 13 square",
    chart: "Add 30,030 per row", center: 15113803,
    finding: "From 14,933,623 to 15,293,983, each step of 30,030 lands on a prime. The gold crosses mark multiples of 17. One breaks each of the four neighboring columns that contain primes.",
    limit: "Through 536,838,145 this square led all 596 centered on a full prime column and all 7,748 placements with the line in any column. At spacing 30,030, a trillion starts gave 11 full lines of 13. The other ten squares held at most 20 primes each.",
    evidence: "the-13-prime-square", study: "lines", link: "Inspect the 13 primes",
  },
  {
    id: "square-record", date: "2026-12-22", kind: "Validation",
    label: "Densest square", value: "40 in 169",
    headline: "The record at width 30,030",
    metric: "40", unit: "primes in the 13 × 13 square",
    chart: "Add 30,030 per row", center: 440177,
    finding: "The square centered on 440,177 has 10 primes down the middle and 30 in the other columns. Of 536,281,258 distinct squares at this width, 34 beat the saved square. Exactly 35 squares, including the saved one, had 35 primes.",
    limit: "Of those 69 squares, 32 have primes in the same five columns as the 13-prime line. The other 37, including this record, use the mirror image. The small prime factors of 30,030 explain the spacing.",
    evidence: "the-13-prime-square", study: "squares", link: "Compare all 69 squares",
  },
  {
    id: "long-trial", date: "2026-12-22", kind: "Measured",
    label: "Longer T4 trial", value: "0/6",
    headline: "The 130-round schedule lost all six pairs",
    metric: "1.11%", unit: "more GPU time on mixed steps",
    chart: "GPU seconds for 9,504 mixed steps per method",
    rows: [["142 rounds", 33.948066406, true], ["130 rounds", 34.324702148]],
    precision: 3, suffix: " s",
    finding: "The 130-round schedule won 10 of 12 short comparisons. In the longer test it took more time in both run orders. All 18 saved states matched the verified reference.",
    limit: "Including checkpoint recovery, the new schedule took 1.13% longer on the same known composite. The search estimate uses the 142-round schedule.",
    evidence: "longer-trial-of-the-130-round-schedule", related: "short-trial", link: "Compare the short trial",
  },
  {
    id: "screen-depth", date: "2026-12-22", kind: "Modeled",
    label: "Screening depth", value: "14 options",
    headline: "When does a shallower screen pay off?",
    metric: "1.65%", unit: "less mixed-step time at the first switch",
    chart: "Projected T4-years at the best of 14 screening depths",
    rows: [["Dec 22 rates", 93924, true], ["5% less mixed time", 89776], ["50% less mixed time", 52345], ["Free mixed intervals", 10707]],
    finding: "At the December 22 rates the model favors screening to 82.6875 bits. At 1.65% less time per eligible mixed step, it shifts to 82.625 bits. The shallower screen needs 1,197 more primary tests.",
    limit: "These scenarios vary the time for eligible mixed steps only. Even at zero cost for those steps, the model charges for plain squares, other intervals, screening, retries and verification.",
    evidence: "screening-depth-and-mixed-step-time", related: "current-cost", link: "See the current estimate",
  },
  {
    id: "short-trial", date: "2026-12-22", kind: "Measured",
    label: "130-round T4 trial", value: "10/12",
    headline: "Fewer rounds saved time in both phases",
    metric: "10/12", unit: "timing pairs won in each phase",
    chart: "GPU time saved per step against the 142-round schedule",
    rows: [["Squaring with occasional ×3", 3.731628, true], ["Plain squaring", 3.571603, true]],
    suffix: "%", precision: 2,
    finding: "The 130-round schedule saved 118 microseconds per mixed step and 112 per plain square on a known composite. It was faster on average in both run orders. All 36 state comparisons passed.",
    limit: "The longer follow-up on the same composite reversed the result. The 130-round schedule took 1.11% more GPU time on mixed steps.",
    evidence: "short-trial-of-the-130-round-schedule", related: "long-trial", link: "See the longer trial",
  },
  {
    id: "fewer-rounds", date: "2026-12-22", kind: "Validation",
    label: "Fewer GPU rounds", value: "142 → 130",
    headline: "The GPU synchronizes 12 fewer times per square",
    metric: "130", unit: "rounds per square, down from 142",
    chart: "Points where all 40 blocks synchronize per square",
    rows: [["Current schedule", 141], ["Revised schedule", 129, true]],
    finding: "Eight blocks handle an extra eight columns each. The revised schedule covers every column and carry in 130 rounds. All 92,274,688 values in the arithmetic replay matched.",
    limit: "The compiled code uses 2.33% fewer instructions in the model. The column passes touch 9.02% more 128-byte memory lines. The short T4 trial measured how these changes worked together.",
    evidence: "fewer-gpu-rounds", related: "column-timing", link: "See the previous GPU trial",
  },
  {
    id: "column-timing", date: "2026-12-22", kind: "Measured",
    label: "Column timing", value: "8/12 · 9/12",
    headline: "The timing advantage depended on run order",
    metric: "8/12", unit: "mixed timing pairs won on an NVIDIA T4",
    chart: "Wins in 12 paired timings", scale: 12,
    rows: [["Squaring with occasional ×3", 8, true], ["Plain squaring", 9, true], ["Required in each phase", 9]],
    finding: "Reusing memory addresses cut average GPU time by 0.88% on mixed steps and 1.39% on plain squares. All 36 checks on the known composite passed.",
    limit: "When the existing method ran first, the new one took 17 microseconds longer per mixed step. It fell one win short of the required nine, so the search estimate excludes this gain.",
    evidence: "column-timing", related: "column-exchanges", link: "Compare the earlier builds",
  },
  {
    id: "column-exchanges", date: "2026-12-22", kind: "Validation",
    label: "Column exchanges", value: "+9.17%",
    headline: "Address calculations outweighed the savings",
    metric: "9.17%", unit: "more instructions in the smaller of two builds",
    chart: "GPU instructions per group of 32 threads · both column passes",
    rows: [["Current method", 1232, true], ["Sign during multiplication", 1345], ["Sign after rounding", 1353]],
    finding: "Both versions removed 48 instructions that choose between values. The compiler then calculated 16 memory addresses separately in each direction. The smaller increase was 113 instructions overall.",
    limit: "Both versions matched all 92,274,688 values in the arithmetic check. The instruction counts come from compiled code. Neither version advanced to GPU timing.",
    evidence: "column-exchanges", related: "wide-layout", link: "Compare wider rows",
  },
  {
    id: "wide-layout", date: "2026-12-22", kind: "Validation",
    label: "Wider rows", value: "1 vs 2 lines",
    headline: "One memory line per column access",
    metric: "1", unit: "128-byte line per group of 32 threads",
    chart: "128-byte lines touched per square · column operations",
    rows: [["512 × 4,096", 5767168], ["256 × 8,192", 2883584, true]],
    finding: "In an offline check, widening the rows lets 32 GPU threads read adjacent values in one line. Both layouts still touch 11,534,336 smaller 32-byte sectors per square.",
    limit: "All 69,206,016 arithmetic checks passed. The column passes saved 239 instructions per group, but the middle stage added 316.5 on average and ran out of registers. We stopped before GPU timing.",
    evidence: "wider-rows", related: "paired-access", link: "See the preceding GPU test",
  },
  {
    id: "paired-access", date: "2026-12-22", kind: "Measured",
    label: "Paired memory access", value: "8/12",
    headline: "Reading two values at once missed the target",
    metric: "8/12", unit: "timing pairs won in each phase",
    chart: "Wins in 12 paired T4 timings", scale: 12,
    rows: [["Squaring with occasional ×3", 8, true], ["Plain squaring", 8, true], ["Required in each phase", 9]],
    finding: "Reading two values together cut average GPU time by 0.72% on mixed steps and 0.69% on plain squares. All 36 checks on the known composite passed.",
    limit: "Running the original method first nearly erased the advantage. Both phases fell short of the nine wins required to count a saving. The estimate still uses the earlier timings.",
    evidence: "paired-memory-access", related: "sustained", link: "See the sustained trials",
  },
  {
    id: "coverage", date: "2026-12-22", kind: "Modeled",
    label: "Revised schedule", value: "−109 yr",
    headline: "More of each test can use the faster code",
    metric: "109", unit: "projected T4-years saved at the same odds",
    chart: "Blocks eligible for faster arithmetic per test",
    rows: [["Previous schedule", 299], ["Revised minimum", 315, true], ["Revised maximum", 316, true]],
    finding: "We checked the phase lengths for 3,603,715 candidates. Each test can use the faster methods in 315 or 316 blocks of arithmetic between checkpoints. The number of primary tests stays at 1,582,313.",
    limit: "The compiler checks covered all 61 multipliers. The longer GPU timings came from one known composite. If the extra blocks see no speedup, the estimate returns to 94,033 T4-years.",
    evidence: "faster-arithmetic-in-more-blocks", related: "sustained", link: "See the longer trials",
  },
  {
    id: "sustained", date: "2026-12-22", kind: "Measured",
    label: "Sustained GPU trials", value: "12/12",
    headline: "Shared memory held its lead after restarts",
    metric: "12/12", unit: "timing pairs won across two T4 runs",
    chart: "GPU time saved on mixed steps",
    rows: [["First run", 1.947237, true], ["Reversed order", 2.198683, true]],
    suffix: "%", precision: 2,
    finding: "Both methods reached step 6,364 on the same known composite. Each run included three restarts. The second run reversed the timing order and matched all 18 saved states against the first run’s verified results.",
    limit: "Including checkpoint work, elapsed time fell 1.92% and 2.16%. The projection assumes the improvement carries over to other inputs and much longer runs.",
    evidence: "sustained-gpu-trials", related: "current-cost", link: "See the current estimate",
  },
  {
    id: "shared-memory", date: "2026-12-22", kind: "Measured",
    label: "Shared memory repeat", value: "24/24",
    headline: "Shared memory won every short trial",
    metric: "24/24", unit: "timing comparisons won",
    chart: "GPU time saved per step on a T4",
    rows: [["Squaring with occasional ×3", 5.027967, true], ["Plain squaring", 4.554479, true]],
    suffix: "%", precision: 2,
    finding: "After correcting the table layout, we reproduced the original control and repeated the test on another T4. Shared memory saved 159 microseconds per mixed step and 144 per plain square. All 36 output checks passed.",
    limit: "These short trials led to two longer comparisons with checkpoint recovery. The model uses the smaller savings from those longer runs.",
    evidence: "testing-shared-memory", related: "sustained", link: "See the longer trials",
  },
  {
    id: "screening", date: "2026-12-22", kind: "Measured",
    label: "Screening time", value: "−18.95%",
    headline: "A faster way to rule out candidates",
    metric: "18.95%", unit: "less time spent screening",
    chart: "Total time across two T4 trials · seconds",
    rows: [["Previous screen", 4.887309386], ["Six-product screen", 3.961236652, true]],
    precision: 3,
    finding: "The new method won all 64 paired timings across 32 synthetic windows of 4,194,304 positions each. Both methods recovered all 6,482 known hits in a separate 41-bit control.",
    limit: "Screening accounts for only part of the search. Most of the work goes into testing the candidates that survive.",
    evidence: "current-search-estimate", related: "current-cost", link: "See the modeled savings",
  },
  {
    id: "warm-start", date: "2026-12-22", kind: "Measured",
    label: "Warm-start repeat", value: "16/16",
    headline: "One call replaced 48 per interval",
    metric: "2.54%", unit: "less time on a 100,094,048-digit input",
    chart: "Elapsed time for 24,968 steps · seconds",
    rows: [["Previous method", 104.714], ["One call per interval", 102.059, true]],
    precision: 3,
    finding: "The new method reduced arithmetic corrections and grouped more work into each call. It won all 16 timing pairs on the same input. All 44 independent arithmetic checks passed.",
    limit: "The longest continuous check covered 4,780 steps. A full test on this input would need 332,504,890 steps.",
    evidence: "full-width-parity-checks", related: "parity", link: "See the parity method",
  },
  {
    id: "parity", date: "2026-12-21", kind: "Measured",
    label: "Parity checks", value: "−18.41%",
    headline: "Using parity to speed up squaring",
    metric: "18.41%", unit: "less time over equal step counts",
    chart: "Elapsed time for 18,726 steps · seconds",
    rows: [["Earlier method", 81.552], ["Using parity", 66.537, true]], precision: 3,
    finding: "Tracking whether each digit was odd or even reduced the work per square. The parity method ran on a 100,157,849-digit input. All 38 independent checks passed.",
    limit: "The two methods used different bases and exponents. The later warm-start trial tested both versions of its calculation on the same input.",
    evidence: "full-width-parity-checks", related: "warm-start", link: "See the warm-start repeat",
  },
  {
    id: "search-cost", date: "2026-12-21", kind: "Modeled",
    label: "Cooperative squaring", value: "−10.04%",
    headline: "Faster squaring cuts the projected cost",
    metric: "10.04%", unit: "less GPU time at the same odds",
    chart: "Work for a 50% chance · T4 GPU-years",
    rows: [["Matched baseline", 125908], ["Cooperative squaring", 113262, true]],
    finding: "The new GPU timings cut the estimate by 12,646 T4-years for the generalized Fermat search. Both estimates include screening, retries, proof and independent verification.",
    limit: "An earlier estimate using faster baseline timings was lower at 112,354 T4-years. The 10.04% saving applies only to this December 21 comparison.",
    evidence: "matched-search-cost", related: "gpu-replication", link: "See the measured timings",
  },
  {
    id: "gpu-replication", date: "2026-12-21", kind: "Measured",
    label: "GPU timing wins", value: "288/288",
    headline: "The speedup held on both inputs",
    metric: "288/288", unit: "timing comparisons won",
    chart: "Time saved per input · paired control",
    rows: [["100,251,899 digits", 15.442050, true], ["100,076,932 digits", 10.380433, true]],
    suffix: "%", precision: 2,
    finding: "GPU threads worked together to square each number. Across two separate T4 allocations, each method ran 9,360 scored steps. The new method beat the faster of two controls in every interval.",
    limit: "Timing drift stayed below the 2% limit on both inputs, reaching 0.38% and 1.57%. These runs measured short sequences of squares. A full primality test takes many more steps.",
    evidence: "matched-search-cost", related: "search-cost", link: "See the projected savings",
  },
  {
    id: "stability", date: "2026-12-21", kind: "Measured",
    label: "Pilot timing drift", value: "3.80%",
    headline: "The first speed test drifted too far",
    metric: "3.80%", unit: "drift between timing windows",
    chart: "Timing drift · lower is better",
    rows: [["Pre-set limit", 2], ["Pilot", 3.795364, true]], suffix: "%", precision: 2,
    finding: "Cooperative squaring won all 48 timing comparisons and used 8.44% less GPU time. The timing changed too much between the two halves of the run to accept that figure.",
    limit: "The follow-up used longer runs on two T4 allocations. The cost model uses those results alone.",
    evidence: "matched-search-cost", related: "gpu-replication", link: "See the repeat test",
  },
  {
    id: "sieve", date: "2026-12-21", kind: "Measured",
    label: "Sieve survivors", value: "+7,310",
    headline: "A simpler screen kept more candidates",
    metric: "7,310", unit: "more survivors at equal budget",
    chart: "Selections passing the next 64 prime checks",
    rows: [["Rank nearby shifts", 241397], ["Check 24 more primes", 248707, true]],
    scale: 255566,
    finding: "Both methods chose 255,566 of 1,024,462 candidates. Screening for more small factors also took 38% less CPU time than scoring nearby shifts, 0.0822 seconds versus 0.1319.",
    limit: "Survivors still need a primality test. A separate calculation reproduced the counts.",
    evidence: "candidate-selection", related: "binary-ranking", link: "Compare the first ranking test",
  },
  {
    id: "square-layout", date: "2026-12-20", kind: "Measured",
    label: "Time per square", value: "−41.64%",
    headline: "Moving less data sped up squaring",
    metric: "41.64%", unit: "less time per square in the pilot",
    chart: "GPU time saved · three matched comparisons",
    rows: [["Pilot", 41.6362, true], ["Repeat", 40.2668, true], ["Stress test", 41.5362, true]],
    suffix: "%", precision: 2,
    finding: "Rearranging the data and combining two operations cut one 100,000,022-digit square from 22.68 to 13.24 milliseconds on a T4. Two more inputs showed similar gains.",
    limit: "The new layout won all 30 paired visits. An independent calculation with GMP matched all 45 checkpoints. This percentage covers the squaring operation alone.",
    evidence: "full-size-squaring", related: "gpu-replication", link: "Compare the later GPU test",
  },
  {
    id: "mersenne", date: "2026-12-20", kind: "Modeled",
    label: "Mersenne estimate", value: "165,480 yr",
    headline: "How far can one T4 get in a year?",
    metric: "14", unit: "projected Mersenne tests per year",
    chart: "Ranking check · known Mersenne winners",
    rows: [["Historical winners", 12], ["Ranked in the first 14 guesses", 0, true]],
    finding: "At the measured step rate, the direct search projects 2,032,622 tests and 165,480 T4-years for a 50% discovery chance before confirmation. The ranking model missed every historical winner in its first 14 guesses.",
    limit: "The schedule extrapolates to larger inputs. The generalized Fermat estimate uses a different family of numbers and includes proof costs.",
    evidence: "search-estimates", related: "t4-baseline", link: "See the T4 benchmark",
  },
  {
    id: "deep-screen", date: "2026-12-19", kind: "Validation",
    label: "Passed both filters", value: "2 of 42",
    headline: "Two candidates passed both screens",
    metric: "2 of 42", unit: "positions passed both filters",
    chart: "Candidates remaining after each check",
    rows: [["Starting positions", 42], ["No small divisor found", 7], ["Selected signs", 2, true]],
    finding: "Trial division through 33,554,432 eliminated 35 positions. Two of the seven survivors also matched the selected sign pattern.",
    limit: "Both numbers still needed a primality decision at this stage. A shorter test agreed with all 360 small control cases.",
    evidence: "early-experiments", related: "sieve", link: "See the larger screening trial",
  },
  {
    id: "localization", date: "2026-12-18", kind: "Validation",
    label: "Successful replays", value: "2,160",
    headline: "A search rule located known primes",
    metric: "2,160", unit: "successful nonempty replays",
    chart: "Overlapping replays on labeled examples",
    rows: [["All replays", 3060], ["Sets containing a known prime", 2160], ["Prime located", 2160, true]],
    finding: "A rule for splitting the search range found a known prime in every retained set that contained one. The other 900 replays had empty sets.",
    limit: "The rule relied on exact answers about groups of candidates. Obtaining those answers cheaply for new numbers remained an open problem.",
    evidence: "early-experiments", related: "deep-screen", link: "See the next screening trial",
  },
  {
    id: "prediction", date: "2026-12-17", kind: "Validation",
    label: "Prediction retest", value: "28 primes",
    headline: "A promising prediction failed to repeat",
    metric: "28", unit: "primes in 384 new picks",
    chart: "Primes found vs. random expectation",
    rows: [["First batch · expected", 39.02], ["First batch · found", 48, true],
           ["Repeat · expected", 29.60], ["Repeat · found", 28, true]],
    finding: "The model ranked candidates by patterns in their binary digits. It found 48 primes in 383 picks in the first batch. On fresh data, the same rule fell below the random expectation of 29.6.",
    limit: "The search estimate stayed the same because the advantage failed to repeat.",
    evidence: "early-experiments", related: "binary-ranking", link: "See the first ranking test",
  },
  {
    id: "binary-ranking", date: "2026-12-16", kind: "Validation",
    label: "Ranking vs. sieve", value: "213 vs 317",
    headline: "Small factors beat the first predictor",
    metric: "104", unit: "more primes with a deeper sieve",
    chart: "Primes found in 882 tests per method",
    rows: [["Binary ranking", 213], ["One random draw", 227], ["Screen through 997", 317, true]],
    finding: "A prediction model ranked small Proth numbers using six features. With the same budget of 882 tests on unseen data, checking more small factors found 317 primes.",
    limit: "The binary model found 213, close to the random expectation of 217.83. The trial used small numbers with independently checked answers.",
    evidence: "early-experiments", related: "prediction", link: "See the prediction retest",
  },
  {
    id: "t4-baseline", date: "2026-12-16", kind: "Measured",
    label: "T4 update time", value: "6.735 ms",
    headline: "A benchmark for the direct search",
    metric: "6.735", unit: "milliseconds per checked update",
    chart: "Three fastest plans · seconds for 4,096 steps",
    rows: [["Original 9M", 27.585, true], ["Parity 8M", 28.834], ["Reuse transforms", 29.159]],
    precision: 3,
    finding: "Five GPU configurations ran the same two intervals on an NVIDIA T4. The original plan won both intervals. All ten endpoint checks agreed with the CPU results.",
    limit: "The benchmark excludes setup, warmup and transfers. A full probable-prime test would take an estimated 25.9 days at this rate.",
    evidence: "t4-baseline", related: "mersenne", link: "See the Mersenne estimate",
  },
  {
    id: "t4-comparison", date: "2026-12-15", kind: "Measured",
    label: "T4 throughput", value: "3.50×",
    headline: "Two programs ran the same interval",
    metric: "3.50×", unit: "the throughput on a T4",
    chart: "Elapsed seconds · 2,048 checked steps",
    rows: [["cuFFT", 89.86], ["PRPLL CUDA", 25.70, true]], precision: 2,
    finding: "PRPLL CUDA completed the same work in 25.70 seconds. Both programs began at step 15,479, reached step 17,527 and matched independent Mac results.",
    limit: "This single interval includes startup, file access and verification. The next benchmark timed the updates separately.",
    evidence: "t4-baseline", related: "t4-baseline", link: "See the five-plan test",
  },
  {
    id: "candidate-screen", date: "2026-12-09", kind: "Validation",
    label: "Candidate shortlist", value: "295",
    headline: "A first shortlist near 100 million digits",
    metric: "295", unit: "candidates left for testing",
    chart: "Status of 2,409 Mersenne candidates on Dec 9",
    rows: [["Verified divisor", 1603], ["Other confirmed composite", 299],
           ["Unconfirmed composite report", 212], ["No known factor or test", 295, true]],
    finding: "An independent sieve reproduced the prime exponent lists in two ranges. The search selected the Mersenne number with exponent 332,268,407, which has 100,022,758 digits.",
    limit: "A prime exponent is necessary for a Mersenne prime. The number itself still needs a primality test.",
    evidence: "initial-search", related: "t4-comparison", link: "See the T4 comparison",
  },
  {
    id: "a100", date: "2026-12-09", kind: "Measured",
    label: "A100 throughput", value: "24.09×",
    headline: "Testing a larger candidate on an A100",
    metric: "24.09×", unit: "the Mac GPU step rate",
    chart: "Milliseconds per Lucas–Lehmer step",
    rows: [["M4 GPU", 56.211], ["NVIDIA A100", 2.3335, true]],
    finding: "The A100 reached step 24,000 on the Mersenne candidate with exponent 344,700,023. Five checkpoints through step 16,000 matched independent references.",
    limit: "The A100 average covers 15,948 steps. The Mac resumed the saved result through step 24,002. This was a partial run.",
    evidence: "initial-search", related: "candidate-screen", link: "See the candidate shortlist",
  },
];

const byId = id => document.getElementById(id);
const number = value => value.toLocaleString("en-US", { maximumFractionDigits: 4 });
const dateLabel = (date, year = false) => new Date(date + "T00:00:00Z").toLocaleDateString("en-US", {
  month: "short", day: "numeric", year: year ? "numeric" : undefined, timeZone: "UTC",
});

function add(parent, tag, text, className) {
  const element = document.createElement(tag);
  if (text !== undefined) element.textContent = text;
  if (className) element.className = className;
  parent.append(element);
  return element;
}

const list = byId("events");
const picker = byId("picker");
const links = milestones.map(item => {
  const link = add(add(list, "li"), "a", undefined, "event");
  link.href = "#" + item.id;
  link.dataset.kind = item.kind;
  const date = dateLabel(item.date);
  link.setAttribute("aria-label", [date, item.kind, item.label, item.value].join(", "));
  add(link, "time", date).dateTime = item.date;
  add(link, "i");
  add(link, "span", item.label);
  add(link, "b", item.value);
  add(picker, "option", date + " · " + item.label).value = item.id;
  return link;
});
byId("timeline-title").textContent = milestones.length + " milestones";
byId("range").textContent = dateLabel(milestones.at(-1).date) + " – " + dateLabel(milestones[0].date, true);

function leastFactor(value) {
  for (let factor = 2; factor * factor <= value; factor++) {
    if (value % factor === 0) return factor;
  }
  return value;
}

function drawMirrors(chart, item, square, key, sideCount) {
  const controls = add(chart, "div", undefined, "mirror-controls");
  chart.insertBefore(controls, square);
  const [flipColumns, flipRows] = ["Flip columns", "Flip rows"].map((name, index) => {
    const label = add(controls, "label");
    const box = add(label, "input");
    box.type = "checkbox";
    box.checked = index === 0;
    label.append(name);
    return box;
  });
  const matchLabel = add(key, "span", undefined, "match");
  const cells = [...square.querySelectorAll(".prime-row i")];
  const table = add(chart, "table", undefined, "mirror-values");
  table.setAttribute("aria-label", "Primes at each shared side position");
  const headers = table.createTHead().insertRow();
  for (const name of ["Original", "First panel", "Second panel"]) add(headers, "th", name);
  const body = table.createTBody();
  function update() {
    body.replaceChildren();
    cells.forEach((cell, index) => {
      const row = Math.floor(index / 13);
      const offset = index % 13 - 6;
      if (!offset || !cell.classList.contains("prime")) return;
      const original = item.center + (row - 6) * 30030 + offset;
      const sourceRow = flipRows.checked ? 12 - row : row;
      const sourceOffset = flipColumns.checked ? -offset : offset;
      const values = [original, ...item.mirrors.map(({ start, step }) => start + sourceRow * step + sourceOffset)];
      const factors = values.map(leastFactor);
      const match = values.every((value, i) => factors[i] === value);
      cell.classList.toggle("match", match);
      cell.title = values.map((value, i) => {
        const factor = factors[i];
        return number(value) + (factor === value ? " · prime" : " · divisible by " + factor);
      }).join("\n");
      if (match) {
        const line = body.insertRow();
        for (const value of values) line.insertCell().textContent = number(value);
      }
    });
    const count = body.rows.length;
    table.hidden = !count;
    byId("metric").textContent = count;
    byId("unit").textContent = count === 1 ? "side position prime in all three squares" : item.unit;
    key.children[1].textContent = (sideCount - count) + " other primes";
    matchLabel.textContent = count + (count === 1 ? " match" : " matches");
  }
  controls.onchange = update;
  update();
}

function drawPrimeSquare(chart, item) {
  for (const choice of byId("square-choices").children) {
    if (choice.hash === "#" + item.id) choice.setAttribute("aria-current", "true");
    else choice.removeAttribute("aria-current");
  }
  const square = add(chart, "div", undefined, "prime-square");
  square.classList.toggle("long-values", item.center >= 1e9);
  const counts = Array(13).fill(0);
  const columns = item.columns ?? [0];
  const paired = columns.length === 2;
  let marked = 0;
  for (let row = -6; row <= 6; row++) {
    const center = item.center + row * 30030;
    const line = add(square, "div", undefined, "prime-row");
    const inRun = Math.abs(row) <= (item.rowRadius ?? 6);
    const labels = [];
    for (let offset = -6; offset <= 6; offset++) {
      const value = center + offset;
      const factor = leastFactor(value);
      const prime = factor === value;
      if (prime) counts[offset + 6]++;
      const cell = add(line, "i", undefined, prime ? "prime" : "composite");
      cell.title = number(value) + (prime ? " · prime" : " · divisible by " + factor);
      cell.setAttribute("aria-hidden", "true");
      if (inRun && columns.includes(offset)) {
        cell.classList.add("marked");
        if (prime) marked++;
        else line.classList.add("gap");
      }
      if (columns.includes(offset)) {
        if (paired) labels.push((offset < 0 ? "Left " : "Right ") + cell.title);
        else labels.unshift("Center " + cell.title);
      }
      if (item.study === "lines" && value % 17 === 0 && [-6, -2, 4, 6].includes(offset)) {
        cell.classList.add("strike");
        labels.push(number(value) + " is a multiple of 17");
      }
    }
    line.setAttribute("role", "img");
    line.setAttribute("aria-label", labels.join(", "));
    add(line, "span", number(center + columns[0]));
  }
  const totals = add(square, "div", undefined, "column-counts");
  totals.setAttribute("role", "img");
  totals.setAttribute("aria-label", "Primes per column from left to right: " + counts.join(", "));
  counts.forEach((count, index) => {
    const label = add(totals, "b", count || "·");
    if (columns.includes(index - 6)) label.classList.add("marked");
  });
  add(totals, "span", "Per column");
  const others = counts.reduce((sum, count) => sum + count, 0) - marked;
  const key = add(chart, "div", undefined, "prime-key");
  add(key, "span", marked + (paired ? " in pairs" : " in the center"));
  if (others) add(key, "span", others + " other primes");
  if (item.mirrors) drawMirrors(chart, item, square, key, others);
}

function powerSums(values, length) {
  return Array.from({ length }, (_, i) =>
    values.reduce((sum, value) => sum + BigInt(value) ** BigInt(i + 1), 0n)
  );
}

function powerComparison(chart, length, label) {
  const totals = add(chart, "div", undefined, "power-totals");
  const labels = ["Sum", "Squares", "Cubes", "Fourth powers", "Fifth powers", "Sixth powers"];
  const rows = labels.slice(0, length).map(name => {
    const row = add(totals, "details");
    const summary = add(row, "summary", name);
    const verdict = add(summary, "span");
    const values = add(row, "dl");
    add(values, "dt", "Original");
    const target = add(values, "dd");
    add(values, "dt", label);
    const chosen = add(values, "dd");
    return { verdict, target, chosen };
  });
  function compare(original, sums) {
    rows.forEach(({ verdict, target, chosen }, i) => {
      const same = original[i] === sums[i];
      verdict.textContent = same ? "Equal" : "Different";
      verdict.classList.toggle("equal", same);
      target.textContent = number(original[i]);
      chosen.textContent = number(sums[i]);
    });
  }
  return { totals, compare };
}

const savedLine = Array.from({ length: 13 }, (_, i) => 14933623 + 30030 * i);

// All compared lines are coprime to the step. A square root exists precisely
// when every distinct prime divisor of the row passes Euler's criterion.
function squareObstruction(value, modulus) {
  let remaining = modulus;
  while (remaining > 1) {
    const prime = leastFactor(remaining);
    const p = BigInt(prime);
    let power = BigInt(value) % p;
    let result = 1n;
    for (let k = (prime - 1) / 2; k; k = Math.floor(k / 2)) {
      if (k % 2) result = result * power % p;
      power = power * power % p;
    }
    if (result !== 1n) return prime;
    do { remaining /= prime; } while (remaining % prime === 0);
  }
  return null;
}

function drawSquareClues(chart) {
  const original = savedLine[0];
  const earlier = 670239727;
  const repeat = 935483407;
  const term = (i, start = original) => savedLine[i - 1] + start - original;
  // Row, column, a square root on the original line, rival if hidden.
  const clues = [
    [1, 12, 12651719, 718903],
    [2, 9, 10503084, 139300327],
    [3, 1, 13494939, 1721383],
    [3, 10, 14630338, 330223],
    [4, 1, 9707553, 258943],
    [4, 5, 505181, 15652927],
    [5, 10, 13288309, 18066247],
    [6, 13, 2733858, 499183],
    [7, 2, 1893416, 10947583],
    [7, 4, 13886525, 27600247],
    [8, 9, 879498, 4339663],
    [9, 12, 1336655, 5275087],
    [10, 3, 1206680, 65802103],
    [10, 4, 7342151, 8236567],
    [11, 12, 6746650, 79687],
    [12, 13, 12015531, 2539183],
    [13, 5, 1457861, 10804447],
    [13, 6, 6448898, 765007],
  ];
  const study = add(chart, "div", undefined, "clue-study");
  const controls = add(study, "div", undefined, "clue-controls");
  const reset = add(controls, "button", "Original");
  const compare = add(controls, "button", "670M rival");
  const extend = add(controls, "button", "935M rival");
  const board = add(study, "div", undefined, "clue-board");
  board.setAttribute("role", "group");
  board.setAttribute("aria-label", "Square comparisons between the 13 positions");
  const summary = add(study, "p", undefined, "clue-summary");
  const detail = add(study, "p", undefined, "clue-detail");
  const values = [];
  const tiles = [];
  let hidden = null;

  function track(pair) {
    for (const tile of board.children) {
      const on = pair && (Number(tile.dataset.row) === pair[0] || Number(tile.dataset.col) === pair[1]);
      tile.classList.toggle("tracked", Boolean(on));
    }
  }

  for (let row = 0; row <= 13; row++) {
    for (let col = 0; col <= 13; col++) {
      const clue = clues.find(([r, c]) => r === row && c === col);
      const tile = add(board, clue ? "button" : "span");
      tile.dataset.row = row;
      tile.dataset.col = col;
      if (!row || !col) {
        tile.className = "clue-axis";
        tile.textContent = row || col || "";
        continue;
      }
      tile.className = "clue-cell";
      if (row === col) {
        tile.classList.add("diagonal");
        continue;
      }
      tile.onmouseenter = () => track([row, col]);
      if (squareObstruction(term(col), term(row))) continue;
      tile.classList.add("positive");
      tiles.push({ tile, row, col, clue });
      if (clue) {
        tile.setAttribute("aria-label", "Hide clue at row " + row + ", column " + col);
        tile.onclick = () => show(hidden === clue ? null : clue);
        tile.onfocus = () => track(clue);
        tile.onblur = () => track(hidden);
      }
    }
    const value = add(board, "span", undefined, "clue-value");
    value.dataset.row = row;
    values.push(value);
  }
  board.onmouseleave = () => track(hidden);

  function show(clue, start = clue ? clue[3] : original) {
    hidden = clue;
    reset.setAttribute("aria-pressed", start === original);
    compare.setAttribute("aria-pressed", start === earlier);
    extend.setAttribute("aria-pressed", start === repeat);
    values[0].textContent = start === original ? "Original" : "Rival";
    let primes = 0;
    for (let i = 1; i <= 13; i++) {
      const value = term(i, start);
      const divisor = leastFactor(value);
      const prime = divisor === value;
      if (prime) primes++;
      values[i].textContent = number(value);
      values[i].classList.toggle("composite", !prime);
      values[i].title = prime ? "Prime" : "Divisible by " + number(divisor);
    }
    let misses = 0;
    let matched = 0;
    for (const entry of tiles) {
      const { tile, row, col } = entry;
      const factor = squareObstruction(term(col, start), term(row, start));
      if (factor) misses++;
      tile.classList.toggle("miss", Boolean(factor));
      tile.title = "Row " + row + ", column " + col +
        (factor ? " · No square root modulo " + number(factor) : " · Square");
      if (entry.clue) {
        tile.setAttribute("aria-pressed", entry.clue === hidden);
        if (!factor && entry.clue !== hidden) matched++;
      }
    }
    byId("metric").textContent = String(matched);
    byId("unit").textContent = start === original
      ? "square comparisons identify one line"
      : "selected comparisons match both lines";
    summary.textContent = "Start " + number(start) + " · " + primes + " primes · " +
      (tiles.length - misses) + " of " + tiles.length + " dots match";
    if (clue) {
      const [r, c, root] = clue;
      const divisor = squareObstruction(term(c, start), term(r, start));
      detail.textContent = "Row " + r + ", column " + c + " · " + number(root) + "² ≡ " +
        number(term(c)) + " (mod " + number(term(r)) + "). On the rival, " + number(divisor) +
        " divides " + number(term(r, start)) + " and the column has no square root modulo " +
        number(divisor) + ". Select the same cell to restore it.";
    } else if (start === earlier) {
      detail.textContent = "This line passed the first list. Two of the five new clues rule it out. Look for the gold squares in column 1, rows 3 and 4.";
    } else if (start === repeat) {
      detail.textContent = "The first rival matches all 18 clues. Gold crosses mark the other " +
        misses + " square comparisons it fails.";
    } else {
      detail.textContent = "Each row adds 30,030. Try row 2, column 9. Hiding it admits a line that matches all 86 other dots.";
    }
    track(clue);
  }
  reset.onclick = () => show(null);
  compare.onclick = () => show(null, earlier);
  extend.onclick = () => show(null, repeat);
  show(null);
}

function drawCenterPrime(chart) {
  const sums = [0n];
  const byDigits = { 5: new Map(), 6: new Map() };
  for (const prime of savedLine) {
    const cube = BigInt(prime) ** 3n;
    const size = sums.length;
    for (let i = 0; i < size; i++) sums.push(sums[i] + cube);
  }
  function suffix(mask, length) {
    return sums[mask].toString().padStart(length, "0").slice(-length);
  }
  sums.forEach((_, mask) => {
    for (const length of [5, 6]) {
      const key = suffix(mask, length);
      const table = byDigits[length];
      if (!table.has(key)) table.set(key, []);
      table.get(key).push(mask);
    }
  });

  const panel = add(chart, "div", undefined, "center-study");
  const examples = add(panel, "div", undefined, "center-examples");
  const entry = add(panel, "div", undefined, "center-entry");
  const digits = add(entry, "select");
  digits.id = "digits";
  digits.setAttribute("aria-label", "Digits to match");
  for (const n of [6, 5]) add(digits, "option", "Last " + n + " digits").value = n;
  const ending = add(entry, "input");
  ending.id = "ending";
  ending.inputMode = "numeric";
  ending.autocomplete = "off";
  ending.setAttribute("aria-label", "Ending of the sum of cubes");
  const verdict = add(panel, "p", undefined, "center-verdict");
  const board = add(panel, "div", undefined, "center-board");
  const head = add(board, "div", undefined, "center-head");
  add(head, "span", "Pick");
  add(head, "span", "Row");
  add(head, "span", "Prime");
  const columns = add(head, "span", undefined, "match-strip");
  const rows = savedLine.map((prime, i) => {
    const row = add(board, "label", undefined, i === 6 ? "middle" : "");
    const pick = add(row, "input");
    pick.type = "checkbox";
    pick.setAttribute("aria-label", "Row " + (i + 1) + ", " + number(prime));
    pick.onchange = () => showSelection(selected());
    add(row, "span", i + 1);
    add(row, "span", number(prime));
    const strip = add(row, "span", undefined, "match-strip");
    return { pick, strip };
  });
  const total = add(panel, "p", undefined, "center-total");
  add(panel, "p", "Each column shows a matching subset. Gold marks the primes shared across columns.", "swap-info");

  function selected() {
    return rows.reduce((mask, { pick }, i) => pick.checked ? mask | (1 << i) : mask, 0);
  }
  function showMatches(mask) {
    const matches = byDigits[digits.value].get(ending.value) || [];
    const present = matches.filter(m => m & (1 << 6)).length;
    const complete = ending.value.length === Number(digits.value);
    let message = complete ? "No subset ends in these digits" : "Enter " + digits.value + " digits";
    if (matches.length) {
      if (present === 0) message = "Center absent";
      else if (present === matches.length) message = "Center present";
      else message = "Center undecided";
      message += matches.length === 1 ? " · 1 match" : " · " + matches.length + " matches";
    }
    verdict.textContent = message;
    columns.replaceChildren();
    const ordered = matches.includes(mask) ? [mask, ...matches.filter(m => m !== mask)] : matches;
    const chosen = ordered[0] ?? 0;
    ordered.forEach((_, j) => add(columns, "span", "ABCD"[j]));
    rows.forEach(({ pick, strip }, i) => {
      const bit = 1 << i;
      pick.checked = Boolean(chosen & bit);
      strip.replaceChildren();
      const shared = ordered.length > 1 && ordered.every(m => m & bit);
      ordered.forEach((m, j) => {
        const on = Boolean(m & bit);
        const mark = add(strip, "span", on ? "●" : "·", "match-bit");
        mark.dataset.state = on ? "on" : "off";
        mark.classList.toggle("shared", shared);
        mark.setAttribute("aria-label", "ABCD"[j] + (on ? " present" : " absent"));
      });
    });
    total.textContent = matches.length ? "Cube sum of A  " + number(sums[chosen]) : "";
  }
  function showSelection(mask) {
    ending.maxLength = Number(digits.value);
    ending.value = suffix(mask, ending.maxLength);
    showMatches(mask);
  }
  function example(length, indices) {
    digits.value = length;
    showSelection(indices.reduce((mask, i) => mask | (1 << (i - 1)), 0));
  }
  const first = () => example(6, [1, 5, 8, 12]);
  add(examples, "button", "First split").onclick = first;
  add(examples, "button", "Shift one row").onclick = () => example(6, [2, 6, 9, 13]);
  add(examples, "button", "Five-digit tie").onclick = () => example(5, [2, 3, 7, 9]);
  ending.oninput = () => {
    ending.value = ending.value.replace(/[^0-9]/g, "");
    showMatches(selected());
  };
  digits.onchange = () => showSelection(selected());
  first();
}

// Each record gives the one-based rows removed and the sorted primes
// inserted. Match the two sorted lists to minimize the largest move.
const threeSumSwaps = [
  [[4, 5, 6, 8, 9, 10], [15020143, 15069493, 15070333, 15157273, 15158113, 15207463]],
  [[5, 6, 7, 10, 11, 12], [15040303, 15100993, 15122623, 15195073, 15216703, 15277393]],
  [[1, 2, 3, 4, 5, 6], [14930893, 14980453, 14980663, 15015523, 15072223, 15072433]],
  [[2, 3, 5, 10, 12, 13], [14968273, 14979823, 15072223, 15185413, 15277813, 15289363]],
  [[2, 4, 5, 8, 9, 10], [14968273, 15007543, 15072223, 15129973, 15185413, 15199273]],
  [[4, 5, 6, 7, 8, 9], [15016363, 15074953, 15075793, 15121783, 15122623, 15181213]],
  [[2, 4, 6, 7, 9, 11], [14980033, 14999143, 15077893, 15132283, 15174493, 15228883]],
  [[5, 7, 8, 9, 10, 12], [15075163, 15081043, 15143203, 15174493, 15236653, 15242533]],
  [[4, 5, 6, 9, 10, 11], [15001873, 15091543, 15094063, 15163573, 15166093, 15255763]],
  [[1, 2, 5, 6, 9, 10], [14917873, 15010273, 15010903, 15126613, 15127243, 15219643]],
  [[3, 4, 5, 9, 10, 11], [14991793, 15007963, 15105823, 15121783, 15219643, 15235813]],
  [[2, 4, 5, 11, 12, 13], [14967223, 14982553, 15149503, 15181213, 15219643, 15332833]],
  [[1, 2, 3, 11, 12, 13], [14874403, 15003973, 15105823, 15121783, 15223633, 15353203]],
  [[1, 3, 5, 7, 9, 11, 12], [14930263, 14998303, 15059203, 15103723, 15181843, 15223633, 15269623]],
  [[1, 2, 4, 5, 6, 7, 8], [14936563, 14957353, 15034633, 15051853, 15072223, 15122623, 15140893]],
  [[1, 2, 4, 5, 7, 8, 11], [14930263, 14965543, 15029383, 15051853, 15122623, 15129973, 15236653]],
  [[5, 6, 7, 9, 10, 11, 12], [15040303, 15098053, 15129973, 15165673, 15196543, 15219643, 15276763]],
  [[2, 3, 5, 10, 11, 12, 13], [14969323, 14989063, 15051013, 15195073, 15252823, 15272773, 15276763]],
  [[2, 3, 4, 7, 10, 11, 12], [14979823, 14994313, 14999143, 15118633, 15217753, 15230353, 15256603]],
  [[2, 5, 8, 9, 10, 11, 13], [14957353, 15081043, 15118633, 15177223, 15190033, 15253243, 15289363]],
  [[2, 6, 7, 8, 9, 10, 13], [14974783, 15051853, 15124093, 15155383, 15157273, 15236653, 15276763]],
  [[3, 4, 5, 8, 9, 12, 13], [14985283, 15016363, 15083983, 15132283, 15185413, 15230353, 15313093]],
  [[1, 3, 6, 8, 10, 11, 13], [14943703, 14971213, 15100153, 15181843, 15185413, 15196543, 15307843]],
  [[2, 3, 5, 6, 7, 8, 11], [14954833, 15010903, 15072223, 15074953, 15075793, 15168823, 15228883]],
  [[1, 6, 7, 8, 9, 11, 12], [14943703, 15048073, 15105823, 15186883, 15199273, 15207253, 15255763]],
  [[1, 4, 5, 8, 9, 12, 13], [14918083, 15051013, 15083983, 15099943, 15185413, 15230353, 15317923]],
  [[3, 4, 7, 8, 10, 11, 12], [14974783, 15051853, 15124093, 15155383, 15157273, 15236653, 15276763]],
  [[4, 5, 6, 8, 9, 12, 13], [15010903, 15051013, 15130393, 15132283, 15163573, 15235813, 15312883]],
  [[1, 2, 3, 8, 10, 11, 12], [14931523, 14944753, 15040933, 15099943, 15222373, 15244003, 15253033]],
  [[3, 6, 9, 10, 11, 12, 13], [14978563, 15136063, 15177013, 15177223, 15223633, 15231613, 15322963]],
  [[2, 5, 6, 8, 9, 11, 12], [14996203, 14998303, 15100993, 15132913, 15215023, 15222373, 15250933]],
  [[2, 3, 7, 8, 10, 11, 12], [14948113, 15046813, 15051853, 15180163, 15207883, 15212713, 15269203]],
  [[2, 3, 4, 9, 10, 11, 13], [14918083, 15051013, 15083983, 15099943, 15185413, 15230353, 15317923]],
  [[1, 2, 3, 6, 9, 12, 13], [14876503, 15014473, 15060043, 15093643, 15130393, 15184993, 15346483]],
  [[1, 4, 5, 6, 11, 12, 13], [14966383, 14979823, 15020143, 15163573, 15195073, 15256603, 15305113]],
  [[2, 3, 4, 10, 11, 12, 13], [14920603, 15006283, 15135853, 15152233, 15199273, 15216493, 15346063]],
];

function drawThreeSumSwaps(chart) {
  const line = savedLine;
  const step = line[1] - line[0];
  const original = powerSums(line, 4);
  const swaps = threeSumSwaps.map(([removed, inserted], index) => {
    const values = line.slice();
    removed.forEach((row, i) => { values[row - 1] = inserted[i]; });
    const maxMove = Math.max(...values.map((x, i) => Math.abs(x - line[i])));
    return { index, values, maxMove, size: removed.length };
  });
  const controls = add(chart, "div", undefined, "path-controls");
  const select = add(controls, "select");
  select.setAttribute("aria-label", "Prime swap");
  const previous = add(controls, "button", "←");
  const next = add(controls, "button", "→");
  previous.setAttribute("aria-label", "Previous swap");
  next.setAttribute("aria-label", "Next swap");
  const filters = add(chart, "div", undefined, "pin-filters");
  const label = add(filters, "label");
  const sameRow = add(label, "input");
  sameRow.type = "checkbox";
  label.append("Same row");
  label.title = "Keep each move below 15,015, half the distance between rows";
  const preset = add(filters, "button", "Try six pins");
  const clear = add(filters, "button", "Clear pins");
  const status = add(chart, "p", undefined, "swap-status");
  const board = add(chart, "div", undefined, "pin-board");
  const header = add(board, "div", undefined, "pin-head");
  for (const text of ["Pin", "Original", "Move", "New set"]) add(header, "span", text);
  const rows = line.map((x, i) => {
    const row = add(board, "label");
    const pin = add(row, "input");
    pin.type = "checkbox";
    pin.setAttribute("aria-label", "Keep row " + (i + 1) + ", " + number(x));
    pin.onchange = filter;
    add(row, "span", number(x), "original");
    const move = add(row, "span", undefined, "pin-move");
    const replacement = add(row, "span", undefined, "replacement");
    return { row, pin, move, replacement };
  });
  add(chart, "p", "Gold moves cross the 15,015 half-step. Mint moves stay in the same row.", "swap-info");
  const { compare } = powerComparison(chart, 4, "Selected set");

  function show() {
    const swap = swaps[select.value];
    const values = swap ? swap.values : line;
    const scale = Math.max(step / 2, swap?.maxMove || 0);
    rows.forEach(({ row, move, replacement }, i) => {
      const delta = values[i] - line[i];
      replacement.textContent = number(values[i]);
      row.classList.toggle("changed", delta !== 0);
      row.classList.toggle("crosses", Math.abs(delta) >= step / 2);
      move.textContent = delta ? (delta > 0 ? "+" : "−") + number(Math.abs(delta)) : "·";
      move.style.setProperty("--width", (50 * Math.abs(delta) / scale) + "%");
      move.style.setProperty("--start", (50 + 50 * Math.min(0, delta) / scale) + "%");
    });
    compare(original, powerSums(values, 4));
  }

  function filter() {
    const current = select.value;
    const count = rows.filter(({ pin }) => pin.checked).length;
    const matches = swaps.filter(({ values, maxMove }) =>
      (!sameRow.checked || maxMove < step / 2) &&
      rows.every(({ pin }, i) => !pin.checked || values[i] === line[i]));
    select.replaceChildren();
    for (const { index, size, maxMove } of matches) {
      const text = (index + 1) + ". Move " + size + " · ≤" + number(maxMove);
      add(select, "option", text).value = index;
    }
    if (matches.some(s => String(s.index) === current)) select.value = current;
    if (!matches.length) add(select, "option", "Original line").value = "";
    select.disabled = !matches.length;
    previous.disabled = next.disabled = matches.length < 2;
    clear.disabled = !count;
    const result = matches.length === 1 ? "1 alternative" : matches.length + " alternatives";
    const message = matches.length ? result : (count >= 6 ? "Only the original" : "No matching swaps");
    status.textContent = count + " pinned · " + message +
      (count < 6 ? " with 6 or 7 changes" : "") + (sameRow.checked ? " within rows" : "");
    show();
  }

  function cycle(direction) {
    const count = select.options.length;
    select.selectedIndex = (select.selectedIndex + direction + count) % count;
    show();
  }
  previous.onclick = () => cycle(-1);
  next.onclick = () => cycle(1);
  select.onchange = show;
  sameRow.onchange = filter;
  preset.onclick = () => {
    sameRow.checked = false;
    rows.forEach(({ pin }, i) => { pin.checked = i < 3 || i >= 10; });
    filter();
  };
  clear.onclick = () => {
    rows.forEach(({ pin }) => { pin.checked = false; });
    filter();
  };
  filter();
}

function fiveSumSwaps() {
  // Start, step, zero-based pivot, old distances in steps, new distances in integers.
  // In each triple the largest distance equals the sum of the smaller two.
  const lines = [
    [17746277, 6726720, 9, 1, 2, 3104640, 16040640],
    [14933623, 30030, 9, 1, 2, 13860, 71610],
    [4907417, 36156120, 5, 1, 2, 16687440, 86218440],
    [13613893, 5045040, 8, 1, 2, 7595280, 7817040],
    [14489177, 7777770, 7, 1, 2, 1519980, 19775910],
    [17727559, 12102090, 9, 1, 2, 14751660, 21984270],
    [19442993, 33213180, 5, 1, 4, 14391300, 144495120],
    [29655217, 34204170, 5, 1, 4, 52621800, 123661230],
    [52553287, 570570, 6, 1, 3, 1081080, 1291290],
    [60913409, 16126110, 4, 1, 2, 11164230, 35973630],
    [68861381, 6516510, 7, 1, 4, 16606590, 17867850],
    [82567777, 35375340, 6, 1, 4, 66449460, 118327440],
    [104785423, 28888860, 5, 1, 4, 15638700, 123871440],
    [117815669, 24174150, 5, 2, 3, 27361950, 88992750],
    [119180561, 27447420, 3, 1, 2, 20060040, 60480420],
    [139756879, 17927910, 5, 1, 2, 963270, 46943820],
    [166284761, 21681660, 7, 1, 2, 30810780, 35375340],
    [168458803, 15975960, 6, 1, 4, 3363360, 71471400],
    [173191091, 22912890, 5, 1, 3, 4834830, 80090010],
    [184434763, 15975960, 5, 1, 4, 3363360, 71471400],
    [201410707, 12942930, 5, 1, 4, 24890250, 42811230],
    [262165417, 16786770, 9, 1, 2, 5795790, 41231190],
  ];
  return lines.map(([first, step, pivot, a, b, u, v]) => {
    const center = first + pivot * step;
    const distances = [u, v, u + v];
    const swaps = [a, b, a + b].map((offset, i) => ({
      indexes: [pivot - offset, pivot + offset],
      values: [center - distances[i], center + distances[i]],
    }));
    return { first, step, center, swaps };
  });
}

function fourSumSwaps() {
  // One unit is a seventh of a step. Each old and new pair has the same sum.
  const pattern = [
    [[0, 8], [4, 52]],
    [[1, 4], [2, 33]],
    [[6, 7], [36, 55]],
  ];
  return [
    [466787267, 247206960, 4],
    [359459591, 260660400, 0],
    [14933623, 30030, 2],
  ].map(([first, step, shift]) => {
    const base = first + shift * step;
    const swaps = pattern.map(([rows, positions]) => ({
      indexes: rows.map(row => shift + row),
      values: positions.map(position => base + position * (step / 7)),
    }));
    return { first, step, swaps };
  });
}

function drawSwapPositions(plot, line, changed, unit) {
  plot.replaceChildren();
  for (const [label, entries, other] of [["Original", line, changed], ["Selected", changed, line]]) {
    add(plot, "span", label);
    const track = add(plot, "div");
    track.setAttribute("role", "img");
    const ordered = entries.slice().sort((a, b) => a - b);
    track.setAttribute("aria-label", label + " positions: " + ordered.join(", "));
    for (const value of ordered) {
      const tick = add(track, "i");
      tick.style.gridColumn = 1 + (value - line[0]) / unit;
      tick.title = number(value);
      if (!other.includes(value)) tick.classList.add("moved");
      if (leastFactor(value) !== value) tick.classList.add("composite");
    }
  }
}

function drawPrimeSwaps(chart, fourSums) {
  const lines = fourSums ? fourSumSwaps() : fiveSumSwaps();
  const controls = add(chart, "div", undefined, "path-controls");
  const select = add(controls, "select");
  select.setAttribute("aria-label", "Line starting at");
  for (const { first } of lines) {
    const label = first === 14933623 ? "Original · " : "Start · ";
    add(select, "option", label + number(first)).value = first;
  }
  const info = add(chart, "p", undefined, "swap-info");
  const plot = fourSums && add(chart, "div", undefined, "swap-positions");
  const table = add(chart, "div", undefined, "swap-table");
  const status = add(chart, "p", undefined, "swap-status");
  const { compare } = powerComparison(chart, 6, "With selected swaps");
  function choose() {
    const { first, step, center, swaps } = lines[select.selectedIndex];
    const line = Array.from({ length: 13 }, (_, i) => first + i * step);
    const original = powerSums(line, 6);
    info.textContent = "Step " + number(step) + (fourSums
      ? " · Last " + number(line[12]) : " · Mirror point " + number(center));
    table.replaceChildren();
    const header = add(table, "div", undefined, "swap-head");
    for (const name of ["Swap", "Original pair", "New pair"]) add(header, "span", name);
    const pairs = swaps.map(({ indexes, values }, i) => {
      const row = add(table, "label");
      const box = add(row, "input");
      box.type = "checkbox";
      box.checked = true;
      box.setAttribute("aria-label", "Swap pair " + (i + 1));
      const before = add(row, "span");
      const after = add(row, "span");
      for (const j of indexes) add(before, "span", number(line[j]));
      for (const value of values) {
        const cell = add(after, "span", number(value));
        const factor = leastFactor(value);
        if (factor !== value) {
          cell.className = "composite";
          cell.title = number(value) + " = " + factor + " × " + number(value / factor);
        }
      }
      box.onchange = update;
      return { box, indexes, values };
    });
    function update() {
      const changed = line.slice();
      for (const { box, indexes, values } of pairs) {
        if (box.checked) indexes.forEach((index, i) => { changed[index] = values[i]; });
      }
      const count = changed.filter(x => leastFactor(x) === x).length;
      const moved = changed.filter((x, i) => x !== line[i]).length;
      if (plot) drawSwapPositions(plot, line, changed, step / 7);
      const divisor = fourSums ? "7 and 17" : "17";
      status.textContent = moved + " changed · " + count + " primes" +
        (table.querySelector(".composite") ? " · Crossed out = divisible by " + divisor : "");
      compare(original, powerSums(changed, 6));
    }
    update();
  }
  select.onchange = choose;
  for (const [name, arrow, direction] of [["Previous line", "←", -1], ["Next line", "→", 1]]) {
    const button = add(controls, "button", arrow);
    button.setAttribute("aria-label", name);
    button.onclick = () => {
      select.selectedIndex = (select.selectedIndex + direction + lines.length) % lines.length;
      choose();
    };
  }
  choose();
}

function drawPrimePaths(chart) {
  // Each row lists the prime in the original progression followed by
  // twelve other primes less than half a step away.
  const grid = [
    [14933623, 14933773, 14937379, 14936569, 14938303, 14934973, 14944879, 14936059, 14941183, 14941483, 14938489, 14943763, 14940787],
    [14963653, 14965087, 14954503, 14970139, 14955439, 14967133, 14951197, 14974117, 14973373, 14963953, 14965507, 14955043, 14965417],
    [14993683, 14984509, 14999917, 14982259, 15005689, 15004903, 14984227, 14984353, 14980453, 14995273, 14981077, 14993113, 14986507],
    [15023713, 15033247, 15027457, 15024847, 15018187, 15012103, 15032623, 15020077, 15020443, 15011803, 15023227, 15030973, 15015349],
    [15053743, 15054619, 15044149, 15057079, 15045889, 15043603, 15060343, 15053287, 15041713, 15044443, 15067609, 15047443, 15063757],
    [15083773, 15084109, 15090787, 15075397, 15085453, 15071593, 15086737, 15070999, 15082363, 15090073, 15076363, 15069493, 15074443],
    [15113803, 15115447, 15120187, 15111913, 15117457, 15121003, 15110437, 15117247, 15121903, 15111763, 15114523, 15111643, 15109099],
    [15143833, 15143497, 15136819, 15152209, 15137869, 15156013, 15140869, 15150703, 15136423, 15137533, 15150379, 15158113, 15158443],
    [15173863, 15169699, 15174109, 15170527, 15182347, 15184003, 15174193, 15176779, 15185893, 15187243, 15159997, 15180163, 15163849],
    [15203893, 15196003, 15200149, 15206413, 15209419, 15195703, 15191419, 15207529, 15207883, 15213763, 15204523, 15196633, 15212257],
    [15233923, 15243097, 15230653, 15243583, 15221917, 15235303, 15243379, 15243253, 15247153, 15232333, 15246529, 15240163, 15240523],
    [15263953, 15262519, 15273103, 15257467, 15272167, 15260473, 15276409, 15253489, 15254233, 15263653, 15262099, 15269053, 15262189],
    [15293983, 15293833, 15290227, 15291037, 15289303, 15292633, 15282727, 15291547, 15286423, 15286123, 15289117, 15283843, 15286819],
  ];
  const letters = "ABCDEFGHIJKLM";
  const columns = [...letters].map(letter => letter.repeat(13));
  const mixed = [
    "ABFFIJEBDMFLL", "AGCEACGMFDJIJ", "AHHHBDBKHEAMK", "AKADLCCIKDDCL", "AMALIILHAMEEK", "BALFGEKHGIAFE",
    "BBDKHCGLCHMHM", "BEEKECBICMJBH", "BFHLHGHIDBICG", "BGFKACBJJLELA", "CDBALAFILCKIA", "CFKEDCBCHJLKG",
    "CIDHBGMBDAKDA", "CJHFKJIIBCIBJ", "CMAECJEKKELKD", "DBCKEHEKBDJEE", "DHBIEGHDKABKF", "DJJGCMDDBBGCJ",
    "DKMBHMLKMHHMD", "DLEMMIHCKKBEM", "DMCHIDMMCMKHI", "EBBCHCDCMHIBC", "ECFILKAAJJFIE", "EEEFAAMDGAMJM",
    "EIHMLAADAHMKM", "ELGBHDFHIKADI", "FAAIAMKFLACAE", "FBBDLCCDBHEGL", "FFAHHKLBEDHDE", "FFKBHILFKIMDB",
    "FIHLJFAHIAJFF", "GADAGFIJBHLMA", "GAMMJCBDCLBKC", "GBBKHHCABHBFF", "GCFFFBJHBJGML", "GECMICGKFGBFH",
    "GEDCLGBHCMBHJ", "GHKKICMJHGBGE", "GJBKCJGDKMMMD", "GKKEBFEDICDDM", "GKMCEHFGDHDJD", "GLEMCLKFLKDML",
    "HLEMAALEJJCMI", "HMMAACBCMMKMJ", "IADLALKLHGKAM", "ICALFKFLGBJJB", "IECKCCECBCMLD", "IEJIBHFKFLMBI",
    "IIJFFMJAJDAJF", "IJILCIFKCBGME", "IJJIIKFAILACJ", "JEBAKFFKGBIBL", "JEJLBHKEGHDJE", "JGCKJGIJEFIAL",
    "JHMJFKCFEFFEL", "KAFFGFJGCFGGJ", "KBLBCHMKDMALK", "KEMHMEJKECLMG", "KFBKHGBJHFKBH", "LAGGJMGHELBAK",
    "LEMKBEHELHBHD", "LGCILGBJIFDLG", "LMMJHIIBGICLK", "MBLDFLBAIMFJJ", "MFIGICAJDMMDB", "MKKCGDLJLIDIB",
  ];
  const controls = add(chart, "div", undefined, "path-controls");
  const select = add(controls, "select");
  select.setAttribute("aria-label", "Choose a matching path");
  mixed.forEach((path, i) => {
    add(select, "option", "Mixed path " + (i + 1) + " of " + mixed.length).value = path;
  });
  columns.forEach((path, i) => {
    const label = i === 0 ? "Column A · original" : "Column " + letters[i];
    add(select, "option", label).value = path;
  });
  const manual = add(select, "option", "Custom path");
  manual.value = "";
  manual.disabled = true;
  const board = add(chart, "div", undefined, "path-board");
  const header = add(board, "div", undefined, "path-letters");
  const path = [...mixed[0]];
  const { totals, compare } = powerComparison(chart, 4, "Your path");
  const remainder = add(totals.lastElementChild, "p", undefined, "path-remainder");

  function choose(value) {
    path.splice(0, path.length, ...value);
    update();
  }
  function step(direction) {
    const count = select.options.length - 1;
    const index = select.value ? select.selectedIndex : (direction > 0 ? -1 : 0);
    choose(select.options[(index + direction + count) % count].value);
  }
  select.onchange = () => choose(select.value);
  for (const [name, arrow, direction] of [["Previous path", "←", -1], ["Next path", "→", 1]]) {
    const button = add(controls, "button", arrow);
    button.setAttribute("aria-label", name);
    button.onclick = () => step(direction);
  }
  columns.forEach((column, i) => {
    const button = add(header, "button", letters[i]);
    button.setAttribute("aria-label", i ? "Choose column " + letters[i] : "Choose original column A");
    button.onclick = () => choose(column);
  });
  add(header, "span", "Prime");
  const rows = grid.map((values, r) => {
    const row = add(board, "div", undefined, "path-row");
    row.setAttribute("role", "radiogroup");
    row.setAttribute("aria-label", "Row " + (r + 1));
    const buttons = values.map((prime, c) => {
      const button = add(row, "button");
      button.type = "button";
      button.title = letters[c] + (r + 1) + " · " + number(prime);
      button.setAttribute("role", "radio");
      button.setAttribute("aria-label", button.title);
      button.onclick = () => {
        path[r] = letters[c];
        update();
      };
      button.onkeydown = event => {
        const offset = { ArrowLeft: -1, ArrowRight: 1, ArrowUp: -1, ArrowDown: 1 }[event.key];
        if (!offset) return;
        event.preventDefault();
        const next = buttons[(c + offset + 13) % 13];
        next.click();
        next.focus();
      };
      return button;
    });
    return { buttons, label: add(row, "span") };
  });
  const original = powerSums(grid.map(row => row[0]), 4);
  function update() {
    const code = path.join("");
    select.value = columns.includes(code) || mixed.includes(code) ? code : "";
    const values = rows.map(({ buttons, label }, r) => {
      const col = letters.indexOf(path[r]);
      buttons.forEach((button, i) => {
        button.setAttribute("aria-checked", i === col);
        button.tabIndex = i === col ? 0 : -1;
        button.textContent = i === col ? path[r] : "";
      });
      label.textContent = number(grid[r][col]);
      return grid[r][col];
    });
    const sums = powerSums(values, 4);
    remainder.textContent = "Remainders after division by 7 · Original " + original[3] % 7n +
      " · Your path " + sums[3] % 7n;
    compare(original, sums);
    const matches = sums.filter((sum, i) => sum === original[i]).length;
    byId("metric").textContent = matches + "/4";
    byId("unit").textContent = matches === 1 ? "sum matches the original line" : "sums match the original line";
  }
  update();
}

function drawRankCrossing(chart) {
  // Each fit advances by a constant number of places in the prime list.
  // The offsets give the actual ranks relative to each column's middle prime.
  const examples = [
    {
      start: 14933623, shifted: [], middle: 977585, rankStep: 1815, valueStep: 1814,
      offsets: [-10881, -9069, -7256, -5446, -3617, -1828, 0, 1802, 3652, 5423, 7242, 9081, 10910],
    },
    {
      start: 280540567, shifted: [1, 3, 9, 11], middle: 15263189, rankStep: 1537, valueStep: 1538,
      offsets: [-9252, -7717, -6145, -4612, -3043, -1514, 0, 1543, 3089, 4631, 6180, 7686, 9192],
    },
  ];
  const control = add(chart, "label", undefined, "cross-toggle");
  const move = add(control, "input");
  move.type = "checkbox";
  control.append("Add 4 to row 4 on both lines");
  const board = add(chart, "div", undefined, "cross-board");
  add(board, "p", "Count by 30,030, then add 4 at each underlined position.", "cross-guide");
  const header = add(board, "div", undefined, "cross-line cross-head");
  add(header, "span", "#");
  add(header, "span", "Original");
  const axis = add(header, "span", undefined, "cross-axis");
  for (const label of ["−6", "Rank gap", "+6"]) add(axis, "span", label);
  add(header, "span", "New strip");

  const rankGaps = i => examples.map(e => (i - 6) * (e.rankStep - e.valueStep));
  const rows = Array.from({ length: 13 }, (_, i) => {
    const row = add(board, "button", undefined, "cross-line");
    add(row, "span", i + 1);
    add(row, "span", undefined, "cross-prime");
    const track = add(row, "span", undefined, "cross-track");
    track.setAttribute("aria-hidden", "true");
    const gaps = rankGaps(i);
    for (let gap = -6; gap <= 6; gap++) {
      const dot = add(track, "span");
      if (gap === gaps[0]) dot.classList.add("cross-original");
      if (gap === gaps[1]) dot.classList.add("cross-new");
    }
    add(row, "span", undefined, "cross-prime");
    row.onclick = () => inspect(i);
    return row;
  });
  const details = add(chart, "table", undefined, "cross-ranks");
  const note = add(chart, "p", undefined, "cross-note");

  function inspect(index) {
    rows.forEach((row, i) => row.setAttribute("aria-pressed", i === index));
    const actual = examples.map(e => e.middle + e.offsets[index] + Number(move.checked && index === 3));
    const byRank = examples.map(e => e.middle + (index - 6) * e.rankStep);
    const byValue = examples.map(e => e.middle + (index - 6) * e.valueStep);
    details.replaceChildren();
    const heading = add(details, "tr");
    for (const title of ["Row " + (index + 1), "Original", "New strip"]) add(heading, "th", title).scope = "col";
    for (const [label, ranks] of [["Actual rank", actual], ["Rank fit", byRank], ["Value fit", byValue]]) {
      const line = add(details, "tr");
      add(line, "th", label).scope = "row";
      ranks.forEach((rank, j) => {
        const match = ranks !== actual && rank === actual[j];
        add(line, "td", number(rank), match ? "cross-match" : "");
      });
    }
    if (index === 3) {
      note.textContent = move.checked
        ? "Both primes moved up one place to meet the rank fit. The two fits still cross on row 7."
        : "Both primes sit one place below the rank fit. Adding 4 takes each to the very next prime.";
    } else if (index === 6) {
      note.textContent = "Both fits pick 15,113,803 on the original line and 280,720,747 on the new strip.";
    } else {
      const gap = Math.abs(index - 6);
      note.textContent = "The two fits are " + gap + (gap === 1 ? " place" : " places") +
        " apart. The rank fit comes first on the " + (index < 6 ? "original line." : "new strip.");
    }
  }

  function update() {
    rows.forEach((row, i) => {
      const cells = row.querySelectorAll(".cross-prime");
      examples.forEach((example, j) => {
        const shifted = example.shifted.includes(i + 1) || (i === 3 && move.checked);
        cells[j].textContent = number(example.start + 30030 * i + (shifted ? 4 : 0));
        cells[j].classList.toggle("cross-shift", shifted);
      });
      row.setAttribute("aria-label", "Row " + (i + 1) + ", original " + cells[0].textContent +
        ", new strip " + cells[1].textContent + ", rank gaps " + rankGaps(i).join(" and "));
    });
  }
  move.onchange = () => {
    update();
    inspect(3);
  };
  update();
  inspect(6);
}

function drawChart(item) {
  byId("chart-title").textContent = item.chart;
  const chart = byId("chart");
  chart.replaceChildren();
  byId("square-choices").hidden = !item.center;
  if (item.catalog) {
    drawHeptagons(chart, item, location.hash.split("/")[1]);
    return;
  }
  if (item.id === "rank-crossing") {
    drawRankCrossing(chart);
    return;
  }
  if (item.id === "square-clues") {
    drawSquareClues(chart);
    return;
  }
  if (item.id === "center-prime") {
    drawCenterPrime(chart);
    return;
  }
  if (item.id === "three-sum-swaps") {
    drawThreeSumSwaps(chart);
    return;
  }
  if (item.id === "prime-swaps" || item.id === "four-sum-swaps") {
    drawPrimeSwaps(chart, item.id === "four-sum-swaps");
    return;
  }
  if (item.id === "prime-paths") {
    drawPrimePaths(chart);
    return;
  }
  if (item.center) {
    drawPrimeSquare(chart, item);
    return;
  }
  const max = item.scale || Math.max(...item.rows.map(row => row[1]));
  for (const [label, value, highlighted] of item.rows) {
    const row = add(chart, "div", undefined, "row");
    row.style.setProperty("--color", highlighted ? "var(--accent)" : "var(--blue)");
    add(row, "span", label);
    const displayValue = item.precision ? value.toFixed(item.precision) : number(value);
    add(row, "b", displayValue + (item.suffix || ""));
    const track = add(row, "div", undefined, "track");
    if (value) add(track, "div", undefined, "fill").style.width = (value / max * 100) + "%";
  }
}

function render() {
  const anchor = location.hash.split("/")[0];
  const index = Math.max(0, milestones.findIndex(item => "#" + item.id === anchor));
  const item = milestones[index];
  const sameStudy = item.catalog && links[index].hasAttribute("aria-current");
  const scroll = sameStudy ? byId("result").scrollTop : 0;
  links.forEach(link => link.removeAttribute("aria-current"));
  links[index].setAttribute("aria-current", "step");
  picker.value = item.id;
  byId("older").disabled = index === milestones.length - 1;
  byId("newer").disabled = index === 0;
  byId("result").dataset.kind = item.kind;
  byId("date").dateTime = item.date;
  byId("date").textContent = dateLabel(item.date, true);
  for (const name of ["kind", "headline", "metric", "unit", "finding", "limit"]) {
    byId(name).textContent = item[name];
  }
  drawChart(item);
  byId("source").href = item.catalog
    ? repository + "/blob/main/milestones/heptagons/README.md#" + item.id
    : item.source || resultsUrl + "#" + item.evidence;
  byId("source").textContent = "Results and method ↗";
  byId("related").href = item.study ? "../patterns/index.html#" + item.study : item.viewer || "#" + item.related;
  byId("trace-grid").hidden = item.study !== "lines";
  byId("squares").hidden = item.study !== "lines";
  byId("related").textContent = item.link + " →";
  byId("result").scrollTop = scroll;
  document.title = item.label + " · Search milestones · Prime Grid";
}

function showResult() {
  const result = byId("result");
  const rect = result.getBoundingClientRect();
  if (rect.top < 0 || rect.top > window.innerHeight / 2 || (rect.top > 32 && result.querySelector(".hg-board"))) {
    result.scrollIntoView({ block: "start" });
  }
}

window.addEventListener("hashchange", () => {
  render();
  showResult();
});
list.addEventListener("click", event => {
  if (event.target.closest("[aria-current]")) showResult();
});
byId("older").onclick = () => { location.hash = milestones[picker.selectedIndex + 1].id; };
byId("newer").onclick = () => { location.hash = milestones[picker.selectedIndex - 1].id; };
picker.onchange = () => { location.hash = picker.value; };
render();
if (byId("result").querySelector(".hg-board")) showResult();

const entryCount = records => records.reduce((sum, record) => sum + record.count, 0);

function drawActivity(records, snapshot) {
  const days = byId("days");
  const recent = records.slice(-6);
  const max = Math.max(...recent.map(record => record.count));
  byId("total").textContent = number(entryCount(records));
  byId("activity-title").textContent = snapshot ? "Ledger snapshot" : "Ledger entries";
  days.replaceChildren();
  for (const { date, count } of recent) {
    const link = add(days, "a", number(count), "day");
    link.href = indexUrl + "#" + date;
    link.title = dateLabel(date, true) + " · " + number(count) + " ledger entries";
    link.setAttribute("aria-label", link.title);
    add(link, "i").style.height = Math.max(3, 57 * count / max) + "px";
    add(link, "span", dateLabel(date));
  }
}

// Offline fallback from the ledger through entry 1,604. Each day links to the journal.
const activitySnapshot = [
  { date: "2026-12-16", count: 90 }, { date: "2026-12-17", count: 72 },
  { date: "2026-12-18", count: 109 }, { date: "2026-12-19", count: 235 },
  { date: "2026-12-20", count: 449 }, { date: "2026-12-21", count: 485 },
  { date: "2026-12-22", count: 104 }, { date: "2026-12-23", count: 60 },
];
drawActivity(activitySnapshot, true);

async function refreshActivity() {
  const response = await fetch("https://raw.githubusercontent.com/lucronn/prime-grid/main/research/README.md");
  if (!response.ok) return;
  const text = await response.text();
  const days = /^\| \[(\d{4}-\d\d-\d\d)\]\(INDEX\.md#[^)]+\) \| ([\d,]+) \|/gm;
  const records = Array.from(text.matchAll(days), match => ({
    date: match[1], count: Number(match[2].replaceAll(",", "")),
  })).reverse();
  const total = text.match(/\*\*([\d,]+) dated entries\*\*/);
  // GitHub can cache an older journal for several minutes after a deployment.
  const count = entryCount(records);
  if (!total || count !== Number(total[1].replaceAll(",", ""))) return;
  if (count >= entryCount(activitySnapshot)) drawActivity(records, false);
}

if (location.protocol === "https:" || location.protocol === "http:") {
  refreshActivity().catch(() => { /* Keep the labeled snapshot when GitHub is unavailable. */ });
}
