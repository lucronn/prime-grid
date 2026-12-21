"use strict";

const repository = "https://github.com/lucronn/prime-grid";
const indexUrl = repository + "/blob/main/research/INDEX.md";
const resultsUrl = repository + "/blob/main/PROGRESS.md";

// Keep the reviewed comparisons independent of the live journal's activity counts.
// The optional third field in a chart row highlights the series under test.
const milestones = [
  {
    id: "search-cost", date: "2026-12-21", kind: "Modeled",
    label: "Projected search cost", value: "−10.04%",
    headline: "Faster squaring cuts the projected cost",
    metric: "10.04%", unit: "less GPU time at the same odds",
    chart: "Work for a 50% chance · T4 GPU-years",
    rows: [["Matched baseline", 125908], ["Cooperative squaring", 113262, true]],
    finding: "The new GPU timings cut the estimate by 12,646 T4-years for the generalized Fermat search. Both estimates include screening, retries, proof and independent verification.",
    limit: "An earlier estimate using faster baseline timings was lower at 112,354 T4-years. The 10.04% saving applies only to the matched comparison. The one-year goal remains open.",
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
byId("range").textContent = dateLabel(milestones.at(-1).date) + " – " + dateLabel(milestones[0].date, true);

function drawChart(item) {
  byId("chart-title").textContent = item.chart;
  const chart = byId("chart");
  chart.replaceChildren();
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
  const index = Math.max(0, milestones.findIndex(item => "#" + item.id === location.hash));
  const item = milestones[index];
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
  byId("source").href = resultsUrl + "#" + item.evidence;
  byId("source").textContent = "Results and method ↗";
  byId("related").href = "#" + item.related;
  byId("related").textContent = item.link + " →";
  document.title = item.label + " · Search milestones · Prime Grid";
}

function showResult() {
  const result = byId("result");
  const rect = result.getBoundingClientRect();
  if (rect.top < 0 || rect.top > window.innerHeight / 2) {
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

function drawActivity(records, snapshot) {
  const days = byId("days");
  const recent = records.slice(-6);
  const max = Math.max(...recent.map(record => record.count));
  const total = records.reduce((sum, record) => sum + record.count, 0);
  byId("total").textContent = number(total);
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

// Offline fallback from the public index at 6d92bae. Each day links to the journal.
drawActivity([
  { date: "2026-12-16", count: 90 }, { date: "2026-12-17", count: 72 },
  { date: "2026-12-18", count: 109 }, { date: "2026-12-19", count: 235 },
  { date: "2026-12-20", count: 449 }, { date: "2026-12-21", count: 227 },
], true);

async function refreshActivity() {
  const response = await fetch("https://raw.githubusercontent.com/lucronn/prime-grid/main/research/README.md");
  if (!response.ok) return;
  const text = await response.text();
  const days = /^\| \[(\d{4}-\d\d-\d\d)\]\(INDEX\.md#[^)]+\) \| ([\d,]+) \|/gm;
  const records = Array.from(text.matchAll(days), match => ({
    date: match[1], count: Number(match[2].replaceAll(",", "")),
  })).reverse();
  const total = text.match(/\*\*([\d,]+) dated entries\*\*/);
  if (total && records.length && records.reduce((sum, day) => sum + day.count, 0) === Number(total[1].replaceAll(",", ""))) {
    drawActivity(records, false);
  }
}

if (location.protocol === "https:" || location.protocol === "http:") {
  refreshActivity().catch(() => { /* Keep the labeled snapshot when GitHub is unavailable. */ });
}
