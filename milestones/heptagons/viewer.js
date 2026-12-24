"use strict";

const heptagonStudies = [
  {
    id: "heptagon-ten", catalog: heptagonTen, tab: "10 primes",
    label: "Repeating heptagons", value: "10 × 4",
    headline: "Ten primes in the same positions four times",
    metric: "40", unit: "distinct primes across the four copies of the first pattern",
    chart: "Three steps from center · 37 cells",
    finding: "The first pattern repeats around 23,632,089, 52,116,699, 85,741,689 and 229,874,769. All four centers leave remainder 159 when divided by 210. Choose a copy to see the numbers change.",
    limit: "Across 1,073,086,553 complete placements, 163 held ten primes and none held more. Six of the 126 patterns occur at three or more centers in the same half. Overlapping windows and mirrored values can contribute more than one placement.",
    related: "heptagon-exceptions", link: "See the two exceptions",
  },
  {
    id: "heptagon-nine", catalog: heptagonNine, tab: "9 primes",
    label: "Nine-prime patterns", value: "8 copies",
    headline: "Four patterns repeat eight times each",
    metric: "620", unit: "nine-prime patterns with at least three copies",
    chart: "Three steps from center · 37 cells",
    finding: "Exactly nine positions are prime in 4,344 placements. Grouping them by the positions of all primes and composites gives 2,011 patterns. The four most frequent each use 72 different primes.",
    limit: "The archive includes single occurrences and pairs. Repeats require the same orientation in the same half, with no shared prime values among their copies.",
    related: "heptagon-ten", link: "Compare the densest patches",
  },
  {
    id: "heptagon-empty", catalog: heptagonEmpty, tab: "Empty",
    label: "Prime-free patches", value: "331 cells",
    headline: "Ten full rings without a prime",
    metric: "331", unit: "composites in each largest empty patch",
    chart: "Ten empty rings · First primes in ring 11",
    finding: "Eleven placements reach this size at eight distinct center values. Ten placements overlap near 403.7 million. The other is in the lower half around 452,222,701.",
    limit: "The faint outer ring shows where each empty patch ends. Every center has a prime in ring 11. Distances count moves on the staggered grid, so these composites need not be consecutive integers.",
    related: "heptagon-isolated", link: "See the isolated primes",
  },
  {
    id: "heptagon-isolated", catalog: heptagonIsolated, tab: "Isolated",
    label: "Most isolated primes", value: "9 rings",
    headline: "One prime surrounded by 270 composites",
    metric: "11", unit: "distinct primes with nine empty rings around them",
    chart: "Nine empty rings · Next primes in ring 10",
    finding: "Eight upper and seven lower placements reach nine rings. Four centers do it in both halves. The next prime is ten moves away in every example.",
    limit: "Each move follows one of the six nearest centers. Only full rings count. Use the outer primes to see where another ring would break the isolation.",
    related: "heptagon-empty", link: "Compare empty patches",
  },
  {
    id: "heptagon-exceptions", catalog: heptagonExceptions, tab: "Exceptions",
    label: "Remainder exceptions", value: "2 of 126",
    headline: "Two patterns allow a second remainder",
    metric: "2", unit: "exceptions among the 126 ten-prime patterns",
    chart: "Center remainders · Division by 210",
    finding: "For each set of ten offsets, try all 210 center remainders. Discard any that put a multiple of 2, 3, 5 or 7 at a required prime position. For 124 patterns only one remainder survives. Each of these two allows two.",
    limit: "Division by 7 explains the difference. Each exception leaves two choices modulo 7 and one each modulo 2, 3 and 5. Both patterns occur only once. Passing the four checks still leaves larger divisors to test.",
    related: "heptagon-ten", link: "See all ten-prime patterns",
  },
].map(item => ({ ...item, date: "2026-12-23", kind: "Measured" }));

// Twice the vertical screen offset is integral even in a staggered column.
// At column distance d, the longest vertical offset in ring r is 2r − d.
function heptagonCells(catalog, half, center) {
  const { width, radius } = catalog;
  const extent = radius === 3 ? radius : radius + 1;
  const sign = half === "upper" ? -1 : 1;
  const column = ((Math.floor(width / 2) + sign * (center - 1)) % width + width) % width;
  const cells = [];
  for (let dx = -extent; dx <= extent; dx++) {
    for (let dy = -extent; dy <= extent; dy++) {
      const vertical = 2 * dy + ((column + dx) & 1) - (column & 1);
      const ring = Math.max(Math.abs(dx), (Math.abs(dx) + Math.abs(vertical)) / 2);
      if (ring > extent) continue;
      const n = center + sign * (dx + dy * width);
      const factor = leastFactor(n);
      cells.push({ dx, dy, vertical, ring, n, prime: factor === n, factor });
    }
  }
  return cells.sort((a, b) => a.n - b.n);
}

function allowedRemainders(offsets) {
  const allowed = [];
  for (let r = 0; r < 210; r++) {
    if (offsets.every(d => [2, 3, 5, 7].every(p => (r + d) % p !== 0))) allowed.push(r);
  }
  return allowed;
}

function drawHeptagons(chart, item, key) {
  const { catalog } = item;
  const { groups, width, radius } = catalog;
  const code = (half, n) => (half === "upper" ? "U" : "L") + n;
  const url = (group, center = group.centers[0]) => "#" + item.id + "/" + code(group.half, center);
  const group = groups.find(g => g.centers.some(n => code(g.half, n) === key)) || groups[0];
  const { half, centers } = group;
  const center = centers.find(n => code(half, n) === key) || centers[0];
  const index = groups.indexOf(group);
  const cells = heptagonCells(catalog, half, center);
  const around = radius !== 3;
  const extent = around ? radius + 1 : radius;
  if (index && !around && catalog !== heptagonExceptions) {
    const copies = centers.length;
    byId("headline").textContent = catalog.primes + " primes in 37 cells";
    byId("metric").textContent = copies;
    byId("unit").textContent = (copies === 1 ? "placement" : "copies") + " in the " + half + " half";
    byId("finding").textContent = copies === 1
      ? "This arrangement occurs once in this half of the grid."
      : "These " + copies + " patches share the same layout of primes and composites. They contain " +
        copies * catalog.primes + " distinct primes.";
  }

  const tabs = add(chart, "div", undefined, "hg-tabs");
  for (const study of heptagonStudies) {
    const link = add(tabs, "a", study.tab);
    link.href = "#" + study.id;
    if (study === item) link.setAttribute("aria-current", "page");
  }

  const controls = add(chart, "div", undefined, "hg-controls");
  const noun = around ? "location" : "pattern";
  function step(label, delta) {
    const link = add(controls, "a", label);
    link.href = url(groups[(index + delta + groups.length) % groups.length]);
    link.setAttribute("aria-label", (delta < 0 ? "Previous " : "Next ") + noun);
  }
  step("‹", -1);
  const menu = add(controls, "select");
  menu.setAttribute("aria-label", "Choose a heptagon " + noun);
  for (const [i, g] of groups.entries()) {
    const count = g.centers.length;
    const copies = around ? "" : count + "× · ";
    const title = (i + 1) + "/" + groups.length + " · " + copies +
      (g.half === "upper" ? "↑ " : "↓ ") + number(g.centers[0]);
    add(menu, "option", title).value = url(g);
  }
  menu.selectedIndex = index;
  menu.onchange = () => { location.hash = menu.value; };
  step("›", 1);

  if (centers.length > 1) {
    const copies = add(chart, "div", undefined, "hg-copies");
    add(copies, "span", "Copy");
    for (const [i, n] of centers.entries()) {
      const link = add(copies, "a", String(i + 1));
      link.href = url(group, n);
      link.title = "Center " + number(n);
      if (n === center) link.setAttribute("aria-current", "true");
    }
  }

  const panel = add(chart, "div", undefined, "hg-panel");
  const board = add(panel, "div", undefined, "hg-board");
  board.setAttribute("role", "group");
  board.setAttribute("aria-label", "Heptagon patch around " + number(center));
  const detail = add(panel, "div", undefined, "hg-detail");
  add(detail, "span", half + " half · center");
  add(detail, "strong", number(center));
  const primes = cells.filter(cell => cell.prime);
  const primeList = add(detail, "div", undefined, "hg-primes");
  const selected = add(chart, "output", undefined, "hg-readout");
  const targets = new Map();
  let active;
  function inspect(cell) {
    if (active) for (const element of targets.get(active)) element.classList.remove("chosen");
    active = cell;
    for (const element of targets.get(cell)) element.classList.add("chosen");
    const result = cell.prime ? "Prime" : number(cell.factor) + " × " + number(cell.n / cell.factor);
    selected.textContent = (cell.ring ? "Ring " + cell.ring : "Center") + " · " + number(cell.n) + " · " + result;
  }
  for (const cell of cells) {
    const button = add(board, "button", undefined, "hg-cell");
    button.classList.toggle("prime", cell.prime);
    button.classList.toggle("origin", cell.ring === 0);
    button.classList.toggle("outside", cell.ring > radius);
    button.style.left = (50 + cell.dx * Math.sqrt(3) / 2 * 100 / (2 * extent + 1)) + "%";
    button.style.top = (50 + cell.vertical * 50 / (2 * extent + 1)) + "%";
    button.style.width = 98 / (2 * extent + 1) + "%";
    button.setAttribute("aria-label", number(cell.n) + (cell.prime ? " prime" : " composite"));
    const controls = [button];
    if (cell.prime) {
      const label = String(primes.indexOf(cell) + 1);
      if (!around) button.textContent = label;
      const row = add(primeList, "button");
      add(row, "b", around ? (cell.ring ? "R" + cell.ring : "C") : label);
      add(row, "span", number(cell.n));
      controls.push(row);
    }
    targets.set(cell, controls);
    button.tabIndex = cell.ring ? -1 : 0;
    for (const control of controls) {
      control.onclick = control.onfocus = () => inspect(cell);
      control.onpointerenter = event => { if (event.pointerType === "mouse") inspect(cell); };
    }
  }
  board.onkeydown = event => {
    if (!["ArrowLeft", "ArrowRight", "ArrowUp", "ArrowDown"].includes(event.key)) return;
    event.preventDefault();
    const dx = Number(event.key === "ArrowRight") - Number(event.key === "ArrowLeft");
    const dy = Number(event.key === "ArrowDown") - Number(event.key === "ArrowUp");
    const next = cells.find(c => c.dx === active.dx + dx && c.dy === active.dy + dy);
    if (next) targets.get(next)[0].focus({ preventScroll: true });
  };
  inspect(cells.find(c => !c.ring));
  const record = { study: item.id, date: item.date, width, half, center, radius,
    primeCount: catalog.primes, copies: centers, cells };
  if (around) {
    add(detail, "p", "White marks the center. Mint marks primes. The faint ring lies just outside the patch.");
  } else {
    const allowed = allowedRemainders(group.offsets);
    record.offsets = group.offsets;
    record.allowedMod210 = allowed;
    add(detail, "p", "Center mod 210 · " + center % 210 + "\nAllowed · " + allowed.join(" or "));
  }
  if (catalog === heptagonExceptions) {
    const table = add(chart, "table", undefined, "hg-seven");
    add(table, "caption", "How many of the ten positions would be divisible by 7?");
    const header = add(table, "tr");
    const blocked = add(table, "tr");
    add(header, "th", "Center mod 7").scope = "row";
    add(blocked, "th", "Blocked").scope = "row";
    record.blockedMod7 = [];
    for (let r = 0; r < 7; r++) {
      const count = group.offsets.filter(d => (d + r) % 7 === 0).length;
      record.blockedMod7.push(count);
      add(header, "th", r).scope = "col";
      add(blocked, "td", count).classList.toggle("allowed", count === 0);
    }
  }

  const actions = add(chart, "div", undefined, "hg-actions");
  const map = add(actions, "a", "Locate on pattern map →");
  const layer = around ? item.id.slice("heptagon-".length) : centers.length >= 3 ? "repeats" : "dense";
  map.href = "../map/index.html#layer=" + layer + "&center=" + code(half, center);
  const link = add(actions, "a", "Open center on grid →");
  link.href = "https://lucronn.github.io/prime-grid/?patch=" + code(half, center) + "&radius=" + extent;
  const save = add(actions, "a", "Download JSON");
  save.download = item.id + "-" + code(half, center) + ".json";
  save.href = "data:application/json;charset=utf-8," + encodeURIComponent(JSON.stringify(record, null, 2));
}
