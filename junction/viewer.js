const map = document.querySelector("#map");
const matrix = document.querySelector("#matrix");
const pivot = 15143833;
const lines = [
  { id: "original", label: "Original", start: 14933623, step: 30030, count: 13, factor: 589 },
  { id: "A", label: "Line A", start: pivot, step: 363836195652930, count: 14, factor: 589 },
  { id: "B", label: "Line B", start: pivot, step: 445167407594910, count: 13, factor: 1201 }
];
const format = n => n.toLocaleString("en-US");

// Grid values and pair sums can exceed Number.MAX_SAFE_INTEGER.
function latticeValue(x, a, b) {
  return BigInt(lines[0].start) + BigInt(x)*BigInt(lines[0].step)
    + BigInt(a)*BigInt(lines[1].step) + BigInt(b)*BigInt(lines[2].step);
}

const marks = [];
let active;

function select(mark) {
  const {line, index, value} = mark;
  for (const point of marks) point.button.setAttribute("aria-pressed", point === mark);
  active = mark;
  let position = line.label + " · Prime " + (index + 1) + " of " + line.count;
  let formula = format(line.start) + " + " + index + " × " + format(line.step);
  if (value === pivot) {
    position = "Prime 8 on the original line";
    formula = "First prime on both A and B";
  }
  if (index === line.count) {
    position = line.label + " · Composite after " + line.count + " primes";
    formula = format(line.factor) + " × " + format(value / line.factor);
  }
  document.querySelector("#position").textContent = position;
  document.querySelector("#value").textContent = format(value);
  document.querySelector("#value").style.color = value === pivot ? "" : "var(--color)";
  document.querySelector("figcaption").className = line.id;
  document.querySelector("#formula").textContent = formula;
  checkStart(line.id === "original" && index < line.count ? index : 7);
}

for (const line of lines) {
  line.track = document.createElement("div");
  line.track.className = "track " + line.id;
  map.append(line.track);
}
for (const line of lines) {
  // Both long lines use the original eighth button as their first term.
  for (let index = line.id === "original" ? 0 : 1; index <= line.count; index++) {
    const value = line.start + line.step * index;
    const stop = index === line.count;
    const button = document.createElement("button");
    button.className = line.id;
    button.dataset.line = line.id;
    button.dataset.term = index + 1;
    button.dataset[stop ? "stop" : "prime"] = value;
    button.setAttribute("aria-label", line.label + ", term " + (index+1) + ", " + format(value)
      + (stop ? ", composite" : value === pivot ? ", shared prime" : ", prime"));
    if (!stop && (line.id === "original" || index === line.count - 1)) {
      const number = document.createElement("span");
      number.textContent = index + 1;
      button.append(number);
    }
    const mark = {line, index, value, button};
    marks.push(mark);
    button.onclick = () => {
      button.focus({preventScroll: true});
      select(mark);
    };
    map.append(button);
  }
}

function layout() {
  const w = map.clientWidth;
  const h = map.clientHeight;
  const start = [.036, .865];
  const center = [start[0] + 7*.071, start[1]];
  const ends = [[start[0] + 13*.071, start[1]], [.045, .07], [.955, .07]];
  const project = ([x,y]) => [x*w, y*h];
  lines.forEach((line, i) => {
    const [x,y] = project(i === 0 ? start : center);
    const [ex,ey] = project(ends[i]);
    const dx = ex - x;
    const dy = ey - y;
    Object.assign(line.track.style, {
      left: x + "px", top: (y-1) + "px",
      width: Math.hypot(dx,dy) + "px",
      transform: "rotate(" + Math.atan2(dy,dx) + "rad)"
    });
    for (const mark of marks.filter(p => p.line === line)) {
      mark.button.style.left = (x + mark.index * dx / line.count) + "px";
      mark.button.style.top = (y + mark.index * dy / line.count) + "px";
    }
  });
}

function move(delta, focus) {
  const pos = (marks.indexOf(active) + delta + marks.length) % marks.length;
  select(marks[pos]);
  if (focus) active.button.focus();
}
document.querySelector("#prev").onclick = () => move(-1, false);
document.querySelector("#next").onclick = () => move(1, false);
map.addEventListener("keydown", event => {
  if (event.key === "Home") {
    event.preventDefault();
    select(marks[7]);
    active.button.focus();
  } else if (["ArrowRight", "ArrowUp", "ArrowDown", "ArrowLeft"].includes(event.key)) {
    event.preventDefault();
    active = marks.find(mark => mark.button === event.target);
    move(["ArrowRight", "ArrowDown"].includes(event.key) ? 1 : -1, true);
  }
});

// Work modulo 17 on just the first 13 terms of each proposed progression.
function obstruction(start, step) {
  for (let j = 0; j < 13; j++) {
    if ((start + j*step) % 17 === 0) return j + 1;
  }
  return 0;
}
const labels = document.createElement("div");
labels.innerHTML = "<span>Start</span><span>A</span><span>B</span>";
matrix.append(labels);
const starts = marks.slice(0,13).map(({value}, index) => {
  const button = document.createElement("button");
  button.dataset.start = index + 1;
  button.append(index+1);
  const results = lines.slice(1).map(line => {
    const blocked = obstruction(value, line.step);
    const cell = document.createElement("span");
    cell.className = line.id + (blocked ? "" : " pass");
    cell.textContent = blocked ? "×" : "✓";
    button.append(cell);
    return blocked ? line.label + " hits a multiple of 17 at term " + blocked : line.label + " clears all 13";
  });
  const verdict = format(value) + " leaves remainder " + value % 17 + ". " + results.join(". ") + ".";
  button.setAttribute("aria-label", "Position " + (index+1) + ". " + verdict);
  button.onclick = () => select(marks[index]);
  matrix.append(button);
  return {button, verdict};
});

function checkStart(index) {
  starts.forEach(({button},i) => button.setAttribute("aria-pressed", i === index));
  document.querySelector("#verdict").textContent = starts[index].verdict;
}

new ResizeObserver(layout).observe(map);
select(marks[7]);
