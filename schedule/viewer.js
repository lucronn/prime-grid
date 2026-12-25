"use strict";

const canvas = document.querySelector("canvas");
const context = canvas.getContext("2d");
const modes = document.querySelectorAll("[data-mode]");
const number = new Intl.NumberFormat("en-US");
const cuts = schedule.barriers;
const epochs = 142;
let mode = "early";
let selected = 3;

// Spread simultaneous values over the width of their iteration, in address order.
function layout(pairs) {
  const totals = Array(epochs).fill(0);
  for (const [input, output] of pairs) {
    totals[input]++;
    totals[output]++;
  }
  const positions = Array(epochs).fill(0);
  function position(t) {
    return t + (positions[t]++ + 0.5) / totals[t];
  }
  return pairs.map(([input, output], address) => ({
    input: position(input),
    carry: 7 + (address + 0.5) / 22,
    output: position(output)
  }));
}

const traces = { inputs: layout(schedule.inputs), early: layout(schedule.early) };

function crosses(path) {
  return path.input < cuts[selected] && path.output > cuts[selected];
}

function draw() {
  const width = canvas.clientWidth;
  const height = canvas.clientHeight;
  const scale = Math.min(3, window.devicePixelRatio || 1);
  canvas.width = Math.round(width * scale);
  canvas.height = Math.round(height * scale);
  context.scale(scale, scale);
  const dx = width / epochs;
  const middle = height / 2;

  function strand(x, y, next, end) {
    const bend = (end - y) * 0.5;
    context.beginPath();
    context.moveTo(x * dx, y);
    context.bezierCurveTo(x * dx, y + bend, next * dx, end - bend, next * dx, end);
    context.stroke();
  }

  context.lineWidth = 0.8;
  for (const highlight of [false, true]) {
    context.globalAlpha = Math.min(1, width / 880) * (highlight ? 0.43 : 0.085);
    for (const path of traces[mode]) {
      if (crosses(path) !== highlight) continue;
      context.strokeStyle = "#68e2da";
      strand(path.input, 0, path.carry, middle);
      context.strokeStyle = "#ad98ff";
      strand(path.carry, middle, path.output, height);
    }
  }

  context.globalAlpha = 1;
  for (const [index, cut] of cuts.entries()) {
    context.lineWidth = index === selected ? 1.8 : 1;
    context.strokeStyle = index === selected ? "#ffffff" : "#9bb4cf9e";
    context.setLineDash(index === selected ? [] : [3, 5]);
    context.beginPath();
    context.moveTo(cut * dx, 0);
    context.lineTo(cut * dx, height);
    context.stroke();
  }
}

const markers = cuts.map((cut, index) => {
  const button = document.createElement("button");
  button.textContent = index + 1;
  button.setAttribute("aria-label", "Barrier " + (index + 1) + " after iteration " + cut);
  button.style.setProperty("--position", (100 * cut / epochs) + "%");
  button.addEventListener("click", () => select(index));
  button.addEventListener("keydown", event => {
    if (!["ArrowLeft", "ArrowRight"].includes(event.key)) return;
    event.preventDefault();
    const step = event.key === "ArrowRight" ? 1 : -1;
    select(Math.max(0, Math.min(cuts.length - 1, index + step)));
    markers[selected].focus();
  });
  document.getElementById("markers").append(button);
  return button;
});

function select(index) {
  selected = index;
  markers.forEach((button, i) => button.setAttribute("aria-pressed", i === index));
  modes.forEach(button => button.setAttribute("aria-pressed", button.dataset.mode === mode));
  const current = traces[mode].filter(crosses);
  const pending = current.filter(path => path.carry > cuts[index]).length;
  document.getElementById("where").textContent =
    "Barrier " + (index + 1) + " · After iteration " + cuts[index];
  document.getElementById("split").textContent =
    number.format(pending) + " awaiting carry · " + number.format(current.length - pending) + " awaiting output";
  document.getElementById("original").textContent = number.format(traces.inputs.filter(crosses).length);
  document.getElementById("retimed").textContent = number.format(traces.early.filter(crosses).length);
  draw();
}

for (const button of modes) {
  button.addEventListener("click", () => {
    mode = button.dataset.mode;
    select(selected);
  });
}

function point(event) {
  const box = canvas.getBoundingClientRect();
  const epoch = epochs * (event.clientX - box.left) / box.width;
  let nearest = 0;
  cuts.forEach((cut, i) => {
    if (Math.abs(cut - epoch) < Math.abs(cuts[nearest] - epoch)) nearest = i;
  });
  if (nearest !== selected) select(nearest);
}

canvas.addEventListener("pointerdown", event => {
  canvas.setPointerCapture(event.pointerId);
  point(event);
});
canvas.addEventListener("pointermove", event => {
  if (canvas.hasPointerCapture(event.pointerId)) point(event);
});
new ResizeObserver(draw).observe(canvas);
select(selected);
