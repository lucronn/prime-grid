"use strict";

const $ = id => document.getElementById(id);
const canvas = $("grid");
const pen = canvas.getContext("2d", { alpha: false });
const columns = 10000;
const lengthInDigits = 100022758;
const rows = Math.ceil(lengthInDigits / columns);
const tileSize = 1000;
const maxZoom = 64;
const readZoom = 26;
const format = n => n.toLocaleString("en-US");
const clamp = (n, low, high) => Math.max(low, Math.min(high, n));
const colors = [
  "#12223a", "#263f64", "#385895", "#497cb8", "#32a5bd",
  "#44d8bc", "#a0e6a9", "#f7d675", "#fa974d", "#f26574",
];
const pixels = colors.map(hex => {
  const rgb = parseInt(hex.slice(1), 16);
  return new Uint32Array(new Uint8Array([rgb >> 16, rgb >> 8, rgb, 255]).buffer)[0];
});
function colorDigit(element, digit) {
  element.style.background = colors[digit];
  element.style.color = digit < 4 ? "#fff" : "#070f1c";
  element.textContent = digit;
}
for (let digit = 0; digit <= 9; digit++) {
  const swatch = document.createElement("span");
  colorDigit(swatch, digit);
  $("legend").append(swatch);
}
if (location.protocol === "file:") $("back").href = "../Explore%20Prime%20Grid.html";

// Coordinates refer to decimal places, starting at the upper left.
const view = { x: columns / 2, y: rows / 2, zoom: 0 };
let width, height, ratio, minimum, frame, motion;
let selected = 1;
const reducedMotion = matchMedia("(prefers-reduced-motion: reduce)");
function pointAt(index) {
  return { x: (index - 1) % columns + .5, y: Math.floor((index - 1) / columns) + .5 };
}
function world(x, y) {
  return { x: view.x + (x - width / 2) / view.zoom, y: view.y + (y - height / 2) / view.zoom };
}
function sampleStep() {
  return 2 ** clamp(Math.ceil(Math.log2(1 / (view.zoom * ratio))), 0, 4);
}
function positionAt(x, y) {
  const step = sampleStep();
  // Use the very same rounded tile edges as the rasterizer, even at Fit.
  function coordinate(pixel, start, extent) {
    const span = step * tileSize;
    const block = Math.floor((start + pixel / view.zoom) / span);
    const origin = clamp(block, 0, Math.ceil(extent / span) - 1) * span;
    const count = Math.min(tileSize, Math.ceil((extent - origin) / step));
    const left = Math.round((origin - start) * view.zoom * ratio);
    const right = Math.round((origin + count * step - start) * view.zoom * ratio);
    const offset = (Math.floor(pixel * ratio) + .5 - left) / (right - left);
    return origin + Math.floor(offset * count) * step;
  }
  const start = world(0, 0);
  const col = coordinate(x, start.x, columns), row = coordinate(y, start.y, rows);
  if (col < 0 || col >= columns || row < 0 || row >= rows) return 0;
  const index = row * columns + col + 1;
  return index <= lengthInDigits ? index : 0;
}
function constrain() {
  const mx = Math.min(columns / 2, (width / 2 - 10) / view.zoom);
  const my = Math.min(rows / 2, (height / 2 - 10) / view.zoom);
  view.x = clamp(view.x, mx, columns - mx);
  view.y = clamp(view.y, my, rows - my);
}
function refresh() {
  if (!frame) frame = requestAnimationFrame(render);
}

// Each static script contains one tile of decimal text. A classic script works
// over file:// as well as HTTP, including in browsers that block local fetch.
const tiles = new Map();
const pending = new Set();
const failed = new Set();
const needed = new Set();
function tileKey(step, col, row) {
  return step + "-" + col + "-" + row;
}
function registerTile(step, col, row, digits) {
  const key = tileKey(step, col, row);
  if (!needed.has(key)) return;
  const cols = Math.min(tileSize, Math.ceil(columns / step) - col * tileSize);
  tiles.set(key, { cols, digits, image: null });
}
function requireTile(step, col, row) {
  const key = tileKey(step, col, row);
  needed.add(key);
  return tiles.get(key);
}
function loadVisibleTiles() {
  for (const key of tiles.keys()) {
    if (tiles.size <= Math.max(12, needed.size)) break;
    if (!needed.has(key)) tiles.delete(key);
  }
  let missing = false, loading = false;
  for (const key of needed) {
    if (tiles.has(key)) continue;
    if (failed.has(key)) {
      missing = true;
      continue;
    }
    loading = true;
    if (pending.has(key) || pending.size >= 4) continue;
    pending.add(key);
    const script = document.createElement("script");
    script.src = "tiles/" + key + ".js";
    script.onload = script.onerror = () => {
      if (needed.has(key) && !tiles.has(key)) failed.add(key);
      pending.delete(key);
      script.remove();
      refresh();
    };
    document.head.append(script);
  }
  $("error").hidden = !missing;
  $("loading").textContent = loading ? "Loading digits…" : "";
}
$("retry").onclick = () => { failed.clear(); refresh(); };

function tileImage(tile) {
  if (tile.image) return tile.image;
  const image = document.createElement("canvas");
  image.width = tile.cols;
  image.height = Math.ceil(tile.digits.length / tile.cols);
  const context = image.getContext("2d");
  const data = context.createImageData(image.width, image.height);
  const buffer = new Uint32Array(data.data.buffer);
  for (let i = 0; i < tile.digits.length; i++) {
    buffer[i] = pixels[tile.digits.charCodeAt(i) - 48];
  }
  context.putImageData(data, 0, 0);
  tile.image = image;
  return image;
}
function readDigit(index) {
  const cell = pointAt(index);
  const x = Math.floor(cell.x), y = Math.floor(cell.y);
  const tile = requireTile(1, Math.floor(x / tileSize), Math.floor(y / tileSize));
  if (!tile) return "·";
  return tile.digits[y % tileSize * tile.cols + x % tileSize];
}

function readout() {
  const { x, y } = pointAt(selected);
  const digit = readDigit(selected);
  $("selection").textContent = "Digit " + format(selected);
  $("coords").textContent = "Row " + format(Math.ceil(y)) + " · Col " + format(Math.ceil(x));
  let before = "", after = "";
  for (let i = Math.max(1, selected - 10); i < selected; i++) before += readDigit(i);
  for (let i = selected + 1; i <= Math.min(lengthInDigits, selected + 10); i++) after += readDigit(i);
  $("before").textContent = before;
  $("after").textContent = after;
  if (digit === "·") {
    $("current").textContent = digit;
    $("current").removeAttribute("style");
  } else {
    colorDigit($("current"), Number(digit));
  }
}

function drawDigits() {
  const z = view.zoom;
  const start = world(0, 0);
  const left = Math.max(0, Math.floor(start.x)), top = Math.max(0, Math.floor(start.y));
  const right = Math.min(columns, Math.ceil(start.x + width / z));
  const bottom = Math.min(rows, Math.ceil(start.y + height / z));
  const step = sampleStep();
  const pitch = tileSize * step;
  const px = x => Math.round((x - start.x) * z * ratio);
  const py = y => Math.round((y - start.y) * z * ratio);
  const lastRow = bottom === rows ? Math.max(0, right - Math.max(left, lengthInDigits % columns)) : 0;
  const count = (right - left) * (bottom - top) - lastRow;
  $("count").textContent = format(count) + " digits in view";
  $("detail").textContent = step === 1 ? "One cell per digit" : "Sampled · " + step + " × " + step + " blocks";

  // Round neighboring edges to the same device pixel. No blended seams.
  pen.imageSmoothingEnabled = false;
  pen.fillStyle = "#040912";
  pen.fillRect(0, 0, canvas.width, canvas.height);
  pen.save();
  pen.beginPath();
  pen.rect(px(0), py(0), px(columns) - px(0), py(rows) - py(0));
  pen.clip();
  // Keep the overview available while the browser fetches a finer level.
  const preview = requireTile(16, 0, 0);
  if (preview && step < 16 && z < 1) {
    const image = tileImage(preview);
    pen.drawImage(image, px(0), py(0), px(image.width * 16) - px(0), py(image.height * 16) - py(0));
  }
  pen.font = "600 " + Math.round(clamp(z * .62, 10, 28) * ratio) + "px Plex, monospace";
  pen.textAlign = "center";
  pen.textBaseline = "middle";
  for (let row = Math.floor(top / pitch); row * pitch < bottom; row++) {
    for (let col = Math.floor(left / pitch); col * pitch < right; col++) {
      const tile = requireTile(step, col, row);
      if (!tile) continue;
      const x = col * pitch, y = row * pitch;
      const image = tileImage(tile);
      const w = px(x + image.width * step) - px(x);
      const h = py(y + image.height * step) - py(y);
      pen.drawImage(image, px(x), py(y), w, h);
      if (z < 14) continue;
      for (let j = Math.max(top, y); j < Math.min(bottom, y + image.height); j++) {
        for (let i = Math.max(left, x); i < Math.min(right, x + tile.cols); i++) {
          const digit = tile.digits[(j - y) * tile.cols + i - x];
          if (digit === undefined) break;
          pen.fillStyle = digit < 4 ? "#ffffff" : "#070f1c";
          pen.fillText(digit, px(i + .5), py(j + .5));
        }
      }
    }
  }
  pen.restore();
  const cell = pointAt(selected);
  const size = Math.max(7, z) * ratio;
  const x = px(cell.x) - size / 2, y = py(cell.y) - size / 2;
  pen.strokeStyle = "#08101e";
  pen.lineWidth = ratio * 4;
  pen.strokeRect(x, y, size, size);
  pen.strokeStyle = "#ffffff";
  pen.lineWidth = ratio * 2;
  pen.strokeRect(x, y, size, size);
}

function render(time) {
  frame = 0;
  if (motion) {
    const t = Math.min(1, Math.max(0, (time - motion.start) / 150));
    const { from, target, anchor, x, y } = motion;
    const zoom = t === 1 ? target : target * (from / target) ** ((1 - t) ** 3);
    place(zoom, anchor, x, y);
    if (t === 1) motion = null;
    else refresh();
  }
  needed.clear();
  drawDigits();
  readout();
  loadVisibleTiles();
  const z = view.zoom;
  $("scale").textContent = Number(z.toPrecision(2)) + "×";
  $("slider").value = 1000 * Math.log(z / minimum) / Math.log(maxZoom / minimum);
  $("slider").setAttribute("aria-valuetext", $("scale").textContent);
  $("minus").disabled = z <= minimum;
  $("plus").disabled = z >= maxZoom;
  $("fit").setAttribute("aria-pressed", String(z === minimum));
}
function place(zoom, anchor, x, y) {
  view.zoom = clamp(zoom, minimum, maxZoom);
  view.x = anchor.x - (x - width / 2) / view.zoom;
  view.y = anchor.y - (y - height / 2) / view.zoom;
  constrain();
}
function setZoom(zoom, x = width / 2, y = height / 2, animate = true) {
  const target = clamp(zoom, minimum, maxZoom);
  const anchor = world(x, y);
  if (animate && !reducedMotion.matches) {
    motion = { from: view.zoom, target, anchor, x, y, start: performance.now() };
  } else {
    motion = null;
    place(target, anchor, x, y);
  }
  refresh();
}
function zoomBy(factor, x, y) {
  setZoom((motion?.target ?? view.zoom) * factor, x, y);
}
function select(index, zoom = view.zoom) {
  selected = clamp(index, 1, lengthInDigits);
  motion = null;
  Object.assign(view, pointAt(selected), { zoom });
  constrain();
  refresh();
}
function resize() {
  const wasFit = !view.zoom || view.zoom === minimum;
  motion = null;
  width = canvas.clientWidth;
  height = canvas.clientHeight;
  ratio = window.devicePixelRatio || 1;
  canvas.width = Math.round(width * ratio);
  canvas.height = Math.round(height * ratio);
  minimum = Math.min((width - 20) / columns, (height - 20) / rows);
  view.zoom = wasFit ? minimum : Math.max(minimum, view.zoom);
  constrain();
  refresh();
}

$("first").onclick = () => select(1, readZoom);
$("last").onclick = () => select(lengthInDigits, readZoom);
$("fit").onclick = () => setZoom(minimum, width / 2, height / 2, false);
$("read").onclick = () => select(selected, readZoom);
$("minus").onclick = () => zoomBy(2 ** -.25);
$("plus").onclick = () => zoomBy(2 ** .25);
$("slider").oninput = event => {
  const fraction = event.target.valueAsNumber / 1000;
  setZoom(fraction === 1 ? maxZoom : minimum * (maxZoom / minimum) ** fraction, width / 2, height / 2, false);
};
$("position").oninput = () => $("position").setCustomValidity("");
$("jump").onsubmit = event => {
  event.preventDefault();
  const field = $("position");
  const text = field.value.trim();
  const index = Number(text.replaceAll(",", ""));
  if (!/^(?:\d+|\d{1,3}(?:,\d{3})+)$/.test(text) || index < 1 || index > lengthInDigits) {
    field.setCustomValidity("Enter a position from 1 to " + format(lengthInDigits) + ".");
    field.reportValidity();
    return;
  }
  select(index, readZoom);
  field.blur();
  field.value = "";
};
function pointer(event) {
  const rect = canvas.getBoundingClientRect();
  return { x: event.clientX - rect.left, y: event.clientY - rect.top };
}
canvas.addEventListener("wheel", event => {
  event.preventDefault();
  const delta = event.deltaY * (event.deltaMode === 1 ? 16 : event.deltaMode === 2 ? height : 1);
  const p = pointer(event);
  zoomBy(Math.exp(clamp(-delta * (event.ctrlKey ? .012 : .003), -.32, .32)), p.x, p.y);
}, { passive: false });
const pointers = new Map();
let drag;
function startGesture(moved) {
  const [a, b] = pointers.values();
  if (!a) {
    drag = null;
    canvas.classList.remove("drag");
    return;
  }
  const x = b ? (a.x + b.x) / 2 : a.x;
  const y = b ? (a.y + b.y) / 2 : a.y;
  const distance = b ? Math.max(1, Math.hypot(a.x - b.x, a.y - b.y)) : 1;
  drag = { anchor: world(x, y), x, y, distance, zoom: view.zoom, moved: moved || !!b };
}
canvas.onpointerdown = event => {
  if (event.button !== 0) return;
  motion = null;
  canvas.setPointerCapture(event.pointerId);
  pointers.set(event.pointerId, pointer(event));
  startGesture(false);
};
canvas.onpointermove = event => {
  if (!pointers.has(event.pointerId)) return;
  pointers.set(event.pointerId, pointer(event));
  const [a, b] = pointers.values();
  if (b) {
    const zoom = drag.zoom * Math.hypot(a.x - b.x, a.y - b.y) / drag.distance;
    place(zoom, drag.anchor, (a.x + b.x) / 2, (a.y + b.y) / 2);
  } else {
    if (!drag.moved && Math.hypot(a.x - drag.x, a.y - drag.y) < 4) return;
    drag.moved = true;
    canvas.classList.add("drag");
    place(drag.zoom, drag.anchor, a.x, a.y);
  }
  refresh();
};
canvas.onpointerup = canvas.onpointercancel = canvas.onlostpointercapture = event => {
  if (!pointers.has(event.pointerId)) return;
  if (!drag.moved && event.type === "pointerup") {
    const p = pointer(event);
    const index = positionAt(p.x, p.y);
    if (index) selected = index;
  }
  pointers.delete(event.pointerId);
  startGesture(true);
  refresh();
};
canvas.ondblclick = event => {
  const p = pointer(event);
  const index = positionAt(p.x, p.y);
  if (index) select(index, readZoom);
};
window.addEventListener("keydown", event => {
  if (event.target.matches("input") || event.metaKey || event.ctrlKey || event.altKey) return;
  const moves = { ArrowLeft: -1, ArrowRight: 1, ArrowUp: -columns, ArrowDown: columns };
  if (event.key in moves) select(selected + moves[event.key], Math.max(readZoom, view.zoom));
  else if (event.key === "Home") select(1, readZoom);
  else if (event.key === "End") select(lengthInDigits, readZoom);
  else if (event.key === "+" || event.key === "=") zoomBy(2 ** .25);
  else if (event.key === "-") zoomBy(2 ** -.25);
  else if (event.key === "Escape") $("fit").click();
  else return;
  event.preventDefault();
});

new ResizeObserver(resize).observe(canvas);
resize();
const initial = Number(new URLSearchParams(location.search).get("digit"));
if (Number.isInteger(initial) && initial > 0 && initial <= lengthInDigits) select(initial, readZoom);
