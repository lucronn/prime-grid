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
function setText(id, value) {
  const element = $(id);
  if (element.textContent !== value) element.textContent = value;
}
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

// Continue drawing while the slider or pinch crosses levels. Wait for the
// gesture to settle before fetching tiles that are only visible in passing.
let zoomTimer = 0;
function deferZoomLoads() {
  clearTimeout(zoomTimer);
  zoomTimer = setTimeout(() => {
    zoomTimer = 0;
    refresh();
  }, 85);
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
  const cols = Math.min(tileSize, Math.ceil(columns / step) - col * tileSize);
  tiles.set(key, { key, cols, digits, image: null });
}
function requireTile(step, col, row) {
  const key = tileKey(step, col, row);
  needed.add(key);
  return tiles.get(key);
}
function loadVisibleTiles() {
  for (const key of tiles.keys()) {
    if (tiles.size <= Math.max(12, needed.size)) break;
    if (!needed.has(key)) {
      tiles.get(key).image?.close?.();
      tiles.delete(key);
    }
  }
  let missing = false, loading = preparing.size > 0;
  for (const key of needed) {
    if (tiles.has(key)) continue;
    if (failed.has(key)) {
      missing = true;
      continue;
    }
    loading = true;
    if (pending.has(key) || pending.size >= 4) continue;
    if ((zoomTimer || motion) && view.zoom < 1 && key !== "16-0-0" && !selectionTiles.has(key)) continue;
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
  setText("loading", loading ? "Loading digits…" : "");
}
$("retry").onclick = () => { failed.clear(); refresh(); };

function colorTile(image, digits, palette) {
  const context = image.getContext("2d");
  const data = context.createImageData(image.width, image.height);
  const buffer = new Uint32Array(data.data.buffer);
  for (let i = 0; i < digits.length; i++) {
    buffer[i] = palette[digits.charCodeAt(i) - 48];
  }
  context.putImageData(data, 0, 0);
}
function tileWorkerMain() {
  self.onmessage = ({ data }) => {
    const { key, cols, digits, palette } = data;
    const image = new OffscreenCanvas(cols, Math.ceil(digits.length / cols));
    colorTile(image, digits, palette);
    const bitmap = image.transferToImageBitmap();
    self.postMessage({ key, bitmap }, [bitmap]);
  };
}
const preparing = new Set();
function createTileWorker() {
  if (!window.OffscreenCanvas?.prototype.transferToImageBitmap) return null;
  const source = colorTile.toString() + "\n(" + tileWorkerMain.toString() + ")();";
  const url = URL.createObjectURL(new Blob([source], { type: "text/javascript" }));
  try {
    const worker = new Worker(url);
    worker.onmessage = ({ data: { key, bitmap } }) => {
      preparing.delete(key);
      const tile = tiles.get(key);
      if (tile) tile.image = bitmap;
      else bitmap.close();
      refresh();
    };
    worker.onerror = () => {
      worker.terminate();
      tileWorker = null;
      preparing.clear();
      refresh();
    };
    return worker;
  } catch {
    return null;
  } finally {
    URL.revokeObjectURL(url);
  }
}
let tileWorker = createTileWorker();
function prepareImage(tile) {
  if (tile.image) return;
  if (tileWorker) {
    // Bound the queue so a new gesture can quickly replace work in progress.
    if (preparing.size < 3 && !preparing.has(tile.key)) {
      preparing.add(tile.key);
      tileWorker.postMessage({ key: tile.key, cols: tile.cols, digits: tile.digits, palette: pixels });
    }
    return;
  }
  const image = document.createElement("canvas");
  image.width = tile.cols;
  image.height = Math.ceil(tile.digits.length / tile.cols);
  colorTile(image, tile.digits, pixels);
  tile.image = image;
}
const selectionTiles = new Set();
let displayed = 0;
function readDigit(index) {
  const cell = pointAt(index);
  const x = Math.floor(cell.x), y = Math.floor(cell.y);
  const key = tileKey(1, Math.floor(x / tileSize), Math.floor(y / tileSize));
  selectionTiles.add(key);
  const tile = tiles.get(key);
  if (!tile) return "·";
  return tile.digits[y % tileSize * tile.cols + x % tileSize];
}

function readout() {
  if (displayed === selected) {
    for (const key of selectionTiles) needed.add(key);
    return;
  }
  selectionTiles.clear();
  const { x, y } = pointAt(selected);
  const digit = readDigit(selected);
  setText("selection", "Digit " + format(selected));
  setText("coords", "Row " + format(Math.ceil(y)) + " · Col " + format(Math.ceil(x)));
  let before = "", after = "";
  for (let i = Math.max(1, selected - 10); i < selected; i++) before += readDigit(i);
  for (let i = selected + 1; i <= Math.min(lengthInDigits, selected + 10); i++) after += readDigit(i);
  setText("before", before);
  setText("after", after);
  displayed = selected;
  for (const key of selectionTiles) {
    needed.add(key);
    if (!tiles.has(key)) displayed = 0;
  }
  if (digit === "·") {
    $("current").textContent = digit;
    $("current").removeAttribute("style");
  } else {
    colorDigit($("current"), Number(digit));
  }
}

// Cache the ten colored glyphs at the current physical size. A close-up
// uses the text directly and never needs a full million-pixel tile bitmap.
const glyphs = document.createElement("canvas");
function prepareGlyphs(size) {
  if (glyphs.height === size && glyphs.width === 10 * size) return;
  glyphs.width = size * 10;
  glyphs.height = size;
  const ctx = glyphs.getContext("2d");
  ctx.font = "600 " + Math.round(clamp(view.zoom * .62, 10, 28) * ratio) + "px Plex, monospace";
  ctx.textAlign = "center";
  ctx.textBaseline = "middle";
  for (let digit = 0; digit < 10; digit++) {
    ctx.fillStyle = colors[digit];
    ctx.fillRect(digit * size, 0, size, size);
    ctx.fillStyle = digit < 4 ? "#ffffff" : "#070f1c";
    ctx.fillText(digit, (digit + .5) * size, size / 2);
  }
}

function drawDigits() {
  const z = view.zoom;
  const start = world(0, 0);
  const left = Math.max(0, Math.floor(start.x)), top = Math.max(0, Math.floor(start.y));
  const right = Math.min(columns, Math.ceil(start.x + width / z));
  const bottom = Math.min(rows, Math.ceil(start.y + height / z));
  const step = sampleStep();
  const px = x => Math.round((x - start.x) * z * ratio);
  const py = y => Math.round((y - start.y) * z * ratio);
  const lastRow = bottom === rows ? Math.max(0, right - Math.max(left, lengthInDigits % columns)) : 0;
  const count = (right - left) * (bottom - top) - lastRow;
  setText("count", format(count) + " digits in view");
  setText("detail", step === 1 ? "One cell per digit" : "Sampled · " + step + " × " + step + " blocks");

  // Round neighboring edges to the same device pixel. No blended seams.
  pen.imageSmoothingEnabled = false;
  pen.fillStyle = "#040912";
  pen.fillRect(0, 0, canvas.width, canvas.height);
  pen.save();
  pen.beginPath();
  pen.rect(px(0), py(0), px(columns) - px(0), py(rows - 1) - py(0));
  pen.rect(px(0), py(rows - 1), px(lengthInDigits % columns) - px(0), py(rows) - py(rows - 1));
  pen.clip();
  const size = Math.round(z * ratio);
  if (z >= 14) prepareGlyphs(size);
  function drawLabels(tile, x, y) {
    const endX = Math.min(right, x + tile.cols);
    for (let j = Math.max(top, y); j < Math.min(bottom, y + tileSize); j++) {
      const line = (j - y) * tile.cols;
      const y0 = py(j), h = py(j + 1) - y0;
      for (let i = Math.max(left, x); i < endX; i++) {
        const index = line + i - x;
        if (index >= tile.digits.length) break;
        const digit = tile.digits.charCodeAt(index) - 48;
        const x0 = px(i);
        pen.drawImage(glyphs, digit * size, 0, size, size, x0, y0, px(i + 1) - x0, h);
      }
    }
  }

  // Backfill missing tiles from the finest cached parent until the requested
  // data arrives. Skip all the lower-resolution draws once a level is ready.
  requireTile(16, 0, 0);
  function drawLevel(level) {
    const pitch = tileSize * level;
    const labels = z >= 14 && level === 1;
    const pieces = [];
    let missing = false;
    for (let row = Math.floor(top / pitch); row * pitch < bottom; row++) {
      for (let col = Math.floor(left / pitch); col * pitch < right; col++) {
        const tile = level === step ? requireTile(level, col, row) : tiles.get(tileKey(level, col, row));
        if (tile && !labels && (level === step || level === 16)) prepareImage(tile);
        if (tile && (labels || tile.image)) pieces.push({ tile, x: col * pitch, y: row * pitch });
        else missing = true;
      }
    }
    if (missing && level < 16) drawLevel(level * 2);
    for (const { tile, x, y } of pieces) {
      if (labels) {
        drawLabels(tile, x, y);
        continue;
      }
      const image = tile.image;
      pen.drawImage(image, px(x), py(y), px(x + image.width * level) - px(x), py(y + image.height * level) - py(y));
    }
  }
  drawLevel(step);
  pen.restore();
  const cell = pointAt(selected);
  const marker = Math.max(7, z) * ratio;
  const x = px(cell.x) - marker / 2, y = py(cell.y) - marker / 2;
  pen.strokeStyle = "#08101e";
  pen.lineWidth = ratio * 4;
  pen.strokeRect(x, y, marker, marker);
  pen.strokeStyle = "#ffffff";
  pen.lineWidth = ratio * 2;
  pen.strokeRect(x, y, marker, marker);
}

function render(time) {
  frame = 0;
  if (motion) {
    const { target, anchor, x, y, last, until } = motion;
    const delta = Math.log(target / view.zoom);
    const done = time >= until || Math.abs(delta) < .001;
    const progress = 1 - Math.exp(-Math.max(1, time - last) / 28);
    place(done ? target : view.zoom * Math.exp(delta * progress), anchor, x, y);
    motion.last = time;
    if (done) motion = null;
    else refresh();
  }
  needed.clear();
  readout();
  drawDigits();
  loadVisibleTiles();
  const z = view.zoom;
  setText("scale", Number(z.toPrecision(2)) + "×");
  const progress = Math.round(1000 * Math.log(z / minimum) / Math.log(maxZoom / minimum));
  if ($("slider").valueAsNumber !== progress) $("slider").value = progress;
  if ($("slider").getAttribute("aria-valuetext") !== $("scale").textContent) {
    $("slider").setAttribute("aria-valuetext", $("scale").textContent);
  }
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
  if (target === view.zoom && !motion) return;
  if (target > minimum) deferZoomLoads();
  const anchor = world(x, y);
  if (animate && !reducedMotion.matches) {
    const now = performance.now();
    motion = { target, anchor, x, y, last: motion?.last ?? now - 8, until: now + 120 };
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
  clearTimeout(zoomTimer);
  zoomTimer = 0;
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
  ratio = Math.min(window.devicePixelRatio || 1, Math.sqrt(12000000 / (width * height)));
  const pixelWidth = Math.round(width * ratio), pixelHeight = Math.round(height * ratio);
  if (canvas.width !== pixelWidth || canvas.height !== pixelHeight) {
    canvas.width = pixelWidth;
    canvas.height = pixelHeight;
  }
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
    deferZoomLoads();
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
document.fonts.ready.then(() => {
  glyphs.width = 0;
  refresh();
});
resize();
const initial = Number(new URLSearchParams(location.search).get("digit"));
if (Number.isInteger(initial) && initial > 0 && initial <= lengthInDigits) select(initial, readZoom);
