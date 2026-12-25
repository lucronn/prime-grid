{
  const compare = document.querySelector("#compare");
  compare.innerHTML = `
    <div id="compare-layers" role="group" aria-label="Choose the grid to display">
      <button data-layer="overlay">Overlay<span></span></button>
      <button data-layer="A" class="A">Grid A<span></span></button>
      <button data-layer="B" class="B">Grid B<span></span></button>
    </div>
    <div id="comparison-grid" role="group" aria-label="13 by 13 prime grid. Use the arrow keys to inspect nearby cells."></div>
    <div id="compare-reading">
      <div role="status" aria-atomic="true">
        <div id="compare-position"></div>
        <div id="compare-result"></div>
        <div class="A">Grid A · <span></span><b id="compare-a"></b></div>
        <div class="B">Grid B · <span></span><b id="compare-b"></b></div>
      </div>
      <button id="next-match">Next extra match →</button>
    </div>`;

  const grid = compare.querySelector("#comparison-grid");
  const layers = compare.querySelectorAll("[data-layer]");
  const size = lines[0].count;
  const cells = [];
  const extras = [];
  const counts = { A: 0, B: 0, overlay: 0 };
  const columnLabels = [];
  const rowLabels = [];
  const status = prime => prime ? "Prime" : "Composite";

  function axis(n) {
    const label = document.createElement("span");
    label.textContent = n;
    label.setAttribute("aria-hidden", "true");
    grid.append(label);
    return label;
  }

  axis("");
  for (let x = 0; x < size; x++) columnLabels.push(axis(x + 1));
  for (let y = 0; y < size; y++) {
    rowLabels.push(axis(y + 1));
    for (let x = 0; x < size; x++) {
      // The two faces of the lattice share the original top row.
      const a = primeRows[0][y][x] === "1";
      const b = primeRows[y][0][x] === "1";
      const start = lines[0].start + x * lines[0].step;
      const numberA = format(start + y * lines[1].step);
      const numberB = format(start + y * lines[2].step);
      const position = `Column ${x + 1}, row ${y + 1}`;
      const button = document.createElement("button");
      button.dataset.col = x + 1;
      button.dataset.row = y + 1;
      button.tabIndex = -1;
      button.setAttribute("aria-label", `${position}. A ${numberA}, ${status(a)}. B ${numberB}, ${status(b)}.`);
      const cell = { x, y, a, b, numberA, numberB, position, button };
      if (a && b) {
        button.dataset.kind = y === 0 || start === lines[1].start ? "cross" : "extra";
        if (button.dataset.kind === "extra") extras.push(cell);
        counts.overlay++;
      } else {
        button.dataset.kind = a ? "A" : b ? "B" : "empty";
      }
      if (a) counts.A++;
      if (b) counts.B++;
      button.onclick = () => {
        inspect(cell);
        button.focus({ preventScroll: true });
      };
      cells.push(cell);
      grid.append(button);
    }
  }

  let current;
  function inspect(cell) {
    current = cell;
    for (const {button, x, y} of cells) {
      button.classList.toggle("guide", x === cell.x || y === cell.y);
      button.setAttribute("aria-pressed", button === cell.button);
      button.tabIndex = button === cell.button ? 0 : -1;
    }
    columnLabels.forEach((label, i) => label.classList.toggle("guide", i === cell.x));
    rowLabels.forEach((label, i) => label.classList.toggle("guide", i === cell.y));
    compare.querySelector("#compare-position").textContent = cell.position;
    const result = compare.querySelector("#compare-result");
    result.dataset.kind = cell.button.dataset.kind;
    result.textContent = {
      extra: `Extra match ${extras.indexOf(cell) + 1} of ${extras.length}`,
      cross: "Match on the cross",
      A: "Prime in A only",
      B: "Prime in B only",
      empty: "Both composite"
    }[result.dataset.kind];
    compare.querySelector("#compare-reading .A span").textContent = status(cell.a);
    compare.querySelector("#compare-reading .B span").textContent = status(cell.b);
    compare.querySelector("#compare-a").textContent = cell.numberA;
    compare.querySelector("#compare-b").textContent = cell.numberB;
  }

  function show(mode) {
    compare.dataset.mode = mode;
    for (const layer of layers) layer.setAttribute("aria-pressed", layer.dataset.layer === mode);
  }

  for (const layer of layers) {
    const mode = layer.dataset.layer;
    layer.querySelector("span").textContent = counts[mode] + (mode === "overlay" ? " matches" : " primes");
    layer.onclick = () => show(mode);
  }

  grid.addEventListener("keydown", event => {
    const {x, y} = current;
    const target = {
      ArrowLeft: [x - 1, y], ArrowRight: [x + 1, y],
      ArrowUp: [x, y - 1], ArrowDown: [x, y + 1]
    }[event.key];
    if (!target) return;
    event.preventDefault();
    if (target.some(n => n < 0 || n >= size)) return;
    inspect(cells[target[1] * size + target[0]]);
    current.button.focus();
  });

  compare.querySelector("#next-match").onclick = () => {
    show("overlay");
    inspect(extras[(extras.indexOf(current) + 1) % extras.length]);
  };

  show("overlay");
  inspect(extras[0]);
}
