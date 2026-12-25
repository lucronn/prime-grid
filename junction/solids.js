(() => {
  const canvas = document.querySelector("#solid-plot");
  const context = canvas.getContext("2d");
  const set = document.querySelector("#solid-set");
  const slider = document.querySelector("#solid-slider");
  const cube = document.querySelector("#solid-cube");
  const gold = "#ffca73";
  const mint = "#5fe6ca";
  let boxes = primeSolids;
  let points;
  let selected;

  function determinant([x, y, z], [a, b, c], [d, e, f]) {
    return x*(b*f-c*e) + y*(c*d-a*f) + z*(a*e-b*d);
  }

  // In the straightened cube the faces are at ±1. Keep coordinates
  // integral until the last division so a point on a face stays visible.
  function coordinates([u, v, w], delta) {
    return [2*determinant(delta, v, w), 2*determinant(u, delta, w), 2*determinant(u, v, delta)];
  }

  function central(box) {
    return box.center.every(value => value === 6);
  }

  function sharesLine(box) {
    return central(box) && coordinates(box.edges, [-1, 0, 1]).every(v => Math.abs(v) === box.volume);
  }

  function included(box) {
    const [cx, ca, cb] = box.center;
    const signed = determinant(...box.edges);
    const inside = [];
    primeRows.forEach((plane, b) => plane.forEach((row, a) => {
      for (let x = 0; x < row.length; x++) {
        const delta = [x-cx, a-ca, b-cb];
        const nums = coordinates(box.edges, delta);
        if (nums.some(v => Math.abs(v) > box.volume)) continue;
        const corner = nums.every(v => Math.abs(v) === box.volume);
        const middle = !delta.some(Boolean);
        const onLine = corner && central(box) && a === 6 && x+b === 12 && Math.abs(x-6) === 1;
        inside.push({
          x, a, b, delta, local: nums.map(v => v/signed),
          corner, middle, onLine, prime: row[x] === "1"
        });
      }
    }));
    return inside;
  }

  function stroke(start, end, color, width) {
    context.strokeStyle = color;
    context.lineWidth = width;
    context.beginPath();
    context.moveTo(start.left, start.top);
    context.lineTo(end.left, end.top);
    context.stroke();
  }

  function marker(point) {
    const {left, top, prime, corner, middle} = point;
    if (point === selected) {
      context.beginPath();
      context.arc(left, top, 13, 0, 2*Math.PI);
      context.lineWidth = 1.5;
      context.strokeStyle = "#f3f7ff";
      context.stroke();
    }
    if (!prime) {
      const r = points.length > 120 ? 2 : 3;
      context.beginPath();
      context.moveTo(left-r, top-r);
      context.lineTo(left+r, top+r);
      context.moveTo(left-r, top+r);
      context.lineTo(left+r, top-r);
      context.lineWidth = 1.4;
      context.strokeStyle = "#899eb9";
      context.stroke();
      return;
    }
    const radius = middle ? 8 : corner ? 6.5 : 4;
    context.beginPath();
    context.arc(left, top, radius, 0, 2*Math.PI);
    context.fillStyle = middle ? gold : mint;
    context.fill();
    context.lineWidth = 2;
    context.strokeStyle = "#080f1b";
    context.stroke();
  }

  function draw() {
    const width = canvas.clientWidth;
    const height = canvas.clientHeight;
    const ratio = window.devicePixelRatio;
    canvas.width = Math.round(width*ratio);
    canvas.height = Math.round(height*ratio);
    context.scale(ratio, ratio);
    for (const point of points) {
      const [x, a, b] = cube.checked ? point.local : point.delta;
      point.left = 1.22*x - .42*b;
      point.top = .2*x - a + .61*b;
    }
    const extent = key => Math.max(...points.map(point => Math.abs(point[key])));
    const scale = Math.min((width/2-19)/extent("left"), (height/2-19)/extent("top"));
    for (const point of points) {
      point.left = width/2 + point.left*scale;
      point.top = height/2 + point.top*scale;
    }
    const corners = points.filter(point => point.corner);
    const line = corners.filter(point => point.onLine);
    // The endpoints of an edge differ in exactly one local coordinate.
    corners.forEach((first, i) => {
      for (const last of corners.slice(i+1)) {
        if (first.local.filter((v, k) => v !== last.local[k]).length === 1) {
          stroke(first, last, "#638ec3", 1.8);
        }
      }
    });
    if (line.length) stroke(line[0], line[1], gold, 2.8);
    points.filter(point => !point.prime).forEach(marker);
    points.filter(point => point.prime && !point.middle).forEach(marker);
    marker(points.find(point => point.middle));
  }

  function inspect(point) {
    selected = point;
    const {x, a, b, prime, corner, middle} = point;
    let label = prime ? "Prime" : "Composite";
    if (corner) label = "Prime corner";
    if (middle) label = "Center prime";
    document.querySelector("#solid-point").textContent = format(latticeValue(x, a, b));
    document.querySelector("#solid-note").textContent =
      label + " · Column " + (x+1) + " · A " + a + " · B " + b;
    draw();
  }

  function show(index) {
    index = (index + boxes.length) % boxes.length;
    slider.value = index + 1;
    const box = boxes[index];
    points = included(box);
    document.querySelector("#solid-index").textContent = "Box " + slider.value + " of " + boxes.length;
    const primes = points.filter(point => point.prime).length;
    document.querySelector("#solid-score").textContent = primes + " of " + points.length + " prime";
    document.querySelector("#solid-volume").textContent = "Volume " + box.volume;
    document.querySelector("#solid-first").disabled = index === 0;
    inspect(points.find(point => point.middle));
  }

  canvas.onclick = event => {
    const {left, top} = canvas.getBoundingClientRect();
    const distance = p => Math.hypot(p.left+left-event.clientX, p.top+top-event.clientY);
    const nearest = points.reduce((a, b) => distance(a) < distance(b) ? a : b);
    if (distance(nearest) <= 17) inspect(nearest);
  };
  canvas.onkeydown = event => {
    const step = {ArrowLeft: -1, ArrowRight: 1}[event.key];
    if (!step) return;
    event.preventDefault();
    inspect(points[(points.indexOf(selected) + points.length + step) % points.length]);
  };
  cube.onchange = draw;
  set.onchange = () => {
    boxes = primeSolids;
    if (set.value === "center") boxes = boxes.filter(central);
    if (set.value === "line") boxes = boxes.filter(sharesLine);
    slider.max = boxes.length;
    show(0);
  };
  slider.oninput = () => show(slider.valueAsNumber-1);
  document.querySelector("#solid-prev").onclick = () => show(slider.valueAsNumber-2);
  document.querySelector("#solid-next").onclick = () => show(slider.valueAsNumber);
  document.querySelector("#solid-first").onclick = () => show(0);
  set.onchange();
  new ResizeObserver(draw).observe(canvas);
})();
