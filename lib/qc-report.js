"use strict";

const compareLabels = new Intl.Collator("en", { numeric: true, sensitivity: "base" });

document.querySelectorAll(".table-scroll table").forEach((table) => {
  const body = table.tBodies[0];
  table.querySelectorAll("thead th[data-sort]").forEach((header) => {
    const button = document.createElement("button");
    button.type = "button";
    button.className = "sort-header";
    button.textContent = header.textContent;
    const arrow = document.createElement("span");
    arrow.setAttribute("aria-hidden", "true");
    button.append(arrow);
    header.replaceChildren(button);

    button.addEventListener("click", () => {
      const descending = header.getAttribute("aria-sort") === "ascending";
      const index = header.cellIndex;
      const rows = Array.from(body.rows, (row) => {
        const cell = row.cells[index];
        const raw = cell.dataset.value;
        const key = raw === undefined ? cell.textContent : raw === "" ? null : Number(raw);
        return { row, key };
      });
      rows.sort(({ key: a }, { key: b }) => {
        if (a === null || b === null) return (a === null) - (b === null);
        const order = typeof a === "number" ? a - b : compareLabels.compare(a, b);
        return descending ? -order : order;
      });

      // Move the existing rows, including hidden ones, so filters and plots stay attached.
      const fragment = document.createDocumentFragment();
      rows.forEach(({ row }) => fragment.append(row));
      body.append(fragment);
      table.querySelector("th[aria-sort]")?.removeAttribute("aria-sort");
      header.setAttribute("aria-sort", descending ? "descending" : "ascending");
      table.parentElement.scrollTop = 0;
    });
  });
});

document.querySelectorAll("[data-qc-table]").forEach((section) => {
  const filters = section.querySelector(".filters");
  const rows = Array.from(section.querySelectorAll("tbody tr"));
  if (rows.length === 0) return;
  const search = filters.querySelector("[data-qc-search]");
  const callRate = filters.querySelector("[data-qc-call]");
  const imbalance = filters.querySelector("[data-qc-imbalance]");
  const flaggedOnly = filters.querySelector("[data-qc-flagged]");
  const status = filters.querySelector("[data-qc-status]");
  const rowData = rows.map((element) => ({
    element,
    name: element.firstElementChild.textContent.toLowerCase(),
    callRate: element.dataset.callRate === "" ? null : Number(element.dataset.callRate),
    imbalance: element.dataset.imbalance === "" ? null : Number(element.dataset.imbalance)
  }));

  function updateRows() {
    const query = search.value.trim().toLowerCase();
    const minCall = callRate.validity.valid && callRate.value !== "" ? callRate.valueAsNumber : null;
    const maxImbalance = imbalance.validity.valid && imbalance.value !== "" ? imbalance.valueAsNumber : null;
    flaggedOnly.disabled = minCall === null && maxImbalance === null;
    if (flaggedOnly.disabled) flaggedOnly.checked = false;
    let shown = 0;
    let flaggedCount = 0;
    rowData.forEach((row) => {
      const match = row.name.includes(query);
      const flagged = (minCall !== null && row.callRate !== null && row.callRate < minCall) ||
        (maxImbalance !== null && row.imbalance !== null && row.imbalance > maxImbalance);
      row.element.classList.toggle("flagged", flagged);
      row.element.hidden = !match || (flaggedOnly.checked && !flagged);
      if (!row.element.hidden) shown++;
      if (match && flagged) flaggedCount++;
    });
    status.textContent = `${shown} of ${rows.length} shown · ${flaggedCount} flagged`;
  }

  filters.hidden = false;
  filters.addEventListener("input", updateRows);
  updateRows();
});

function readPlotData(source) {
  const [header, ...lines] = source.textContent.trim().split(/\r?\n/);
  const samples = header.split("\t").map(decodeURIComponent);
  const loci = new Map();
  for (const line of lines) {
    const [index, ploidy, name, alleles, points] = line.split("\t");
    loci.set(index, {
      name: decodeURIComponent(name), ploidy: Number(ploidy),
      alleles: decodeURIComponent(alleles).split(","), points
    });
  }
  return { samples, loci };
}

function plotPoint(locus, triple, sample) {
  const [x, y, dosage] = triple.split(",").map(Number);
  const [first, second] = locus.alleles;
  const genotype = dosage < 0 ? "No call" : [
    ...Array(locus.ploidy - dosage).fill(first), ...Array(dosage).fill(second)
  ].join(",");
  return { locus, sample, x, y, dosage, genotype };
}

function preparePlot(data, axis, index) {
  const byLocus = axis === "locus";
  const locus = data.loci.get(index);
  const sample = data.samples[Number(index) - 1];
  const points = [];
  if (byLocus) {
    locus.points.split(";").forEach((value, i) => points.push(plotPoint(locus, value, data.samples[i])));
  } else {
    for (const row of data.loci.values()) {
      if (row.ploidy === 2) points.push(plotPoint(row, row.points.split(";")[Number(index) - 1], sample));
    }
  }

  const groups = new Map();
  let depth = 0;
  let called = 0;
  for (const point of points) {
    depth += point.x + point.y;
    const { dosage, genotype } = point;
    const ploidy = point.locus.ploidy;
    let label = "No call", color = "#727980", order = Infinity;
    if (dosage >= 0) {
      called++;
      if (byLocus) {
        label = genotype;
        order = dosage;
        if (dosage === 0) color = "#1466a2";
        else if (dosage === ploidy) color = "#c34b22";
        else if (ploidy <= 4) color = ["#087958", "#8751a2", "#ae7600"][dosage - 1];
        else color = `hsl(${(dosage * 137.508) % 360}, 68%, 38%)`;
      } else {
        order = dosage === 1 ? 1 : 0;
        label = order ? "Heterozygous" : "Homozygous";
        color = order ? "#c34b22" : "#1466a2";
      }
    }
    if (!groups.has(label)) groups.set(label, { label, order, color, count: 0 });
    groups.get(label).count++;
    point.color = color;
  }

  const name = byLocus ? locus.name : sample;
  const title = (byLocus ? "Locus " : "Sample ") + name;
  const n = points.length;
  const unit = byLocus ? (n === 1 ? "sample" : "samples") :
    (n === 1 ? "diploid biallelic locus" : "diploid biallelic loci");
  const summary = `${n.toLocaleString()} ${unit} · Mean depth ${(depth / n).toFixed(2)} · Genotype rate ${(100 * called / n).toFixed(1)}%`;
  const axes = byLocus ? locus.alleles : ["Allele 1", "Allele 2"];
  return { name, title, summary, axes, points, byLocus, legend: [...groups.values()].sort((a,b) => a.order - b.order) };
}

function svgElement(tag, attributes, text) {
  const element = document.createElementNS("http://www.w3.org/2000/svg", tag);
  for (const [key, value] of Object.entries(attributes)) element.setAttribute(key, value);
  if (text !== undefined) element.textContent = text;
  return element;
}

function drawScatter(plot, details) {
  const left = 88, top = 16, span = 384;
  const bottom = top + span;
  let maximum = 1;
  for (const point of plot.points) maximum = Math.max(maximum, point.x, point.y);
  const magnitude = 10 ** Math.floor(Math.log10(maximum / 4));
  const step = Math.ceil(Math.ceil(maximum / (4 * magnitude)) * magnitude);
  const scale = span / (4 * step);
  const svg = svgElement("svg", {
    viewBox: "0 0 510 470", "font-family": "Lato, Arial, sans-serif", "font-size": 16,
    fill: "#20262d", tabindex: 0, role: "img",
    "aria-label": `${plot.title}. ${plot.summary}. X: ${plot.axes[0]} reads. Y: ${plot.axes[1]} reads. Use arrow keys to inspect points.`
  });
  for (let i = 0; i <= 4; i++) {
    const x = left + i * span / 4, y = bottom - i * span / 4;
    const value = (i * step).toLocaleString();
    svg.append(svgElement("path", { d: `M${x} ${top}v${span} M${left} ${y}h${span}`, stroke: "#d8dde1" }),
      svgElement("text", { x, y: bottom + 23, "text-anchor": "middle" }, value),
      svgElement("text", { x: left - 10, y: y + 5, "text-anchor": "end" }, value));
  }
  svg.append(svgElement("rect", { x: left, y: top, width: span, height: span, fill: "none", stroke: "#56616c" }),
    svgElement("text", { x: left + span / 2, y: 454, "text-anchor": "middle" }, plot.axes[0] + " reads"),
    svgElement("text", { transform: `translate(18 ${top + span / 2}) rotate(-90)`, "text-anchor": "middle" }, plot.axes[1] + " reads"));

  // Keep every observation accessible even when many calls have identical counts.
  const groups = new Map();
  for (const point of plot.points) {
    const key = point.x + "," + point.y;
    const cx = left + point.x * scale, cy = bottom - point.y * scale;
    if (!groups.has(key)) groups.set(key, { cx, cy, points: [] });
    groups.get(key).points.push(point);
    svg.append(svgElement("circle", { cx, cy, r: 3.6, fill: point.color, "fill-opacity": .72 }));
  }
  const positions = [...groups.values()];
  const ring = svgElement("circle", { r: 7, fill: "none", stroke: "#20262d", "stroke-width": 1.6, "data-selection": "" });
  let current = -1;
  function select(i) {
    if (current === i) return;
    current = i;
    const { cx, cy, points } = positions[i];
    ring.setAttribute("cx", cx);
    ring.setAttribute("cy", cy);
    svg.append(ring);
    const heading = document.createElement("strong");
    heading.textContent = points.length === 1 ? (plot.byLocus ? "Sample" : "Locus") :
      `${points.length} ${plot.byLocus ? "samples" : "loci"} at this point`;
    const list = document.createElement("ul");
    for (const point of points) {
      const item = document.createElement("li");
      const id = document.createElement("code");
      id.textContent = plot.byLocus ? point.sample : point.locus.name;
      const [first, second] = point.locus.alleles;
      item.append(id, document.createElement("br"), `${point.genotype} · ${first}: ${point.x} · ${second}: ${point.y}`);
      list.append(item);
    }
    details.replaceChildren(heading, list);
  }
  function pick(event) {
    const cursor = new DOMPoint(event.clientX, event.clientY).matrixTransform(svg.getScreenCTM().inverse());
    let nearest = -1, distance = 14;
    positions.forEach(({ cx, cy }, i) => {
      const d = Math.hypot(cx - cursor.x, cy - cursor.y);
      if (d < distance) { nearest = i; distance = d; }
    });
    if (nearest >= 0) select(nearest);
  }
  svg.addEventListener("pointermove", pick);
  svg.addEventListener("click", pick);
  svg.addEventListener("keydown", (event) => {
    const direction = { ArrowLeft: -1, ArrowDown: -1, ArrowUp: 1, ArrowRight: 1 }[event.key];
    if (!direction) return;
    event.preventDefault();
    select(current < 0 ? 0 : (current + direction + positions.length) % positions.length);
  });
  return svg;
}

// Export the plotted geometry with the same labels, summary and legend, without the hover ring.
function plotImage(plot, graph, mode) {
  const width = 600, height = 570 + 25 * plot.legend.length;
  const image = svgElement("svg", {
    width, height, viewBox: `0 0 ${width} ${height}`,
    "font-family": "Lato, Arial, sans-serif", "font-size": 16, fill: "#20262d"
  });
  const chart = graph.cloneNode(true);
  chart.querySelector("[data-selection]")?.remove();
  chart.removeAttribute("tabindex");
  chart.removeAttribute("aria-label");
  chart.setAttribute("x", 45);
  chart.setAttribute("y", 72);
  chart.setAttribute("width", 510);
  chart.setAttribute("height", 470);
  const title = svgElement("text", { x: 24, y: 30, "font-size": 19, "font-weight": "bold" }, plot.title + " · " + mode);
  if (title.textContent.length > 48) {
    title.setAttribute("textLength", width - 48);
    title.setAttribute("lengthAdjust", "spacingAndGlyphs");
  }
  image.append(svgElement("rect", { width, height, fill: "white" }), title,
    svgElement("text", { x: 24, y: 56 }, plot.summary), chart);
  plot.legend.forEach(({ label, color, count }, i) => {
    const y = 565 + i * 25;
    image.append(svgElement("circle", { cx: 105, cy: y - 5, r: 5, fill: color }),
      svgElement("text", { x: 120, y }, label),
      svgElement("text", { x: 515, y, "text-anchor": "end" }, count));
  });
  return new Blob([new XMLSerializer().serializeToString(image)], { type: "image/svg+xml;charset=utf-8" });
}

async function renderPNG(svg) {
  const image = new Image();
  image.src = URL.createObjectURL(svg);
  try {
    await image.decode();
    const canvas = document.createElement("canvas");
    canvas.width = image.naturalWidth * 3;
    canvas.height = image.naturalHeight * 3;
    canvas.getContext("2d").drawImage(image, 0, 0, canvas.width, canvas.height);
    return await new Promise(resolve => canvas.toBlob(resolve, "image/png"));
  } finally {
    URL.revokeObjectURL(image.src);
  }
}

document.querySelectorAll("[data-mode]").forEach((mode) => {
  const panel = mode.querySelector(".scatter-panel");
  if (!panel) return;
  mode.querySelectorAll("[data-plot-axis]").forEach((button) => { button.hidden = false; });
  const graph = panel.querySelector("[data-plot-graph]");
  const details = panel.querySelector("[data-point-details]");
  const legend = panel.querySelector(".legend");
  let data, plot, selectedButton;

  mode.addEventListener("click", (event) => {
    const button = event.target.closest("[data-plot-axis]");
    if (!button) return;
    if (!data) data = readPlotData(mode.querySelector("[data-plot-counts]"));
    plot = preparePlot(data, button.dataset.plotAxis, button.dataset.plotIndex);
    panel.querySelector("[data-plot-title]").textContent = plot.title;
    panel.querySelector("[data-plot-summary]").textContent = plot.summary;
    details.replaceChildren();
    graph.replaceChildren(drawScatter(plot, details));
    legend.replaceChildren(...plot.legend.map(({ label, color, count }) => {
      const item = document.createElement("li");
      item.style.setProperty("--marker", color);
      const total = document.createElement("strong");
      total.textContent = count.toLocaleString();
      item.append(label, total);
      return item;
    }));
    selectedButton = button;
    panel.hidden = false;
    panel.focus();
  });

  panel.querySelectorAll("[data-download]").forEach((button) => {
    button.addEventListener("click", async () => {
      const format = button.dataset.download;
      const link = document.createElement("a");
      const name = plot.name.replace(/[^a-zA-Z0-9_.-]/g, "_");
      link.download = `${mode.id}_${selectedButton.dataset.plotAxis}_${name}.${format}`;
      try {
        const svg = plotImage(plot, graph.firstElementChild, mode.querySelector("h2").textContent);
        link.href = URL.createObjectURL(format === "png" ? await renderPNG(svg) : svg);
        link.click();
        setTimeout(() => URL.revokeObjectURL(link.href), 30000);
      } catch {
        details.textContent = `Could not create the ${format.toUpperCase()} file in this browser.`;
      }
    });
  });
  panel.querySelector("[data-plot-close]").addEventListener("click", () => {
    panel.hidden = true;
    if (selectedButton) selectedButton.focus();
  });
});
