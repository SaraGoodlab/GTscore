"use strict";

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

function drawScatter(canvas, points, title) {
  const context = canvas.getContext("2d");
  if (!context) return;
  const colors = ["#617278", "#006eaa", "#a4471c"];
  const span = 320;
  const left = (canvas.width - span) / 2;
  const top = 24;
  const bottom = top + span;
  let maximum = 1;
  points.forEach(([first, second]) => {
    maximum = Math.max(maximum, first, second);
  });
  const magnitude = Math.pow(10, Math.floor(Math.log10(maximum)));
  const limit = Math.ceil(maximum / magnitude) * magnitude;
  const x = (value) => left + (value / limit) * span;
  const y = (value) => bottom - (value / limit) * span;

  canvas.setAttribute("aria-label", `${title}, ${points.length} points. Allele 1 reads on the x-axis and allele 2 reads on the y-axis.`);
  context.clearRect(0, 0, canvas.width, canvas.height);
  context.font = "14px system-ui, sans-serif";
  context.fillStyle = "#142426";
  for (let step = 0; step <= 4; step++) {
    const value = limit * step / 4;
    context.strokeStyle = "#d6e1df";
    context.beginPath();
    context.moveTo(x(value), top);
    context.lineTo(x(value), bottom);
    context.moveTo(left, y(value));
    context.lineTo(left + span, y(value));
    context.stroke();
    const label = value.toLocaleString(undefined, { maximumFractionDigits: 2 });
    context.textAlign = "center";
    context.fillText(label, x(value), bottom + 22);
    context.textAlign = "right";
    context.fillText(label, left - 8, y(value) + 5);
  }
  context.strokeStyle = "#142426";
  context.strokeRect(left, top, span, span);
  context.textAlign = "center";
  context.fillText("Allele 1 reads", left + span / 2, bottom + 49);
  context.save();
  context.translate(left - 105, top + span / 2);
  context.rotate(-Math.PI / 2);
  context.fillText("Allele 2 reads", 0, 0);
  context.restore();

  context.globalAlpha = 0.65;
  points.forEach(([first, second, state]) => {
    context.fillStyle = colors[state];
    context.beginPath();
    context.arc(x(first), y(second), 3.3, 0, 2 * Math.PI);
    context.fill();
  });
  context.globalAlpha = 1;
}

document.querySelectorAll("[data-mode]").forEach((mode) => {
  const panel = mode.querySelector(".scatter-panel");
  if (!panel) return;
  mode.querySelectorAll("[data-plot-axis]").forEach((button) => { button.hidden = false; });
  const source = mode.querySelector("[data-plot-counts]");
  const canvas = panel.querySelector("canvas");
  const title = panel.querySelector("[data-plot-title]");
  const summary = panel.querySelector("[data-plot-summary]");
  let loci;
  let selectedButton;
  const decode = (point) => point.split(",").map(Number);

  mode.addEventListener("click", (event) => {
    const button = event.target.closest("[data-plot-axis]");
    if (!button) return;
    // Each row is locus index, diploid flag and points, separated by tabs.
    // Points are semicolon-separated count,count,state triples in R call-column order.
    if (!loci) {
      loci = new Map(source.textContent.trim().split(/\r?\n/).map((line) => {
        const [index, diploid, points] = line.split("\t");
        return [index, { diploid: diploid === "1", points }];
      }));
    }
    const { plotAxis, plotIndex } = button.dataset;
    const label = button.closest("tr").querySelector('th[scope="row"]').textContent;
    const points = [];
    if (plotAxis === "locus") {
      loci.get(plotIndex).points.split(";").forEach((point) => points.push(decode(point)));
      title.textContent = `Locus ${label}`;
      summary.textContent = `${points.length} samples`;
    } else {
      loci.forEach((locus) => {
        // The report writes 1-based sample indices.
        if (locus.diploid) points.push(decode(locus.points.split(";")[Number(plotIndex) - 1]));
      });
      title.textContent = `Sample ${label}`;
      summary.textContent = `${points.length} diploid biallelic loci`;
    }
    drawScatter(canvas, points, title.textContent);
    selectedButton = button;
    panel.hidden = false;
    panel.focus();
  });

  panel.querySelector("[data-plot-close]").addEventListener("click", () => {
    panel.hidden = true;
    if (selectedButton) selectedButton.focus();
  });
});
