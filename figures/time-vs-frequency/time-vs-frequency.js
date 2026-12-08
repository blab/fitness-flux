// Variant frequencies through time: compares empirical rolling frequencies (dots)
// with MLR-modeled frequencies (lines) for each variant. A "Logit" switch toggles
// the y-axis between a linear frequency scale and a logit transform
// (log(p/(1-p))), which spreads out the low- and high-frequency tails.
//
// Two layouts, selected automatically from the data:
//   • Single-window continuous fit (one timepoint, e.g. clade datasets) —
//     renders as a single full-width continuous plot on desktop and folds into
//     two equal-span stacked rows on narrow/mobile widths (< FOLD_WIDTH).
//   • Multi-window fit (multiple timepoints, e.g. Pango-lineage windows) —
//     renders as a responsive grid of per-window small multiples.
//
// Adapted from fitness-flux@da79fa9:viz/fitness-flux.html (renderFrequencyPanels)
// on 2026-06-19.
//
// data = {
//   seasonal: Array<{ timepoint, date (ISO string), variant, empirical (number|null), modeled (number|null), modeled_varying?: (number|null) }>,
//   colors:   Array<{ variant, color, display_name, is_major, order }>
// }
// opts = { mode?: "inline"|"slide"|"dashboard", logit?: boolean, fitness?: "constant"|"varying", width? }
//
// Pure: no fetching, no ResizeObserver. The host owns data loading and resize.
// Returns { element, resize(width?), destroy() }.

import * as Plot from "../lib/plot.js";
import * as d3 from "../lib/d3.js";
import { colorScale, buildLegend, linkLegendHighlight } from "../lib/colors.js";

const COL_GAP = 10; // px between multi-window panel columns
const ROW_GAP = 8; // px between stacked continuous rows on mobile
const FOLD_WIDTH = 620; // px below which a continuous single-window plot folds to stacked rows
const YEAR_MS = 365.25 * 24 * 3600 * 1000;

// Logit y-axis: clamp frequency into (1%, 99%) so the transform stays finite,
// with gridline ticks at human-readable frequencies.
const FREQ_MIN = 0.01;
const FREQ_MAX = 0.99;
const LOGIT_TICK_FREQS = [0.01, 0.1, 0.5, 0.9, 0.99];
// MLR line drawing: a line is drawn only within ±LINE_SLACK_DAYS of an empirical
// point above LINE_FREQ_THRESHOLD, so it tracks where there is data to compare
// against. The slack bridges the ~weekly sampling into a continuous line but not
// across large data gaps (e.g. the H3N2 summer/pandemic fadeouts).
const LINE_FREQ_THRESHOLD = FREQ_MIN;
const LINE_SLACK_DAYS = 14;
const toLogit = (p) => Math.log(p / (1 - p));
const fromLogit = (t) => 1 / (1 + Math.exp(-t));
const clampFreq = (p) => Math.min(FREQ_MAX, Math.max(FREQ_MIN, p));
const pct = d3.format(".0%");

// Seasons span ~1 year (SARS-CoV-2) or ~2 years (H3N2); tick every 6 months or
// yearly accordingly. Derived from the data so the component is dataset-agnostic.
function tickIntervalFor(dated) {
    const spans = [];
    for (const [, rows] of d3.group(dated, (d) => d.timepoint)) {
        const [lo, hi] = d3.extent(rows, (d) => d.date);
        if (lo && hi) spans.push(hi - lo);
    }
    spans.sort((a, b) => a - b);
    const median = spans.length ? spans[Math.floor(spans.length / 2)] : 0;
    return median > 1.4 * YEAR_MS ? d3.utcYear : d3.utcMonth.every(6);
}

// A variant's MLR line is drawn only near empirical support: within ±slackDays
// of each empirical point above `threshold`. Overlapping ±slack windows merge
// into continuous segments (so ~weekly sampling stays one line), but a data gap
// wider than 2·slack breaks the line — so a variant present on both sides of a
// long fadeout (e.g. "other" across the pandemic) is not bridged across it.
// Returns copies tagged with `seg` (variant + segment index) so Plot draws each
// segment as its own path, coloured by variant. Both params are figure options.
function modeledLineRows(rows, threshold, slackDays, field = "modeled", fallbackZero = false) {
    const slackMs = slackDays * 864e5;
    const validByVariant = new Map(); // variant -> sorted ms of empirical > threshold
    for (const d of rows) {
        if (typeof d.empirical === "number" && d.empirical > threshold) {
            const arr = validByVariant.get(d.variant);
            if (arr) arr.push(+d.date);
            else validByVariant.set(d.variant, [+d.date]);
        }
    }
    const segmentsByVariant = new Map(); // variant -> merged [lo, hi] intervals
    for (const [variant, times] of validByVariant) {
        times.sort((a, b) => a - b);
        const merged = [];
        for (const t of times) {
            const lo = t - slackMs;
            const hi = t + slackMs;
            const last = merged[merged.length - 1];
            if (last && lo <= last[1]) last[1] = Math.max(last[1], hi);
            else merged.push([lo, hi]);
        }
        segmentsByVariant.set(variant, merged);
    }
    const out = [];
    for (const d of rows) {
        const val = typeof d[field] === "number" ? d[field] : fallbackZero ? 0 : null;
        if (val === null) continue;
        const merged = segmentsByVariant.get(d.variant);
        if (!merged) continue;
        const t = +d.date;
        const seg = merged.findIndex(([lo, hi]) => t >= lo && t <= hi);
        if (seg !== -1) out.push({ ...d, modeledVal: val, seg: `${d.variant}#${seg}` });
    }
    return out;
}

// Partition a continuous single-window date span [y0, y1] into `nRows` equal
// calendar-year bands (e.g. 2020–2025 -> [2020–2023), [2023–2026);
// 2016–2025 -> [2016–2021), [2021–2026)).
function continuousBands(dated, nRows) {
    const [dMin, dMax] = d3.extent(dated, (d) => d.date);
    if (!dMin || !dMax) return [];
    const y0 = dMin.getUTCFullYear();
    const y1 = dMax.getUTCFullYear();
    const totalYears = y1 - y0 + 1;
    if (nRows <= 1) {
        return [[new Date(Date.UTC(y0, 0, 1)), new Date(Date.UTC(y1 + 1, 0, 1))]];
    }
    const bands = [];
    const step = Math.ceil(totalYears / nRows);
    for (let y = y0; y <= y1; y += step) {
        const end = Math.min(y + step, y1 + 1);
        bands.push([new Date(Date.UTC(y, 0, 1)), new Date(Date.UTC(end, 0, 1))]);
    }
    return bands;
}

// Partition the flat <circle> list inside g[aria-label="dot"] into one child
// <g data-dot-color="..."> per distinct fill color (~35-90 groups instead of
// 15,000+ individual circles) so linkLegendHighlight can highlight the hovered
// variant's empirical points and dim the rest at the group level in O(1).
function groupDotsByColor(svg) {
    const dotLayer = svg.querySelector('g[aria-label="dot"]');
    if (!dotLayer) return svg;
    const layerFill = dotLayer.getAttribute("fill") ?? "";
    const groups = new Map();
    for (const c of [...dotLayer.children]) {
        const fill = c.getAttribute("fill") ?? layerFill;
        let g = groups.get(fill);
        if (!g) {
            g = document.createElementNS("http://www.w3.org/2000/svg", "g");
            g.setAttribute("data-dot-color", fill);
            groups.set(fill, g);
        }
        g.appendChild(c);
    }
    dotLayer.setAttribute("data-dot-grouped", "true");
    dotLayer.append(...groups.values());
    return svg;
}

export function render(container, data, opts = {}) {
    const mode = opts.mode ?? "inline";
    const panelFont = mode === "slide" ? "14px" : "12px";
    const wideFont = mode === "slide" ? "15px" : "13px";
    const legendFont = mode === "slide" ? "15px" : "14px";
    const panelW = mode === "slide" ? 300 : 232;
    const panelH = mode === "slide" ? 190 : 150;
    const wideH = mode === "slide" ? 310 : 250;
    const stackedH = mode === "slide" ? 200 : 170;

    let useLogit = opts.logit === true;
    let lastWidth = 0;
    const lineThreshold = opts.lineThreshold ?? LINE_FREQ_THRESHOLD;
    const lineSlackDays = opts.lineSlackDays ?? LINE_SLACK_DAYS;

    const scale = colorScale(data.colors);
    const dated = data.seasonal.map((d) => ({
        ...d,
        date: d.date instanceof Date ? d.date : new Date(d.date),
    }));
    const hasVarying = dated.some((d) => typeof d.modeled_varying === "number");
    let fitnessModel = hasVarying && opts.fitness !== "constant" ? "varying" : "constant";
    const bySeason = d3.group(dated, (d) => d.timepoint);
    const seasons = [...bySeason.keys()].sort();
    const isContinuous = seasons.length === 1;
    const tickInterval = tickIntervalFor(dated);

    // Precompute continuous modeled line segments once so folding across rows
    // never drops support near a row boundary.
    const continuousRows = isContinuous ? bySeason.get(seasons[0]) : null;
    const continuousModeledByModel = isContinuous
        ? {
              constant: modeledLineRows(continuousRows, lineThreshold, lineSlackDays, "modeled", hasVarying),
              varying: hasVarying
                  ? modeledLineRows(continuousRows, lineThreshold, lineSlackDays, "modeled_varying", true)
                  : null,
          }
        : null;

    const root = document.createElement("div");
    container.appendChild(root);

    // Controls row: variant legend (left) + Constant/Varying toggle & Logit switch
    // (right). Built once so toggling only redraws the panels, not this row.
    const header = document.createElement("div");
    Object.assign(header.style, {
        display: "flex",
        alignItems: "flex-start",
        justifyContent: "space-between",
        gap: "16px",
        margin: "8px 0 4px",
    });
    const hasOther = dated.some((d) => d.variant === "other");
    const legend = buildLegend(scale, {
        orientation: "horizontal",
        fontSize: legendFont,
        extra: hasOther ? ["other"] : [],
    });
    Object.assign(legend.style, { flex: "1 1 auto", minWidth: "0", margin: "0" });
    const controls = document.createElement("div");
    Object.assign(controls.style, {
        display: "inline-flex",
        alignItems: "center",
        gap: "12px",
        flex: "0 0 auto",
    });
    if (hasVarying) controls.appendChild(buildFitnessToggle());
    controls.appendChild(buildLogitSwitch());
    header.append(legend, controls);
    root.appendChild(header);

    const grid = document.createElement("div");
    Object.assign(grid.style, { display: "grid", gap: `6px ${COL_GAP}px`, marginTop: "8px" });
    root.appendChild(grid);

    function buildFitnessToggle() {
        const wrap = document.createElement("div");
        wrap.setAttribute("role", "group");
        wrap.setAttribute("aria-label", "Fitness model");
        Object.assign(wrap.style, {
            display: "inline-flex",
            border: "1px solid #ccc",
            borderRadius: "5px",
            overflow: "hidden",
            fontSize: "13px",
            flex: "0 0 auto",
        });
        const buttons = [];
        [
            ["varying", "Varying fitness"],
            ["constant", "Constant fitness"],
        ].forEach(([key, label], i) => {
            const button = document.createElement("button");
            button.type = "button";
            button.textContent = label;
            Object.assign(button.style, {
                border: "none",
                borderLeft: i ? "1px solid #ccc" : "none",
                padding: "4px 11px",
                font: "inherit",
            });
            button.addEventListener("click", () => {
                if (fitnessModel === key) return;
                fitnessModel = key;
                sync();
                animateToggle();
            });
            buttons.push([key, button]);
            wrap.appendChild(button);
        });
        const sync = () => {
            for (const [key, button] of buttons) {
                const active = key === fitnessModel;
                button.setAttribute("aria-pressed", String(active));
                button.style.cursor = active ? "default" : "pointer";
                button.style.background = active ? "#333" : "#fff";
                button.style.color = active ? "#fff" : "#555";
            }
        };
        sync();
        return wrap;
    }

    function buildLogitSwitch() {
        const wrap = document.createElement("span");
        Object.assign(wrap.style, {
            display: "inline-flex",
            alignItems: "center",
            gap: "6px",
            fontSize: "13px",
            color: "#555",
            cursor: "pointer",
            userSelect: "none",
            flex: "0 0 auto",
            marginTop: "2px",
        });
        const label = document.createElement("span");
        label.textContent = "Logit";
        const track = document.createElement("span");
        Object.assign(track.style, {
            position: "relative",
            width: "30px",
            height: "16px",
            borderRadius: "8px",
            background: "#ccc",
            transition: "background 0.15s",
            flex: "0 0 auto",
        });
        const knob = document.createElement("span");
        Object.assign(knob.style, {
            position: "absolute",
            top: "2px",
            left: "2px",
            width: "12px",
            height: "12px",
            borderRadius: "50%",
            background: "#fff",
            boxShadow: "0 1px 2px rgba(0, 0, 0, 0.3)",
            transition: "left 0.15s",
        });
        track.appendChild(knob);
        wrap.append(label, track);
        const sync = () => {
            track.style.background = useLogit ? "#333" : "#ccc";
            knob.style.left = useLogit ? "16px" : "2px";
        };
        wrap.setAttribute("role", "switch");
        wrap.addEventListener("click", () => {
            useLogit = !useLogit;
            wrap.setAttribute("aria-checked", String(useLogit));
            sync();
            animateToggle();
        });
        wrap.setAttribute("aria-checked", String(useLogit));
        sync();
        return wrap;
    }

    function yAxisConfig() {
        return useLogit
            ? {
                  domain: [toLogit(FREQ_MIN), toLogit(FREQ_MAX)],
                  ticks: LOGIT_TICK_FREQS.map(toLogit),
                  tickFormat: (t) => pct(fromLogit(t)),
                  label: null,
              }
            : { domain: [0, 1], ticks: [0, 0.5, 1], tickFormat: ".0%", label: null };
    }

    function continuousPanelFor([lo, hi], width, height, stacked) {
        const t0 = +lo, t1 = +hi;
        const rows = continuousRows.filter((d) => +d.date >= t0 && +d.date <= t1);
        const activeModeled = continuousModeledByModel[fitnessModel] ?? continuousModeledByModel.constant;
        const modeledRows = activeModeled.filter((d) => +d.date >= t0 && +d.date <= t1);
        const empDots = rows.filter((d) => typeof d.empirical === "number" && d.empirical > 0);
        const modelKind = fitnessModel === "varying" ? "MLR (varying)" : "MLR";
        const tipPoints = [];
        for (const d of modeledRows)
            tipPoints.push({ variant: d.variant, date: d.date, value: d.modeledVal, kind: modelKind });
        for (const d of empDots)
            tipPoints.push({ variant: d.variant, date: d.date, value: d.empirical, kind: "empirical" });

        const yOf = (v) => (useLogit ? toLogit(clampFreq(v)) : v);
        const spanYears = (t1 - t0) / YEAR_MS;
        const yearStep = width < 480 && spanYears > 5 ? 2 : 1;
        const xTicks = d3.utcYear.every(yearStep);

        return Plot.plot({
            style: { fontSize: stacked ? panelFont : wideFont },
            width,
            height,
            marginLeft: 44,
            marginBottom: stacked ? 24 : 28,
            marginTop: 8,
            marginRight: 20,
            color: { type: "identity" },
            x: {
                type: "utc",
                domain: [lo, hi],
                ticks: xTicks,
                tickFormat: "%Y",
                label: null,
            },
            y: yAxisConfig(),
            marks: [
                Plot.frame({ anchor: "left", stroke: "#333" }),
                Plot.frame({ anchor: "bottom", stroke: "#333" }),
                Plot.line(modeledRows, {
                    x: "date",
                    y: (d) => yOf(d.modeledVal),
                    z: "seg",
                    stroke: (d) => scale.color(d.variant),
                    strokeWidth: stacked ? 1.3 : 1.5,
                }),
                Plot.dot(empDots, {
                    x: "date",
                    y: (d) => yOf(d.empirical),
                    fill: (d) => scale.color(d.variant),
                    r: stacked ? 1 : 1.1,
                    fillOpacity: 0.45,
                }),
                Plot.tip(
                    tipPoints,
                    Plot.pointer({
                        x: "date",
                        y: (d) => yOf(d.value),
                        title: (d) =>
                            `${scale.name(d.variant)}\n${d3.utcFormat("%Y-%m-%d")(d.date)}\n${d.kind} ${(d.value * 100).toFixed(1)}%`,
                    }),
                ),
            ],
        });
    }

    function panelFor(season) {
        const rows = bySeason.get(season);
        const field = fitnessModel === "varying" ? "modeled_varying" : "modeled";
        const modeledRows = modeledLineRows(rows, lineThreshold, lineSlackDays, field, hasVarying);
        const empDots = rows.filter((d) => typeof d.empirical === "number");
        const modelKind = fitnessModel === "varying" ? "MLR (varying)" : "MLR";
        const tipPoints = [];
        for (const d of modeledRows)
            tipPoints.push({ variant: d.variant, date: d.date, value: d.modeledVal, kind: modelKind });
        for (const d of empDots)
            tipPoints.push({ variant: d.variant, date: d.date, value: d.empirical, kind: "empirical" });
        const yOf = (v) => (useLogit ? toLogit(clampFreq(v)) : v);
        return Plot.plot({
            style: { fontSize: panelFont },
            width: panelW,
            height: panelH,
            marginLeft: 42,
            marginBottom: 22,
            marginTop: 6,
            marginRight: 28,
            color: { type: "identity" },
            x: { type: "utc", ticks: tickInterval, tickFormat: "%b %Y", nice: tickInterval, label: null },
            y: yAxisConfig(),
            marks: [
                Plot.frame({ anchor: "left", stroke: "#333" }),
                Plot.frame({ anchor: "bottom", stroke: "#333" }),
                Plot.line(modeledRows, {
                    x: "date",
                    y: (d) => yOf(d.modeledVal),
                    z: "seg",
                    stroke: (d) => scale.color(d.variant),
                    strokeWidth: 1.3,
                }),
                Plot.dot(empDots, {
                    x: "date",
                    y: (d) => yOf(d.empirical),
                    fill: (d) => scale.color(d.variant),
                    r: 1,
                    fillOpacity: 0.5,
                }),
                Plot.tip(
                    tipPoints,
                    Plot.pointer({
                        x: "date",
                        y: (d) => yOf(d.value),
                        title: (d) => `${scale.name(d.variant)}\n${d.kind} ${(d.value * 100).toFixed(1)}%`,
                    }),
                ),
            ],
        });
    }

    function buildPanels(totalWidth) {
        const panels = isContinuous
            ? (() => {
                  const stacked = totalWidth < FOLD_WIDTH;
                  const bands = continuousBands(continuousRows, stacked ? 2 : 1);
                  const h = stacked ? stackedH : wideH;
                  return bands.map((band) => continuousPanelFor(band, totalWidth, h, stacked));
              })()
            : seasons.map(panelFor);
        return panels.map(groupDotsByColor);
    }

    function draw(totalWidth) {
        lastWidth = totalWidth;
        if (isContinuous) {
            grid.style.gridTemplateColumns = "1fr";
            grid.style.gap = `${ROW_GAP}px 0`;
        } else {
            const cols = Math.max(1, Math.floor((totalWidth + COL_GAP) / (panelW + COL_GAP)));
            grid.style.gridTemplateColumns = `repeat(${cols}, 1fr)`;
            grid.style.gap = `6px ${COL_GAP}px`;
        }
        grid.replaceChildren(...buildPanels(totalWidth));
    }

    function measure() {
        const w = opts.width ?? Math.floor(container.clientWidth);
        return Math.max(panelW, w || (isContinuous ? 820 : panelW * 4));
    }

    // Swap a panel to the new y-mode with the marks gliding: render the new panel,
    // start its dots/lines at the old panel's positions, replace (the axis snaps to
    // the new scale), then transition cy / path-d to their final positions.
    function animatePanelSwap(oldPanel, newPanel, duration = 500) {
        const oldDots = oldPanel.querySelectorAll('g[aria-label="dot"] circle');
        const oldLines = oldPanel.querySelectorAll('g[aria-label="line"] path');
        const newDots = [...newPanel.querySelectorAll('g[aria-label="dot"] circle')];
        const newLines = [...newPanel.querySelectorAll('g[aria-label="line"] path')];
        const finalCy = newDots.map((c) => c.getAttribute("cy"));
        const finalD = newLines.map((p) => p.getAttribute("d"));
        const canMorphDots = oldDots.length === newDots.length;
        const canMorphLines =
            oldLines.length === newLines.length &&
            newLines.every((p, j) => p.getAttribute("stroke") === oldLines[j].getAttribute("stroke"));
        if (canMorphDots)
            newDots.forEach((c, j) => c.setAttribute("cy", oldDots[j].getAttribute("cy")));
        if (canMorphLines)
            newLines.forEach((p, j) => p.setAttribute("d", oldLines[j].getAttribute("d")));
        oldPanel.replaceWith(newPanel);
        if (canMorphDots && newDots.length)
            d3.selectAll(newDots).data(finalCy).transition().duration(duration).attr("cy", (d) => d);
        if (canMorphLines && newLines.length)
            d3.selectAll(newLines).data(finalD).transition().duration(duration).attr("d", (d) => d);
    }

    // Toggle the y-axis with points/lines gliding to their new positions.
    function animateToggle() {
        const oldPanels = [...grid.children];
        const newPanels = buildPanels(lastWidth || measure());
        const n = Math.min(oldPanels.length, newPanels.length);
        for (let i = 0; i < n; i++) animatePanelSwap(oldPanels[i], newPanels[i]);
    }

    draw(measure());
    const unlink = linkLegendHighlight(root, scale);

    return {
        element: root,
        resize(width) {
            draw(width ? Math.max(panelW, Math.floor(width)) : measure());
        },
        destroy() {
            unlink();
            root.remove();
        },
    };
}
