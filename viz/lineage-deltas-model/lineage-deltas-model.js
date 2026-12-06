// Lineage-deltas multiple-regression view:
//   A — predicted-vs-observed scatter (colored continuously by daughter emergence date)
//   B — OLS coefficient table (four non-overlapping genome regions)
//   C — locally weighted partial slopes through time (Gaussian kernel, σ = 0.35 yr,
//       with ±1 SE ribbons) overlaid with per-calendar-year OLS estimates and 95% CIs
//
// An All / Early / Late toggle (matching the sibling lineage-deltas component)
// switches the active fit in A and B and highlights the active time span in C.
//
// data = {
//   seasons:        Array<string>,
//   date_range?:    [number, number],
//   late_from_date?: string,
//   linear_model:   { <group>: { terms: [{ term, key, label, estimate, se, t, p }],
//                                r_squared, n } },
//   slope_trends?:  { sigma_years: number,
//                     series: Array<{ date, decimal_year, term, key, label,
//                                     estimate, se, n_eff }> },
//   points:         Array<{ timepoint, origin_date?, origin_year?, period, parent,
//                            child, delta_log_fitness,
//                            values: { rbd, s1_nonrbd, orf1ab, accessory, ... } }>
// }
// opts = { mode?, width?, height?, initial? }
//
// Pure: no fetching, no ResizeObserver. The host owns data loading and resize.
// Returns { element, resize(width?, height?), destroy() }.

import * as Plot from "../lib/plot.js";
import * as d3 from "../lib/d3.js";
import { colorScale, buildLegend, linkLegendHighlight } from "../lib/colors.js";

const GAP = 16; // px between scatter and table
const TABLE_W = 240; // px table column width when laid out side by side
const TWO_COL_MIN = 560; // = TABLE_W + GAP + 304 min scatter; below this, panels stack
const DOT_OPACITY = 0.55;
const GROUP_LABELS = [
    ["all", "All"],
    ["early", "Early"],
    ["late", "Late"],
];

// Region colors consistent with the sibling lineage-delta-trends component.
const REGION_COLORS = {
    rbd: "#c44e52", // red
    s1_nonrbd: "#dd8452", // orange
    orf1ab: "#4c72b0", // blue
    accessory: "#55a868", // green
};
const FALLBACK_PALETTE = ["#c44e52", "#dd8452", "#4c72b0", "#55a868", "#8172b3"];

// Same blue(early)→red(late) ramp as the sibling lineage-deltas component.
const RAINBOW = [
    [0.0, "#781c87"],
    [0.3, "#4c90c0"],
    [0.5, "#5cba4f"],
    [0.7, "#dbc740"],
    [0.85, "#ef8a2b"],
    [1.0, "#d62f26"],
];

function padExtent([lo, hi], frac = 0.05) {
    if (lo === hi) return [lo - 1, hi + 1];
    const pad = (hi - lo) * frac;
    return [lo - pad, hi + pad];
}

function pearson(xs, ys) {
    const n = xs.length;
    let sx = 0, sy = 0, sxx = 0, syy = 0, sxy = 0;
    for (let i = 0; i < n; i++) {
        sx += xs[i]; sy += ys[i];
        sxx += xs[i] * xs[i]; syy += ys[i] * ys[i]; sxy += xs[i] * ys[i];
    }
    const dx = n * sxx - sx * sx, dy = n * syy - sy * sy;
    return dx > 0 && dy > 0 ? (n * sxy - sx * sy) / Math.sqrt(dx * dy) : null;
}

// Fixed 4 decimal places so every estimate shares the same precision.
function fmtEstimate(v) {
    if (v == null || !Number.isFinite(v)) return "—";
    return v.toFixed(4);
}

function makePanelLabel(letter) {
    const el = document.createElement("div");
    el.textContent = letter;
    Object.assign(el.style, {
        fontSize: "15px",
        fontWeight: "700",
        lineHeight: "1.2",
        color: "#111",
        marginBottom: "4px",
    });
    return el;
}

export function render(container, data, opts = {}) {
    const mode = opts.mode ?? "inline";
    const axisFont = mode === "slide" ? "14px" : "12px";
    let height = opts.height ?? (mode === "slide" ? 340 : 300);

    // Normalize the model map: accept either { group: {...} } or a bare { terms, ... }.
    const rawModels = data.linear_model ?? {};
    const models = rawModels.terms ? { all: rawModels } : rawModels;
    const states = GROUP_LABELS.filter(([k]) => models[k]);
    if (states.length === 0) states.push(["all", "All"]);
    let state = states.some(([k]) => k === opts.initial) ? opts.initial : states[0][0];

    const predictorTerms = (m) => (m?.terms ?? []).filter((t) => t.key);
    const interceptOf = (m) =>
        (m?.terms ?? []).find((t) => t.key == null)?.estimate ?? 0;
    const predictFor = (point, group) => {
        const m = models[group];
        let v = interceptOf(m);
        for (const t of predictorTerms(m)) v += t.estimate * (point.values[t.key] ?? 0);
        return v;
    };

    const rainbow = d3
        .scaleLinear()
        .domain(RAINBOW.map((d) => d[0]))
        .range(RAINBOW.map((d) => d[1]))
        .clamp(true);
    const seasonIndex = new Map((data.seasons ?? []).map((s, i) => [s, i]));
    const seasonSpan = Math.max(1, (data.seasons ?? []).length - 1);
    const rawPoints = data.points ?? [];
    const hasOriginYear = rawPoints.some((p) => typeof p.origin_year === "number");
    const yearExtent = hasOriginYear
        ? (data.date_range ??
            d3.extent(rawPoints.map((p) => p.origin_year).filter((v) => typeof v === "number")))
        : null;
    const yearLo = yearExtent ? Math.floor(yearExtent[0]) : 0;
    const yearHi = yearExtent ? Math.ceil(yearExtent[1]) : 1;
    const colorOf = (p) =>
        hasOriginYear && typeof p.origin_year === "number"
            ? rainbow((p.origin_year - yearLo) / Math.max(1e-6, yearHi - yearLo))
            : rainbow((seasonIndex.get(p.timepoint) ?? 0) / seasonSpan);

    // Need every predictor key the "all" model uses to recompute fitted values.
    const requiredKeys = predictorTerms(models.all ?? models[state]).map((t) => t.key);
    const pts = rawPoints
        .filter(
            (p) =>
                typeof p.delta_log_fitness === "number" &&
                requiredKeys.every((k) => typeof p.values?.[k] === "number"),
        )
        .map((p) => ({
            y: p.delta_log_fitness,
            values: p.values ?? {},
            period: p.period,
            timepoint: p.timepoint,
            origin_date: p.origin_date ?? null,
            parent: p.parent,
            child: p.child,
            color: colorOf(p),
        }));

    const activePoints = (group) =>
        group === "all" ? pts : pts.filter((p) => p.period === group);

    // Fixed domains across every toggle state so axes never jump.
    const xVals = [0];
    const yVals = [0];
    for (const p of pts) {
        yVals.push(p.y);
        for (const [g] of states) {
            if (g === "all" || p.period === g) xVals.push(predictFor(p, g));
        }
    }
    const xDomain = padExtent(d3.extent(xVals));
    const yDomain = padExtent(d3.extent(yVals));

    // Prepare Panel C (locally weighted partial slopes + yearly OLS bins) when present.
    const rawTrendSeries = data.slope_trends?.series ?? [];
    const rawYearly = data.slope_trends?.yearly ?? [];
    const hasTrends = rawTrendSeries.length > 0 || rawYearly.length > 0;
    const trendOrder = [];
    const trendLabelByKey = new Map();
    for (const d of [...rawTrendSeries, ...rawYearly]) {
        if (!trendLabelByKey.has(d.key)) {
            trendOrder.push(d.key);
            trendLabelByKey.set(d.key, d.label ?? d.key);
        }
    }
    const trendColors = trendOrder.map((key, i) => ({
        variant: key,
        color: REGION_COLORS[key] ?? FALLBACK_PALETTE[i % FALLBACK_PALETTE.length],
        display_name: trendLabelByKey.get(key),
        is_major: true,
        order: i,
    }));
    const trendScale = colorScale(trendColors);
    const trendSeries = rawTrendSeries.map((d) => ({
        date: d.date,
        dateObj: new Date(`${d.date}T00:00:00Z`),
        key: d.key,
        label: d.label ?? d.key,
        estimate: d.estimate,
        se: d.se,
        lo: d.estimate - d.se,
        hi: d.estimate + d.se,
        n_eff: d.n_eff,
        color: trendScale.color(d.key),
    }));
    // Small horizontal dodge (days) around each year midpoint so the 4 regions'
    // yearly dots and vertical 95% CI bars sit cleanly side by side.
    const DAY_MS = 86400000;
    const dodgeDays = new Map(
        trendOrder.map((k, i) => [k, (i - (trendOrder.length - 1) / 2) * 14]),
    );
    const yearlyPoints = rawYearly.map((d) => {
        const baseMs = new Date(`${d.date}T00:00:00Z`).getTime();
        const dateObj = new Date(baseMs + (dodgeDays.get(d.key) ?? 0) * DAY_MS);
        const half = d.ci_half ?? d.se;
        const binPeriod =
            d.period || (new Date(`${d.date}T00:00:00Z`) < splitDate ? "early" : "late");
        return {
            year: d.year ?? Number(d.date.slice(0, 4)),
            bin_label: d.bin_label ?? String(d.year ?? d.date.slice(0, 4)),
            period: binPeriod,
            date: d.date,
            dateObj,
            key: d.key,
            label: d.label ?? d.key,
            estimate: d.estimate,
            se: d.se,
            ci_half: half,
            lo: d.estimate - half,
            hi: d.estimate + half,
            n: Math.round(d.n_eff),
            color: trendScale.color(d.key),
        };
    });
    // Encode each vertical CI bar as a 2-point line segment with stroke=color
    // so linkLegendHighlight highlights both smooth curves and yearly CI bars.
    const yearlyCiSegments = yearlyPoints.flatMap((d) => [
        { segId: `${d.date}_${d.key}`, period: d.period, dateObj: d.dateObj, y: d.lo, color: d.color },
        { segId: `${d.date}_${d.key}`, period: d.period, dateObj: d.dateObj, y: d.hi, color: d.color },
    ]);
    const allTrendDates = [
        ...trendSeries.map((d) => d.dateObj),
        ...yearlyPoints.map((d) => d.dateObj),
    ];
    const trendDateExtent = hasTrends ? d3.extent(allTrendDates) : null;
    const trendYDom = hasTrends
        ? padExtent(
              d3.extent([
                  0,
                  ...trendSeries.map((d) => d.lo),
                  ...trendSeries.map((d) => d.hi),
                  ...yearlyPoints.map((d) => d.lo),
                  ...yearlyPoints.map((d) => d.hi),
              ]),
              0.08,
          )
        : [0, 0.1];
    const splitDate = data.late_from_date
        ? new Date(`${data.late_from_date}T00:00:00Z`)
        : new Date("2022-07-01T00:00:00Z");

    const root = document.createElement("div");
    const topSection = document.createElement("div");
    const trendSection = document.createElement("div");
    root.append(topSection);
    if (hasTrends) root.append(trendSection);
    container.appendChild(root);

    let lastWidth = 0;

    function measureWidth() {
        const w = opts.width ?? Math.floor(container.clientWidth);
        return Math.max(300, w || 820);
    }

    function buildTimeLegend() {
        const wrap = document.createElement("div");
        Object.assign(wrap.style, {
            display: "flex",
            alignItems: "center",
            gap: "8px",
            fontSize: "12px",
            color: "#555",
        });
        const first = document.createElement("span");
        first.textContent = data.seasons?.[0] ?? "";
        const bar = document.createElement("span");
        Object.assign(bar.style, {
            display: "inline-block",
            width: "110px",
            height: "10px",
            borderRadius: "2px",
            background: `linear-gradient(to right, ${[0, 0.25, 0.5, 0.75, 1]
                .map((t) => rainbow(t))
                .join(", ")})`,
        });
        const last = document.createElement("span");
        last.textContent = data.seasons?.[data.seasons.length - 1] ?? "";
        wrap.append(first, bar, last);
        return wrap;
    }

    function buildToggle() {
        const wrap = document.createElement("div");
        Object.assign(wrap.style, {
            display: "inline-flex",
            border: "1px solid #ccc",
            borderRadius: "5px",
            overflow: "hidden",
            fontSize: "13px",
        });
        states.forEach(([key, label], i) => {
            const active = key === state;
            const button = document.createElement("button");
            button.type = "button";
            button.textContent = label;
            Object.assign(button.style, {
                border: "none",
                borderLeft: i ? "1px solid #ccc" : "none",
                padding: "4px 12px",
                cursor: active ? "default" : "pointer",
                font: "inherit",
                background: active ? "#333" : "#fff",
                color: active ? "#fff" : "#555",
            });
            button.addEventListener("click", () => {
                if (state === key) return;
                state = key;
                draw(lastWidth || measureWidth());
            });
            wrap.appendChild(button);
        });
        return wrap;
    }

    function buildTable(group) {
        const m = models[group] ?? { terms: [], r_squared: null, n: null };
        const wrap = document.createElement("div");
        if (hasTrends) wrap.appendChild(makePanelLabel("B"));
        const table = document.createElement("table");
        table.className = "ldm-table";
        // Override press.css `table { margin: 1.5rem 0 }` so the table top-aligns with
        // the scatter, and shrink the font slightly.
        Object.assign(table.style, {
            marginTop: "0",
            marginBottom: "0",
            fontSize: "0.82rem",
        });

        const thead = document.createElement("thead");
        const headRow = document.createElement("tr");
        const headers = [
            ["Predictor", ""],
            ["Estimate", "num"],
        ];
        for (const [text, cls] of headers) {
            const th = document.createElement("th");
            th.textContent = text;
            if (cls) th.className = cls;
            headRow.appendChild(th);
        }
        thead.appendChild(headRow);
        table.appendChild(thead);

        const tbody = document.createElement("tbody");
        for (const term of m.terms ?? []) {
            const tr = document.createElement("tr");
            const cells = [
                [term.label ?? term.term, ""],
                [fmtEstimate(term.estimate), "num"],
            ];
            for (const [text, cls] of cells) {
                const td = document.createElement("td");
                td.textContent = text;
                if (cls) td.className = cls;
                tr.appendChild(td);
            }
            tbody.appendChild(tr);
        }
        table.appendChild(tbody);

        wrap.append(table);
        return wrap;
    }

    function buildScatter(group, panelW, panelH) {
        const m = models[group];
        const shown = activePoints(group).map((p) => ({
            x: predictFor(p, group),
            y: p.y,
            color: p.color,
            timepoint: p.timepoint,
            origin_date: p.origin_date,
            parent: p.parent,
            child: p.child,
        }));
        const lineLo = Math.max(xDomain[0], yDomain[0]);
        const lineHi = Math.min(xDomain[1], yDomain[1]);
        const line = [
            { x: lineLo, y: lineLo },
            { x: lineHi, y: lineHi },
        ];
        const rVal = pearson(shown.map((p) => p.x), shown.map((p) => p.y));
        const r2 = m?.r_squared;
        const statRows = [
            `r = ${rVal == null ? "n/a" : rVal.toFixed(2)}`,
            `R² = ${r2 == null ? "n/a" : r2.toFixed(2)}`,
            `n = ${m?.n ?? shown.length}`,
        ];
        const statFont = mode === "slide" ? 15 : 13;
        const statLineH = statFont * 1.5;

        const plot = Plot.plot({
            style: { fontSize: axisFont },
            width: panelW,
            height: panelH,
            marginLeft: 56,
            marginRight: 12,
            marginTop: 8,
            marginBottom: 42,
            color: { type: "identity" },
            x: {
                domain: xDomain,
                label: "Predicted change in fitness",
                labelAnchor: "center",
                labelArrow: "none",
            },
            y: {
                domain: yDomain,
                label: "Observed change in fitness",
                labelAnchor: "center",
                labelArrow: "none",
            },
            marks: [
                Plot.frame({ anchor: "left", stroke: "#333" }),
                Plot.frame({ anchor: "bottom", stroke: "#333" }),
                Plot.line(line, {
                    x: "x",
                    y: "y",
                    stroke: "#999",
                    strokeDasharray: "4,3",
                }),
                Plot.dot(shown, {
                    x: "x",
                    y: "y",
                    r: 3,
                    fill: "color",
                    fillOpacity: DOT_OPACITY,
                    stroke: "none",
                }),
                ...statRows.map((text, j) =>
                    Plot.text([text], {
                        frameAnchor: "top-left",
                        dx: 6,
                        dy: 6 + j * statLineH,
                        textAnchor: "start",
                        lineAnchor: "top",
                        fontSize: statFont,
                        fill: "#222",
                    }),
                ),
                Plot.tip(
                    shown,
                    Plot.pointer({
                        x: "x",
                        y: "y",
                        title: (d) =>
                            `${d.parent} → ${d.child}\n${d.origin_date ? `emerged ${d.origin_date}` : `season ${d.timepoint}`}\npredicted ${d.x.toFixed(3)}\nobserved ${d.y.toFixed(3)}`,
                    }),
                ),
            ],
        });
        // Italicize the leading r / R² / n symbol of each stat line.
        for (const t of plot.querySelectorAll('g[aria-label="text"] text')) {
            const s = t.textContent;
            if (!/^(R²|r|n) = /.test(s)) continue;
            const cut = s.indexOf(" = ");
            const sym = document.createElementNS("http://www.w3.org/2000/svg", "tspan");
            sym.setAttribute("font-style", "italic");
            sym.textContent = s.slice(0, cut);
            const rest = document.createElementNS("http://www.w3.org/2000/svg", "tspan");
            rest.textContent = s.slice(cut);
            t.replaceChildren(sym, rest);
        }
        return plot;
    }

    function buildTrends(totalWidth) {
        const trendH = Math.round(mode === "slide" ? 240 : 215);
        const isBinActive = (period) => state === "all" || period === state;

        const curveMarks = [];
        if (state === "all") {
            curveMarks.push(
                Plot.areaY(trendSeries, {
                    x: "dateObj",
                    y1: "lo",
                    y2: "hi",
                    z: "key",
                    fill: "color",
                    fillOpacity: 0.13,
                }),
                Plot.line(trendSeries, {
                    x: "dateObj",
                    y: "estimate",
                    z: "key",
                    stroke: "color",
                    strokeWidth: 2,
                }),
            );
        } else {
            const earlySeries = trendSeries.filter((d) => d.dateObj <= splitDate);
            const lateSeries = trendSeries.filter((d) => d.dateObj >= splitDate);
            const activeSeries = state === "early" ? earlySeries : lateSeries;
            const mutedSeries = state === "early" ? lateSeries : earlySeries;
            curveMarks.push(
                Plot.ruleX([splitDate], { stroke: "#bbb", strokeDasharray: "3,3" }),
                Plot.areaY(mutedSeries, {
                    x: "dateObj",
                    y1: "lo",
                    y2: "hi",
                    z: "key",
                    fill: "color",
                    fillOpacity: 0.04,
                }),
                Plot.line(mutedSeries, {
                    x: "dateObj",
                    y: "estimate",
                    z: "key",
                    stroke: "color",
                    strokeWidth: 1.8,
                    strokeOpacity: 0.22,
                }),
                Plot.areaY(activeSeries, {
                    x: "dateObj",
                    y1: "lo",
                    y2: "hi",
                    z: "key",
                    fill: "color",
                    fillOpacity: 0.13,
                }),
                Plot.line(activeSeries, {
                    x: "dateObj",
                    y: "estimate",
                    z: "key",
                    stroke: "color",
                    strokeWidth: 2,
                }),
            );
        }

        const activeCi = yearlyCiSegments.filter((d) => isBinActive(d.period));
        const mutedCi = yearlyCiSegments.filter((d) => !isBinActive(d.period));
        const yearlyMarks = [];
        if (mutedCi.length) {
            yearlyMarks.push(
                Plot.line(mutedCi, {
                    x: "dateObj",
                    y: "y",
                    z: "segId",
                    stroke: "color",
                    strokeWidth: 1.4,
                    strokeOpacity: 0.18,
                }),
            );
        }
        if (activeCi.length) {
            yearlyMarks.push(
                Plot.line(activeCi, {
                    x: "dateObj",
                    y: "y",
                    z: "segId",
                    stroke: "color",
                    strokeWidth: 1.4,
                    strokeOpacity: 0.75,
                }),
            );
        }
        if (yearlyPoints.length) {
            yearlyMarks.push(
                Plot.dot(yearlyPoints, {
                    x: "dateObj",
                    y: "estimate",
                    fill: "color",
                    fillOpacity: (d) => (isBinActive(d.period) ? 1 : 0.22),
                    r: 3.4,
                    stroke: "white",
                    strokeOpacity: (d) => (isBinActive(d.period) ? 1 : 0.25),
                    strokeWidth: 0.8,
                }),
            );
        }

        return Plot.plot({
            style: { fontSize: axisFont },
            width: totalWidth,
            height: trendH,
            marginLeft: 56,
            marginRight: 14,
            marginTop: 8,
            marginBottom: 32,
            color: { type: "identity" },
            x: {
                type: "utc",
                domain: trendDateExtent,
                label: null,
            },
            y: {
                domain: trendYDom,
                label: "Partial slope",
                labelAnchor: "center",
                labelArrow: "none",
            },
            marks: [
                Plot.frame({ anchor: "left", stroke: "#333" }),
                Plot.frame({ anchor: "bottom", stroke: "#333" }),
                Plot.ruleY([0], { stroke: "#bbb", strokeDasharray: "3,3" }),
                ...curveMarks,
                ...yearlyMarks,
                Plot.tip(
                    [
                        ...yearlyPoints.map((d) => ({
                            dateObj: d.dateObj,
                            estimate: d.estimate,
                            tipText: `${d.label} (${d.bin_label}, n = ${d.n})\nβ = ${d.estimate.toFixed(4)} (95% CI ${d.lo.toFixed(3)} to ${d.hi.toFixed(3)})`,
                        })),
                        ...trendSeries.map((d) => ({
                            dateObj: d.dateObj,
                            estimate: d.estimate,
                            tipText: `${d.label} (${d.date.slice(0, 7)})\nβ = ${d.estimate.toFixed(4)} ± ${d.se.toFixed(4)}\nn_eff = ${d.n_eff.toFixed(0)}`,
                        })),
                    ],
                    Plot.pointer({
                        x: "dateObj",
                        y: "estimate",
                        title: (d) => d.tipText,
                    }),
                ),
            ],
        });
    }

    function draw(totalWidth) {
        lastWidth = totalWidth;
        topSection.replaceChildren();

        const header = document.createElement("div");
        Object.assign(header.style, {
            display: "flex",
            justifyContent: "space-between",
            alignItems: "center",
            gap: "16px",
            flexWrap: "wrap",
            margin: "0 0 6px",
        });
        header.append(buildTimeLegend());
        if (states.length > 1) header.append(buildToggle());
        topSection.appendChild(header);

        // CSS grid (not wrapping flex): scatter (A) in a shrinkable left column,
        // table (B) fixed-width on the right.
        const twoCol = totalWidth >= TWO_COL_MIN;
        const grid = document.createElement("div");
        Object.assign(grid.style, {
            display: "grid",
            gridTemplateColumns: twoCol ? `minmax(0, 1fr) ${TABLE_W}px` : "minmax(0, 1fr)",
            gap: `${GAP}px`,
            alignItems: "start",
            marginTop: "4px",
        });

        const scatterW = twoCol
            ? Math.max(300, totalWidth - TABLE_W - GAP)
            : totalWidth;
        const panelH = Math.round(Math.min(height, Math.max(240, scatterW * 0.8)));
        const scatterWrap = document.createElement("div");
        scatterWrap.style.minWidth = "0";
        if (hasTrends) scatterWrap.appendChild(makePanelLabel("A"));
        scatterWrap.appendChild(buildScatter(state, scatterW, panelH));

        grid.append(scatterWrap, buildTable(state));
        topSection.appendChild(grid);

        if (hasTrends) {
            trendSection.replaceChildren();
            Object.assign(trendSection.style, { marginTop: "18px" });
            const cHeader = document.createElement("div");
            Object.assign(cHeader.style, {
                display: "flex",
                justifyContent: "space-between",
                alignItems: "center",
                gap: "12px",
                flexWrap: "wrap",
                marginBottom: "4px",
            });
            const cLabel = makePanelLabel("C");
            cLabel.style.marginBottom = "0";
            cHeader.append(
                cLabel,
                buildLegend(trendScale, { orientation: "horizontal", fontSize: "13px" }),
            );
            trendSection.append(cHeader, buildTrends(totalWidth));
        }
    }

    draw(measureWidth());
    const unlinkTrends = hasTrends ? linkLegendHighlight(trendSection, trendScale) : null;

    return {
        element: root,
        resize(width, newHeight) {
            if (newHeight) height = newHeight;
            draw(width ? Math.max(300, Math.floor(width)) : measureWidth());
        },
        destroy() {
            unlinkTrends?.();
            root.remove();
        },
    };
}
