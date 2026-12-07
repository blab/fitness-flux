// Frequency–fitness phase portrait: each variant is one trajectory through
// (empirical frequency, relative fitness) space, drawn in time order. A variant
// emerges at low frequency / high relative fitness (top-left), arcs right and
// down to ~0 relative fitness near its peak frequency, then falls back down and
// left as it is outcompeted. Lines only — no blobs, no points.
//
//   • x — empirical frequency on a logit scale (spreads the low/high tails).
//   • y — log fitness relative to the daily population mean:
//         log_fitness_i − log(f̄(t)), with f̄(t) = Σ_i x_i e^{log_fitness_i} / Σ_i x_i.
//
// Same data as the time-vs-fitness component, plotted differently.
//
// data = {
//   fitnessFlux: Array<{ variant, date (ISO string), log_fitness (number), log_fitness_varying?: (number), emp_freq (number) }>,
//   colors:      Array<{ variant, color, display_name, is_major, order }>
// }
// opts = { mode?: "inline"|"slide"|"dashboard", fitness?: "constant"|"varying", width?, height? }
//
// Pure: no fetching, no ResizeObserver. The host owns data loading and resize.
// Returns { element, resize(width?, height?), destroy() }.

import * as Plot from "../lib/plot.js";
import * as d3 from "../lib/d3.js";
import { colorScale, buildLegend, linkLegendHighlight } from "../lib/colors.js";

const GAP = 16; // px between plot and legend
const MIN_PLOT = 360; // px below which the legend folds under

// Logit x-axis: clamp frequency into (1%, 99%) so the transform stays finite,
// with gridline ticks at human-readable frequencies.
const FREQ_MIN = 0.01;
const FREQ_MAX = 0.99;
const LOGIT_TICK_FREQS = [0.01, 0.1, 0.5, 0.9, 0.99];
const toLogit = (p) => Math.log(p / (1 - p));
const fromLogit = (t) => 1 / (1 + Math.exp(-t));
const clampFreq = (p) => Math.min(FREQ_MAX, Math.max(FREQ_MIN, p));
const pct = d3.format(".0%");

export function render(container, data, opts = {}) {
    const mode = opts.mode ?? "inline";
    const axisFont = mode === "slide" ? "16px" : "14px";
    const legendFont = mode === "slide" ? "15px" : "14px";
    let height = opts.height ?? (mode === "slide" ? 480 : 430);

    const scale = colorScale(data.colors);
    const hasVarying = data.fitnessFlux.some((d) => typeof d.log_fitness_varying === "number");
    let fitnessModel = hasVarying && opts.fitness !== "constant" ? "varying" : "constant";
    // Sort ascending by date so each variant's line is drawn in time order: the
    // trajectory loops right-then-left, so input order (not an x-sort) matters.
    const points = data.fitnessFlux
        .map((d) => ({
            variant: d.variant,
            date: d.date instanceof Date ? d.date : new Date(d.date),
            empFreq: d.emp_freq,
            logFitness: d.log_fitness,
            logFitnessVarying: typeof d.log_fitness_varying === "number" ? d.log_fitness_varying : d.log_fitness,
        }))
        .sort((a, b) => a.date - b.date);

    // Per-day population mean log fitness: log( Σ x_i e^{f_i} / Σ x_i ).
    // Normalized by Σ x_i since the >1% data cutoff leaves daily sums a touch under 1.
    const byDate = d3.group(points, (d) => +d.date);
    function buildLogBarF(fitOf) {
        const out = new Map();
        for (const [date, rows] of byDate) {
            let num = 0, den = 0;
            for (const r of rows) {
                num += r.empFreq * Math.exp(fitOf(r));
                den += r.empFreq;
            }
            if (den > 0) out.set(date, Math.log(num / den));
        }
        return out;
    }
    const logBarFByModel = {
        constant: buildLogBarF((d) => d.logFitness),
        varying: hasVarying ? buildLogBarF((d) => d.logFitnessVarying) : null,
    };
    const relConstant = (d) => d.logFitness - logBarFByModel.constant.get(+d.date);
    const relVarying = (d) => d.logFitnessVarying - logBarFByModel.varying.get(+d.date);
    const relOf = (d) => (fitnessModel === "varying" && hasVarying ? relVarying(d) : relConstant(d));
    const [yLoC, yHiC] = d3.extent(points, relConstant);
    const [yLoV, yHiV] = hasVarying ? d3.extent(points, relVarying) : [yLoC, yHiC];
    const yDomain = [Math.min(yLoC, yLoV), Math.max(yHiC, yHiV)];
    const xOf = (d) => toLogit(clampFreq(d.empFreq));

    const root = document.createElement("div");
    container.appendChild(root);

    let lastWidth = 0;

    function measureWidth() {
        const w = opts.width ?? Math.floor(container.clientWidth);
        return Math.max(MIN_PLOT, w || 820);
    }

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
        [
            ["varying", "Varying fitness"],
            ["constant", "Constant fitness"],
        ].forEach(([key, label], i) => {
            const active = key === fitnessModel;
            const button = document.createElement("button");
            button.type = "button";
            button.textContent = label;
            button.setAttribute("aria-pressed", String(active));
            Object.assign(button.style, {
                border: "none",
                borderLeft: i ? "1px solid #ccc" : "none",
                padding: "4px 11px",
                cursor: active ? "default" : "pointer",
                font: "inherit",
                background: active ? "#333" : "#fff",
                color: active ? "#fff" : "#555",
            });
            button.addEventListener("click", () => {
                if (fitnessModel === key) return;
                fitnessModel = key;
                animateToggle();
            });
            wrap.appendChild(button);
        });
        return wrap;
    }

    function draw(totalWidth) {
        lastWidth = totalWidth;
        root.replaceChildren();

        if (hasVarying) {
            const header = document.createElement("div");
            Object.assign(header.style, {
                display: "flex",
                justifyContent: "flex-end",
                alignItems: "center",
                margin: "0 0 4px",
            });
            header.appendChild(buildFitnessToggle());
            root.appendChild(header);
        }

        const figRow = document.createElement("div");
        Object.assign(figRow.style, {
            display: "flex",
            alignItems: "flex-start",
            gap: `${GAP}px`,
            // nowrap: the sideBySide logic below owns the beside/fold decision.
            // With wrap, the sub-pixel gap between the floored plotWidth and the
            // fractional legend.offsetWidth overflows the row by <1px and silently
            // drops the legend under the plot — at any width.
            flexWrap: "nowrap",
        });
        root.appendChild(figRow);

        const plotHolder = document.createElement("div");
        Object.assign(plotHolder.style, {
            flex: "1 1 auto",
            minWidth: "0",
            overflowX: "auto",
            marginTop: "12px",
        });

        // Measure the vertical legend to decide whether it fits beside the plot.
        let legend = buildLegend(scale, { orientation: "vertical", fontSize: legendFont });
        figRow.append(plotHolder, legend);
        const legendWidth = legend.offsetWidth;
        const sideBySide = totalWidth - legendWidth - GAP >= MIN_PLOT;

        let plotWidth;
        if (sideBySide) {
            figRow.style.flexDirection = "row";
            legend.style.marginTop = "20px"; // align legend top with the plot frame
            plotWidth = Math.max(MIN_PLOT, Math.floor(totalWidth - legendWidth - GAP));
        } else {
            figRow.style.flexDirection = "column";
            legend.remove();
            legend = buildLegend(scale, { orientation: "horizontal", fontSize: legendFont });
            legend.style.marginTop = "8px";
            figRow.appendChild(legend);
            plotWidth = Math.max(MIN_PLOT, Math.floor(totalWidth));
        }

        plotHolder.replaceChildren(
            Plot.plot({
                style: { fontSize: axisFont },
                width: plotWidth,
                height,
                marginTop: 20,
                marginLeft: 58,
                marginBottom: 40,
                marginRight: 12,
                color: { type: "identity" },
                x: {
                    domain: [toLogit(FREQ_MIN), toLogit(FREQ_MAX)],
                    ticks: LOGIT_TICK_FREQS.map(toLogit),
                    tickFormat: (t) => pct(fromLogit(t)),
                    label: "Clade frequency",
                    labelAnchor: "center",
                    labelArrow: "none",
                },
                y: {
                    domain: yDomain,
                    nice: true,
                    label: "Relative fitness to population average",
                    labelAnchor: "center",
                    labelArrow: "none",
                },
                marks: [
                    Plot.frame({ anchor: "left", stroke: "#333" }),
                    Plot.frame({ anchor: "bottom", stroke: "#333" }),
                    // Population mean: variants above 0 are fitter than average.
                    Plot.ruleY([0], { stroke: "#bbb", strokeDasharray: "3,3" }),
                    Plot.line(points, {
                        x: xOf,
                        y: relOf,
                        z: "variant",
                        stroke: (d) => scale.color(d.variant),
                        strokeWidth: 1.5,
                        strokeOpacity: 0.85,
                        curve: "basis",
                    }),
                    Plot.tip(
                        points,
                        Plot.pointer({
                            x: xOf,
                            y: relOf,
                            title: (d) =>
                                `${scale.name(d.variant)}\ndate ${d3.utcFormat("%Y-%m-%d")(d.date)}\nfrequency ${(d.empFreq * 100).toFixed(1)}%\nrelative fitness ${relOf(d).toFixed(2)}`,
                        }),
                    ),
                ],
            }),
        );
    }

    function animateToggle(duration = 500) {
        const oldLines = [...root.querySelectorAll('g[aria-label="line"] path')].map((p) => p.getAttribute("d"));
        draw(lastWidth || measureWidth());
        const linePaths = [...root.querySelectorAll('g[aria-label="line"] path')];
        const finalLines = linePaths.map((p) => p.getAttribute("d"));
        if (oldLines.length === linePaths.length && linePaths.length) {
            linePaths.forEach((p, j) => p.setAttribute("d", oldLines[j]));
            d3.selectAll(linePaths).data(finalLines).transition().duration(duration).attr("d", (d) => d);
        }
    }

    draw(measureWidth());
    const unlink = linkLegendHighlight(root, scale);

    return {
        element: root,
        resize(width, newHeight) {
            if (newHeight) height = newHeight;
            draw(width ? Math.max(MIN_PLOT, Math.floor(width)) : measureWidth());
        },
        destroy() {
            unlink();
            root.remove();
        },
    };
}
