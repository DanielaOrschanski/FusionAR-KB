"use client";

import dynamic from "next/dynamic";
import type { PlotParams } from "react-plotly.js";

const Plotly = dynamic(() => import("react-plotly.js"), { ssr: false });

// eslint-disable-next-line @typescript-eslint/no-explicit-any
type Layout = Partial<PlotParams["layout"]> & Record<string, any>;

const layoutBase: Layout = {
  paper_bgcolor: "transparent",
  plot_bgcolor: "transparent",
  font: { family: "var(--font-geist-sans), system-ui", color: "#0f1c2e", size: 12 },
  margin: { t: 40, r: 20, b: 50, l: 50 },
  colorway: ["#0b4f8a", "#0d9488", "#7c3aed", "#d97706", "#dc2626", "#6366f1"],
};

export function Plot({ data, layout, className }: { data: PlotParams["data"]; layout?: Layout; className?: string }) {
  return (
    <div className={className}>
      <Plotly
        data={data}
        layout={{ ...layoutBase, ...layout }}
        config={{ displayModeBar: false, responsive: true }}
        style={{ width: "100%", height: "100%" }}
        useResizeHandler
      />
    </div>
  );
}
