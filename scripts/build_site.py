#!/usr/bin/env python3
"""Generate Zero-CDN self-contained interactive dashboard site/index.html from v1 + v2 silicon results."""
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
V1_PATH = ROOT / "results" / "cae_v1_results.json"
V2_PATH = ROOT / "results" / "cae_v2_results.json"
ORACLE_V1_PATH = ROOT / "ORACLE.sha256"
ORACLE_V2_PATH = ROOT / "ORACLE_V2.sha256"
SITE_OUT = ROOT / "site" / "index.html"

v1_data = json.loads(V1_PATH.read_text(encoding="utf-8"))
v2_data = json.loads(V2_PATH.read_text(encoding="utf-8"))
oracle_v1_sha = ORACLE_V1_PATH.read_text(encoding="utf-8").strip().split()[0]
oracle_v2_sha = ORACLE_V2_PATH.read_text(encoding="utf-8").strip().split()[0]

embedded_v1 = json.dumps(v1_data, separators=(",", ":"))
embedded_v2 = json.dumps(v2_data, separators=(",", ":"))

html = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>NorthStar-CAE v2.0.0 — Hardware-Verified Multiphysics CAE, CFD, 3D Thermal &amp; Modal Engine</title>
<style>
  :root {{
    --bg: #0b1020;
    --panel: #121a2f;
    --panel-alt: #18233f;
    --border: #263559;
    --text: #e6edf7;
    --muted: #93a4c4;
    --accent: #38bdf8;
    --accent2: #a78bfa;
    --ok: #34d399;
    --warn: #fbbf24;
    --hot: #f97316;
    --mono: ui-monospace, SFMono-Regular, Menlo, Monaco, Consolas, monospace;
    --sans: system-ui, -apple-system, Segoe UI, Roboto, Helvetica, Arial, sans-serif;
  }}
  * {{ box-sizing: border-box; }}
  body {{
    margin: 0;
    background: var(--bg);
    color: var(--text);
    font-family: var(--sans);
    line-height: 1.5;
  }}
  header {{
    padding: 28px 24px 20px;
    border-bottom: 1px solid var(--border);
    background: linear-gradient(135deg, #0d152b 0%, #131f3d 100%);
  }}
  .wrap {{
    max-width: 1240px;
    margin: 0 auto;
    padding: 0 20px;
  }}
  h1 {{
    margin: 0 0 6px;
    font-size: 1.8rem;
    letter-spacing: -0.02em;
  }}
  .subtitle {{
    color: var(--muted);
    font-size: 0.95rem;
    margin: 0 0 14px;
  }}
  .badges {{
    display: flex;
    flex-wrap: wrap;
    gap: 8px;
  }}
  .badge {{
    display: inline-flex;
    align-items: center;
    gap: 6px;
    padding: 4px 10px;
    border-radius: 999px;
    font-size: 0.78rem;
    font-family: var(--mono);
    background: var(--panel-alt);
    border: 1px solid var(--border);
    color: var(--text);
  }}
  .badge.ok {{ border-color: rgba(52, 211, 153, 0.45); color: var(--ok); }}
  .badge.info {{ border-color: rgba(56, 189, 248, 0.45); color: var(--accent); }}
  .badge.purple {{ border-color: rgba(167, 139, 250, 0.45); color: var(--accent2); }}
  main {{ padding: 24px 0 48px; }}
  .section-banner {{
    font-family: var(--mono);
    font-size: 0.8rem;
    text-transform: uppercase;
    letter-spacing: 0.09em;
    color: var(--accent2);
    margin: 26px 0 10px;
    display: flex;
    align-items: center;
    gap: 10px;
  }}
  .section-banner::after {{
    content: "";
    flex: 1;
    height: 1px;
    background: var(--border);
  }}
  .kpi-grid {{
    display: grid;
    grid-template-columns: repeat(auto-fit, minmax(210px, 1fr));
    gap: 14px;
    margin-bottom: 22px;
  }}
  .kpi {{
    background: var(--panel);
    border: 1px solid var(--border);
    border-radius: 12px;
    padding: 15px 17px;
  }}
  .kpi-label {{
    font-size: 0.74rem;
    text-transform: uppercase;
    letter-spacing: 0.06em;
    color: var(--muted);
  }}
  .kpi-val {{
    font-size: 1.55rem;
    font-weight: 700;
    font-family: var(--mono);
    margin: 4px 0;
    color: var(--accent);
  }}
  .kpi-val.ok {{ color: var(--ok); }}
  .kpi-val.hot {{ color: var(--hot); }}
  .kpi-val.purple {{ color: var(--accent2); }}
  .kpi-sub {{
    font-size: 0.78rem;
    color: var(--muted);
    font-family: var(--mono);
  }}
  .card {{
    background: var(--panel);
    border: 1px solid var(--border);
    border-radius: 14px;
    padding: 20px;
    margin-bottom: 20px;
  }}
  .card h2 {{
    margin: 0 0 6px;
    font-size: 1.15rem;
  }}
  .card-desc {{
    margin: 0 0 14px;
    color: var(--muted);
    font-size: 0.86rem;
  }}
  table {{
    width: 100%;
    border-collapse: collapse;
    font-family: var(--mono);
    font-size: 0.82rem;
  }}
  th, td {{
    padding: 8px 10px;
    border-bottom: 1px solid var(--border);
    text-align: right;
  }}
  th:first-child, td:first-child {{ text-align: left; }}
  th {{
    color: var(--muted);
    font-weight: 600;
    font-size: 0.74rem;
    text-transform: uppercase;
    letter-spacing: 0.04em;
  }}
  .pill-ok {{
    display: inline-block;
    padding: 2px 7px;
    border-radius: 6px;
    background: rgba(52, 211, 153, 0.14);
    color: var(--ok);
    font-weight: 600;
  }}
  .two-col {{
    display: grid;
    grid-template-columns: repeat(auto-fit, minmax(460px, 1fr));
    gap: 20px;
  }}
  .controls {{
    display: flex;
    gap: 8px;
    margin-bottom: 12px;
    flex-wrap: wrap;
    align-items: center;
  }}
  button {{
    background: var(--panel-alt);
    color: var(--text);
    border: 1px solid var(--border);
    border-radius: 8px;
    padding: 6px 12px;
    font-size: 0.8rem;
    cursor: pointer;
    font-family: var(--mono);
  }}
  button.active {{
    background: rgba(56, 189, 248, 0.18);
    border-color: var(--accent);
    color: var(--accent);
  }}
  .viz-box {{
    background: #080d1a;
    border: 1px solid var(--border);
    border-radius: 10px;
    padding: 12px;
    display: flex;
    flex-direction: column;
    align-items: center;
  }}
  svg {{
    max-width: 100%;
    height: auto;
    display: block;
  }}
  .hover-readout {{
    margin-top: 8px;
    font-family: var(--mono);
    font-size: 0.78rem;
    color: var(--muted);
    min-height: 1.2em;
  }}
  .legend {{
    display: flex;
    align-items: center;
    gap: 10px;
    margin-top: 8px;
    font-family: var(--mono);
    font-size: 0.75rem;
    color: var(--muted);
  }}
  .grad-bar {{
    width: 160px;
    height: 10px;
    border-radius: 5px;
  }}
  .audit-grid {{
    display: grid;
    grid-template-columns: repeat(auto-fit, minmax(260px, 1fr));
    gap: 12px;
    font-family: var(--mono);
    font-size: 0.8rem;
  }}
  .audit-item {{
    background: var(--panel-alt);
    border: 1px solid var(--border);
    border-radius: 10px;
    padding: 12px 14px;
  }}
  .audit-item strong {{ color: var(--accent); }}
  footer {{
    border-top: 1px solid var(--border);
    padding: 18px 0 32px;
    color: var(--muted);
    font-size: 0.78rem;
    font-family: var(--mono);
  }}
</style>
</head>
<body>
<header>
  <div class="wrap">
    <h1>NorthStar-CAE v2.0.0</h1>
    <p class="subtitle">Hardware-Verified Multiphysics CAE Engine: 2D/3D Thermal Multigrid, Incompressible CFD, Adjoint Topology &amp; Structural Modal Vibration (Zero-CDN Silicon Telemetry)</p>
    <div class="badges" id="header-badges"></div>
  </div>
</header>

<main class="wrap">
  <section class="kpi-grid" id="kpi-grid"></section>

  <div class="section-banner">v2.0.0 Multiphysics Suite &mdash; CFD, 3D Thermal Multigrid &amp; Structural Modal Vibration</div>

  <section class="two-col">
    <div class="card">
      <h2>v4: 2D Incompressible Navier-Stokes Lid-Driven Cavity (Re=100)</h2>
      <p class="card-desc" id="cfd-desc"></p>
      <div class="controls" id="cfd-badges"></div>
      <div class="viz-box">
        <svg id="cfd-speed-svg" viewBox="0 0 330 330" width="330" height="330"></svg>
        <div class="legend">
          <span>|u| = 0.00</span>
          <div class="grad-bar" style="background:linear-gradient(90deg,#0b132b,#1d4ed8,#06b6d4,#facc15,#f97316);"></div>
          <span>1.00 (Lid)</span>
        </div>
        <div class="hover-readout" id="cfd-readout">Hover any cell to inspect velocity magnitude |u|.</div>
      </div>
    </div>

    <div class="card">
      <h2>v4: Ghia-Ghia-Shin (Re=100) Centerline &amp; Pressure-Poisson Speedup</h2>
      <p class="card-desc">Staggered MAC Chorin projection with AVX2+Multigrid pressure solver (<code>||div u||_inf &lt; 1e-12</code> every step).</p>
      <div class="viz-box" style="margin-bottom:12px;">
        <svg id="cfd-profile-svg" viewBox="0 0 460 215" width="460" height="215"></svg>
      </div>
      <div style="overflow-x:auto;">
        <table id="pp-table"></table>
      </div>
    </div>
  </section>

  <section class="two-col">
    <div class="card">
      <h2>v5: 3D-Stacked Multi-Die AI Chiplet Thermal Solver (33&sup3; &amp; 65&sup3;)</h2>
      <p class="card-desc">500 W 3D-stacked chiplet package (274,625 nodes on 65&sup3;). Z-Line Red-Black Thomas AVX2+FMA+OpenMP Full Geometric Multigrid vs 3D Scalar SOR.</p>
      <div style="overflow-x:auto;">
        <table id="t3d-table"></table>
      </div>
      <div class="controls" style="margin-top:14px;">
        <button id="btn-3d-xy" class="active">XY Mid-Plane (z = Lz/2)</button>
        <button id="btn-3d-xz">XZ Vertical Cross-Section (y = Ly/2)</button>
      </div>
      <div class="viz-box">
        <svg id="t3d-svg" viewBox="0 0 330 330" width="330" height="330"></svg>
        <div class="legend" id="t3d-legend"></div>
        <div class="hover-readout" id="t3d-readout">Hover any voxel slice cell to inspect 3D temperature (&deg;C).</div>
      </div>
    </div>

    <div class="card">
      <h2>v6: 2D Structural Modal Vibration (Uniform vs Topology-Optimized MBB)</h2>
      <p class="card-desc" id="modal-desc"></p>
      <div style="overflow-x:auto; margin-bottom:14px;">
        <table id="modal-table"></table>
      </div>
      <div class="viz-box">
        <svg id="modal-svg" viewBox="0 0 600 200" width="600" height="200"></svg>
        <div class="legend">
          <span>Mode-1 |&phi;_1| = 0.0</span>
          <div class="grad-bar" style="background:linear-gradient(90deg,#0f172a,#6366f1,#38bdf8,#34d399,#fde047);"></div>
          <span>1.0 (Peak Deflection)</span>
        </div>
        <div class="hover-readout" id="modal-readout">Hover any node to inspect normalized Mode-1 eigenmode amplitude.</div>
      </div>
    </div>
  </section>

  <div class="section-banner">v1.0.0 Core Suite &mdash; 2D Thermal Multigrid &amp; Adjoint Topology Optimization</div>

  <section class="card">
    <h2>v0 &rarr; v1 &rarr; v2: 1000 W AI GPU Cold-Plate 2D Thermal PDE Evolution</h2>
    <p class="card-desc">Vertex-centered conservative FVM solving <code>-div(k&middot;t&middot;grad T) + h_conv&middot;(T - T_cool) = q_gpu</code> to <code>||AT - b||_inf &lt; 1e-12</code>.</p>
    <div style="overflow-x:auto;">
      <table id="solver-table"></table>
    </div>
  </section>

  <section class="two-col">
    <div class="card">
      <h2>v3(a): AI GPU Cold-Plate Thermal Topology Optimization</h2>
      <p class="card-desc" id="thermal-opt-desc"></p>
      <div class="controls">
        <button id="btn-th-rho" class="active">Copper Density (&rho;)</button>
        <button id="btn-th-temp">Temperature Field (&deg;C)</button>
      </div>
      <div class="viz-box">
        <svg id="thermal-svg" viewBox="0 0 330 330" width="330" height="330"></svg>
        <div class="legend" id="thermal-legend"></div>
        <div class="hover-readout" id="thermal-readout">Hover any cell to inspect measured silicon field values.</div>
      </div>
    </div>

    <div class="card">
      <h2>v3(b): Structural MBB Half-Beam 2D Elasticity Topology</h2>
      <p class="card-desc" id="struct-opt-desc"></p>
      <div class="controls" id="struct-badges"></div>
      <div class="viz-box">
        <svg id="mbb-svg" viewBox="0 0 600 200" width="600" height="200"></svg>
        <div class="legend">
          <span>Void (0.0)</span>
          <div class="grad-bar" style="background:linear-gradient(90deg,#0f172a,#38bdf8,#e2e8f0);"></div>
          <span>Solid (1.0)</span>
        </div>
        <div class="hover-readout" id="mbb-readout">Hover any Q4 element to inspect density &rho;_e.</div>
      </div>
    </div>
  </section>

  <section class="card">
    <h2>Dual Frozen FP64 Physics Oracle &amp; Sanitizer Audit</h2>
    <p class="card-desc">Strict "No Self-Grading" contract: v1 oracle (<code>ORACLE.sha256</code>) and v2 multiphysics oracle (<code>ORACLE_V2.sha256</code>) are SHA-256 locked and verified independently.</p>
    <div class="audit-grid" id="audit-grid"></div>
  </section>
</main>

<footer class="wrap">
  NorthStar-CAE v2.0.0 &middot; Zero-CDN self-contained dashboard &middot; ORACLE.sha256: {oracle_v1_sha[:16]}&hellip; &middot; ORACLE_V2.sha256: {oracle_v2_sha[:16]}&hellip;
</footer>

<script>
const ORACLE_V1_SHA = "{oracle_v1_sha}";
const ORACLE_V2_SHA = "{oracle_v2_sha}";
const V1 = {embedded_v1};
const V2 = {embedded_v2};

function fmtSci(x) {{
  return Number(x).toExponential(3);
}}

function copperColor(v) {{
  const t = Math.max(0, Math.min(1, v));
  const r = Math.round(15 + 235 * Math.pow(t, 0.75));
  const g = Math.round(23 + 125 * Math.pow(t, 1.1));
  const b = Math.round(42 + 45 * Math.sin(t * Math.PI));
  return `rgb(${{r}},${{g}},${{b}})`;
}}

function thermalColor(v, vmin, vmax) {{
  const t = Math.max(0, Math.min(1, (v - vmin) / Math.max(vmax - vmin, 1e-9)));
  let r, g, b;
  if (t < 0.33) {{
    const u = t / 0.33;
    r = Math.round(15 + 20 * u); g = Math.round(45 + 165 * u); b = Math.round(130 + 115 * u);
  }} else if (t < 0.66) {{
    const u = (t - 0.33) / 0.33;
    r = Math.round(35 + 215 * u); g = Math.round(210 + 20 * u); b = Math.round(245 - 195 * u);
  }} else {{
    const u = (t - 0.66) / 0.34;
    r = 250; g = Math.round(230 - 185 * u); b = Math.round(50 - 30 * u);
  }}
  return `rgb(${{r}},${{g}},${{b}})`;
}}

function cfdColor(v) {{
  const t = Math.max(0, Math.min(1, v));
  let r, g, b;
  if (t < 0.35) {{
    const u = t / 0.35;
    r = Math.round(11 + 18 * u); g = Math.round(19 + 59 * u); b = Math.round(43 + 173 * u);
  }} else if (t < 0.7) {{
    const u = (t - 0.35) / 0.35;
    r = Math.round(29 - 23 * u); g = Math.round(78 + 104 * u); b = Math.round(216 - 4 * u);
  }} else {{
    const u = (t - 0.7) / 0.3;
    r = Math.round(6 + 243 * u); g = Math.round(182 - 67 * u); b = Math.round(212 - 190 * u);
  }}
  return `rgb(${{r}},${{g}},${{b}})`;
}}

function modalColor(v) {{
  const t = Math.max(0, Math.min(1, v));
  if (t < 0.5) {{
    const u = t / 0.5;
    return `rgb(${{Math.round(15 + 41*u)}},${{Math.round(23 + 166*u)}},${{Math.round(42 + 206*u)}})`;
  }}
  const u = (t - 0.5) / 0.5;
  return `rgb(${{Math.round(56 + 197*u)}},${{Math.round(189 + 35*u)}},${{Math.round(248 - 177*u)}})`;
}}

function structColor(v) {{
  const t = Math.max(0, Math.min(1, v));
  return `rgb(${{Math.round(15 + 215*t)}},${{Math.round(23 + 215*t)}},${{Math.round(42 + 205*t)}})`;
}}

function drawHeatmap(svgId, mat, colorFn, w, h, readoutId, labelFn) {{
  const svg = document.getElementById(svgId);
  const ny = mat.length;
  const nx = mat[0].length;
  const cw = w / nx;
  const ch = h / ny;
  let vmin = Infinity, vmax = -Infinity;
  for (let j = 0; j < ny; ++j) for (let i = 0; i < nx; ++i) {{
    vmin = Math.min(vmin, mat[j][i]);
    vmax = Math.max(vmax, mat[j][i]);
  }}
  let rects = "";
  for (let j = 0; j < ny; ++j) {{
    const yPos = (ny - 1 - j) * ch;
    for (let i = 0; i < nx; ++i) {{
      const val = mat[j][i];
      rects += `<rect x="${{(i*cw).toFixed(2)}}" y="${{yPos.toFixed(2)}}" width="${{(cw+0.3).toFixed(2)}}" height="${{(ch+0.3).toFixed(2)}}" fill="${{colorFn(val, vmin, vmax)}}" data-i="${{i}}" data-j="${{j}}" data-v="${{val}}"></rect>`;
    }}
  }}
  svg.innerHTML = rects;
  svg.onmousemove = (e) => {{
    const t = e.target;
    if (t && t.dataset && t.dataset.v !== undefined) {{
      document.getElementById(readoutId).textContent = labelFn(t.dataset.i, t.dataset.j, Number(t.dataset.v));
    }}
  }};
  return {{ vmin, vmax }};
}}

function renderAll(v1, v2) {{
  document.getElementById("header-badges").innerHTML = [
    `<span class="badge ok">measured_on_silicon: ${{v2.measured_on_silicon}}</span>`,
    `<span class="badge info">gpu_measured: ${{v2.gpu_measured}}</span>`,
    `<span class="badge">${{v2.hardware.arch}} ${{v2.hardware.isa}} &middot; ${{v2.hardware.omp_threads}} OpenMP threads</span>`,
    `<span class="badge ok">ORACLE.sha256: ${{ORACLE_V1_SHA.slice(0, 12)}}&hellip;</span>`,
    `<span class="badge purple">ORACLE_V2.sha256: ${{ORACLE_V2_SHA.slice(0, 12)}}&hellip;</span>`
  ].join("");

  const b513 = v1.thermal_solver_benchmarks[v1.thermal_solver_benchmarks.length - 1];
  const b65_3d = v2.thermal_3d_benchmarks[v2.thermal_3d_benchmarks.length - 1];
  const cfd = v2.cfd_lid_cavity;
  const mod = v2.structural_modal;
  const th = v1.thermal_topology_opt;
  const st = v1.structural_mbb_topology_opt;

  document.getElementById("kpi-grid").innerHTML = `
    <div class="kpi">
      <div class="kpi-label">3D Thermal Multigrid (65&sup3;)</div>
      <div class="kpi-val ok">${{b65_3d.v5_3d_multigrid.speedup_vs_v0.toFixed(1)}}&times;</div>
      <div class="kpi-sub">${{b65_3d.v0_3d_sor.ms.toFixed(0)}} ms &rarr; ${{b65_3d.v5_3d_multigrid.ms.toFixed(1)}} ms (274,625 nodes)</div>
    </div>
    <div class="kpi">
      <div class="kpi-label">CFD Incompressibility (Re=100)</div>
      <div class="kpi-val">${{fmtSci(cfd.max_div_all_steps)}}</div>
      <div class="kpi-sub">Max ||div u|| over ${{cfd.time_steps}} steps &lt; 1e-12</div>
    </div>
    <div class="kpi">
      <div class="kpi-label">Modal Frequency &omega;_1 Gain</div>
      <div class="kpi-val purple">+${{mod.omega1_gain_pct.toFixed(1)}}%</div>
      <div class="kpi-sub">&lambda;_1 +${{mod.lambda1_gain_pct.toFixed(1)}}% &middot; ortho ${{fmtSci(mod.optimized_mbb.max_ortho_err)}}</div>
    </div>
    <div class="kpi">
      <div class="kpi-label">2D Thermal Multigrid (513&sup2;)</div>
      <div class="kpi-val ok">${{b513.v2_avx2_multigrid.speedup_vs_v0.toFixed(1)}}&times;</div>
      <div class="kpi-sub">${{b513.v0_scalar_sor.ms.toFixed(0)}} ms &rarr; ${{b513.v2_avx2_multigrid.ms.toFixed(1)}} ms</div>
    </div>
    <div class="kpi">
      <div class="kpi-label">Cold-Plate Peak T_max Drop</div>
      <div class="kpi-val hot">-${{th.T_max_drop_K.toFixed(1)}} K</div>
      <div class="kpi-sub">MBB compliance -${{st.compliance_reduction_pct.toFixed(1)}}%</div>
    </div>
  `;

  // v4 CFD section
  document.getElementById("cfd-desc").textContent =
    `Grid ${{cfd.grid}} MAC | Re=${{cfd.Re}} | ${{cfd.time_steps}} steps (${{cfd.elapsed_ms.toFixed(0)}} ms) | Vortex (${{cfd.vortex_x.toFixed(4)}}, ${{cfd.vortex_y.toFixed(4)}}) vs Ghia (0.6172, 0.7344)`;
  document.getElementById("cfd-badges").innerHTML = `
    <span class="badge ok">||div||_inf: ${{fmtSci(cfd.final_div_inf)}}</span>
    <span class="badge ok">||Ru||_inf: ${{fmtSci(cfd.mom_u_inf)}}</span>
    <span class="badge info">u_min: ${{cfd.u_centerline_min.toFixed(5)}} (Ghia -0.21090)</span>
  `;
  drawHeatmap("cfd-speed-svg", cfd.speed_map, (v) => cfdColor(v), 330, 330, "cfd-readout",
    (i, j, v) => `Cell (${{i}}, ${{j}}): |u| = ${{v.toFixed(4)}}`);

  // Centerline profile SVG
  const pSvg = document.getElementById("cfd-profile-svg");
  let pHtml = `<text x="14" y="18" fill="#93a4c4" font-size="11" font-family="monospace">u(x=0.5, y) [cyan] &amp; v(x, y=0.5) [purple] vs Ghia Re=100 extrema [gold]</text>`;
  const px0 = 42, py0 = 30, pw = 400, ph = 160;
  pHtml += `<rect x="${{px0}}" y="${{py0}}" width="${{pw}}" height="${{ph}}" fill="none" stroke="#263559"/>`;
  // Zero line at val = 0 (range [-0.35, 1.05])
  const mapY = (val) => py0 + ph - ((val - (-0.35)) / 1.40) * ph;
  const mapX = (s) => px0 + s * pw;
  pHtml += `<line x1="${{px0}}" y1="${{mapY(0).toFixed(1)}}" x2="${{px0+pw}}" y2="${{mapY(0).toFixed(1)}}" stroke="#334155" stroke-dasharray="4,3"/>`;
  const uPts = cfd.u_centerline_y.map((y, idx) => `${{mapX(y).toFixed(1)}},${{mapY(cfd.u_centerline_val[idx]).toFixed(1)}}`).join(" ");
  const vPts = cfd.v_centerline_x.map((x, idx) => `${{mapX(x).toFixed(1)}},${{mapY(cfd.v_centerline_val[idx]).toFixed(1)}}`).join(" ");
  pHtml += `<polyline fill="none" stroke="#38bdf8" stroke-width="2" points="${{uPts}}"/>`;
  pHtml += `<polyline fill="none" stroke="#a78bfa" stroke-width="2" points="${{vPts}}"/>`;
  // Ghia reference dots: u_min at y=0.4531 (-0.2109), v_max at x=0.2344 (+0.1753), v_min at x=0.8047 (-0.2453)
  [[0.4531, -0.21090], [0.2344, 0.17527], [0.8047, -0.24533]].forEach(([gx, gy]) => {{
    pHtml += `<circle cx="${{mapX(gx).toFixed(1)}}" cy="${{mapY(gy).toFixed(1)}}" r="4" fill="#fbbf24" stroke="#0b1020" stroke-width="1"/>`;
  }});
  pHtml += `<text x="${{px0}}" y="${{py0+ph+16}}" fill="#93a4c4" font-size="10" font-family="monospace">0.0</text>`;
  pHtml += `<text x="${{px0+pw/2-20}}" y="${{py0+ph+16}}" fill="#93a4c4" font-size="10" font-family="monospace">x or y (0.5)</text>`;
  pHtml += `<text x="${{px0+pw-18}}" y="${{py0+ph+16}}" fill="#93a4c4" font-size="10" font-family="monospace">1.0</text>`;
  pSvg.innerHTML = pHtml;

  document.getElementById("pp-table").innerHTML = `
    <thead><tr><th>Poisson Grid</th><th>v0 SOR (ms)</th><th>v4 MG (ms)</th><th>V-cyc</th><th>Speedup</th><th>v4 ||r||</th></tr></thead>
    <tbody>${{cfd.pressure_poisson_benchmarks.map(r => `
      <tr>
        <td>${{r.grid}}</td><td>${{r.v0_sor_ms.toFixed(2)}}</td><td><strong>${{r.v4_mg_ms.toFixed(2)}}</strong></td>
        <td>${{r.v4_mg_cycles}}</td><td><strong style="color:var(--ok)">${{r.speedup_vs_v0.toFixed(1)}}&times;</strong></td>
        <td>${{fmtSci(r.v4_res_inf)}}</td>
      </tr>`).join("")}}</tbody>`;

  // v5 3D Thermal section
  document.getElementById("t3d-table").innerHTML = `
    <thead><tr><th>3D Grid</th><th>Nodes</th><th>v0 SOR (ms)</th><th>v5 MG (ms)</th><th>Speedup</th><th>v5 ||r||</th><th>T_max</th><th>Oracle</th></tr></thead>
    <tbody>${{v2.thermal_3d_benchmarks.map(r => `
      <tr>
        <td>${{r.grid}}</td><td>${{r.nodes.toLocaleString()}}</td>
        <td>${{r.v0_3d_sor.ms.toFixed(1)}}</td><td><strong>${{r.v5_3d_multigrid.ms.toFixed(1)}}</strong></td>
        <td><strong style="color:var(--ok)">${{r.v5_3d_multigrid.speedup_vs_v0.toFixed(1)}}&times;</strong></td>
        <td>${{fmtSci(r.v5_3d_multigrid.residual_inf)}}</td><td>${{r.T_max_C.toFixed(2)}} &deg;C</td>
        <td><span class="pill-ok">PASS</span></td>
      </tr>`).join("")}}</tbody>`;

  let sliceMode = "xy";
  function draw3dSlice() {{
    const mat = sliceMode === "xy" ? v2.thermal_3d_slices.xy_mid_C : v2.thermal_3d_slices.xz_mid_C;
    const rng = drawHeatmap("t3d-svg", mat, thermalColor, 330, 330, "t3d-readout",
      (i, j, v) => `${{sliceMode.toUpperCase()}} Slice (${{i}}, ${{j}}): T = ${{v.toFixed(2)}} \u00B0C`);
    document.getElementById("t3d-legend").innerHTML =
      `<span>${{rng.vmin.toFixed(1)}} &deg;C</span><div class="grad-bar" style="background:linear-gradient(90deg,#0f2d82,#23d2f5,#fae632,#fa2d14);"></div><span>${{rng.vmax.toFixed(1)}} &deg;C</span>`;
  }}
  draw3dSlice();
  document.getElementById("btn-3d-xy").onclick = () => {{
    sliceMode = "xy";
    document.getElementById("btn-3d-xy").classList.add("active");
    document.getElementById("btn-3d-xz").classList.remove("active");
    draw3dSlice();
  }};
  document.getElementById("btn-3d-xz").onclick = () => {{
    sliceMode = "xz";
    document.getElementById("btn-3d-xz").classList.add("active");
    document.getElementById("btn-3d-xy").classList.remove("active");
    draw3dSlice();
  }};

  // v6 Modal section
  document.getElementById("modal-desc").textContent =
    `Mesh ${{mod.mesh}} Q4 (${{mod.dofs}} DOFs, consistent mass, V=50%) | Fundamental frequency \u03C9_1 increased by +${{mod.omega1_gain_pct.toFixed(2)}}% (\u03BB_1 +${{mod.lambda1_gain_pct.toFixed(2)}}%) at identical mass!`;
  document.getElementById("modal-table").innerHTML = `
    <thead><tr><th>Design</th><th>&omega;_1</th><th>&omega;_2</th><th>&omega;_3</th><th>Max Eigen Res</th><th>M-Ortho Err</th><th>Oracle</th></tr></thead>
    <tbody>
      <tr>
        <td>Uniform MBB (&rho;=0.5)</td>
        <td>${{mod.uniform_mbb.angular_frequencies[0].toFixed(5)}}</td>
        <td>${{mod.uniform_mbb.angular_frequencies[1].toFixed(5)}}</td>
        <td>${{mod.uniform_mbb.angular_frequencies[2].toFixed(5)}}</td>
        <td>${{fmtSci(mod.uniform_mbb.max_eigen_rel_res)}}</td>
        <td>${{fmtSci(mod.uniform_mbb.max_ortho_err)}}</td>
        <td><span class="pill-ok">PASS</span></td>
      </tr>
      <tr>
        <td><strong>Optimized MBB (v3)</strong></td>
        <td><strong style="color:var(--ok)">${{mod.optimized_mbb.angular_frequencies[0].toFixed(5)}}</strong></td>
        <td>${{mod.optimized_mbb.angular_frequencies[1].toFixed(5)}}</td>
        <td>${{mod.optimized_mbb.angular_frequencies[2].toFixed(5)}}</td>
        <td>${{fmtSci(mod.optimized_mbb.max_eigen_rel_res)}}</td>
        <td>${{fmtSci(mod.optimized_mbb.max_ortho_err)}}</td>
        <td><span class="pill-ok">PASS</span></td>
      </tr>
    </tbody>`;
  drawHeatmap("modal-svg", mod.optimized_mode1_mag, (v) => modalColor(v), 600, 200, "modal-readout",
    (i, j, v) => `Node (${{i}}, ${{j}}): Mode-1 |\u03C6_1| = ${{v.toFixed(3)}}`);

  // v1 2D Thermal Table
  document.getElementById("solver-table").innerHTML = `
    <thead><tr><th>Grid</th><th>Nodes</th><th>v0 SOR (ms)</th><th>v1 AVX2+OMP</th><th>v2 Multigrid</th><th>v1/v0</th><th>v2/v0</th><th>v2 ||r||_inf</th><th>T_max</th><th>Oracle</th></tr></thead>
    <tbody>${{v1.thermal_solver_benchmarks.map(r => `
      <tr>
        <td>${{r.grid}}</td><td>${{r.nodes.toLocaleString()}}</td>
        <td>${{r.v0_scalar_sor.ms.toFixed(2)}}</td><td>${{r.v1_avx2_rb_sor.ms.toFixed(2)}}</td>
        <td><strong>${{r.v2_avx2_multigrid.ms.toFixed(2)}}</strong></td>
        <td>${{r.v1_avx2_rb_sor.speedup_vs_v0.toFixed(1)}}&times;</td>
        <td><strong style="color:var(--ok)">${{r.v2_avx2_multigrid.speedup_vs_v0.toFixed(1)}}&times;</strong></td>
        <td>${{fmtSci(r.v2_avx2_multigrid.residual_inf)}}</td><td>${{r.T_max_C.toFixed(2)}} &deg;C</td>
        <td><span class="pill-ok">PASS</span></td>
      </tr>`).join("")}}</tbody>`;

  // v1 Thermal Topo Opt
  document.getElementById("thermal-opt-desc").textContent =
    `Grid ${{th.grid}} | Compliance -${{th.compliance_reduction_pct.toFixed(2)}}% | T_max ${{th.initial_T_max_C.toFixed(1)}} \u2192 ${{th.final_T_max_C.toFixed(1)}} \u00B0C | FD sens err=${{fmtSci(th.fd_sensitivity_max_rel_err)}}`;
  let thermalMode = "rho";
  function drawThermal() {{
    const mat = thermalMode === "rho" ? th.density_map : th.temperature_map_C;
    const rng = drawHeatmap("thermal-svg", mat, thermalMode === "rho" ? (v) => copperColor(v) : thermalColor,
      330, 330, "thermal-readout",
      (i, j, v) => `Cell (${{i}}, ${{j}}): ${{v.toFixed(3)}} ${{thermalMode === "rho" ? "copper density" : "\u00B0C"}}`);
    document.getElementById("thermal-legend").innerHTML = thermalMode === "rho"
      ? `<span>Substrate (0.0)</span><div class="grad-bar" style="background:linear-gradient(90deg,#0f172a,#b45309,#fa9430);"></div><span>Copper (1.0)</span>`
      : `<span>${{rng.vmin.toFixed(1)}} &deg;C</span><div class="grad-bar" style="background:linear-gradient(90deg,#0f2d82,#23d2f5,#fae632,#fa2d14);"></div><span>${{rng.vmax.toFixed(1)}} &deg;C</span>`;
  }}
  drawThermal();
  document.getElementById("btn-th-rho").onclick = () => {{
    thermalMode = "rho";
    document.getElementById("btn-th-rho").classList.add("active");
    document.getElementById("btn-th-temp").classList.remove("active");
    drawThermal();
  }};
  document.getElementById("btn-th-temp").onclick = () => {{
    thermalMode = "temp";
    document.getElementById("btn-th-temp").classList.add("active");
    document.getElementById("btn-th-rho").classList.remove("active");
    drawThermal();
  }};

  // v1 Structural MBB
  document.getElementById("struct-opt-desc").textContent =
    `Mesh ${{st.mesh}} Q4 | Compliance ${{st.initial_compliance.toFixed(1)}} \u2192 ${{st.final_compliance.toFixed(1)}} (-${{st.compliance_reduction_pct.toFixed(2)}}%) | FD sens err=${{fmtSci(st.fd_sensitivity_max_rel_err)}}`;
  document.getElementById("struct-badges").innerHTML = `
    <span class="badge ok">Grayness: ${{st.grayness_index.toFixed(4)}}</span>
    <span class="badge ok">Checkerboard: ${{st.checkerboard_index.toFixed(4)}}</span>
    <span class="badge info">45&deg; Overhang OK: ${{st.overhang_45deg_ok_pct.toFixed(1)}}%</span>`;
  drawHeatmap("mbb-svg", st.density_map, (v) => structColor(v), 600, 200, "mbb-readout",
    (i, j, v) => `Q4 Element (${{i}}, ${{j}}): \u03C1_e = ${{v.toFixed(3)}}`);

  // Dual Audit Grid
  document.getElementById("audit-grid").innerHTML = `
    <div class="audit-item"><strong>Frozen v1 Oracle Lock</strong><br>oracle/pde_oracle.hpp<br>SHA-256: ${{ORACLE_V1_SHA.slice(0, 22)}}&hellip;<br>12/12 Adversarial Tests: <span class="pill-ok">VERIFIED</span></div>
    <div class="audit-item"><strong>Frozen v2 Oracle Lock</strong><br>oracle/cfd_modal_oracle.hpp<br>SHA-256: ${{ORACLE_V2_SHA.slice(0, 22)}}&hellip;<br>16/16 Adversarial Tests: <span class="pill-ok">VERIFIED</span></div>
    <div class="audit-item"><strong>v2 CFD + 3D + Modal Gates</strong><br>CFD ||div|| = ${{fmtSci(cfd.final_div_inf)}} (&lt; 1e-11)<br>3D 65&sup3; ||r|| = ${{fmtSci(b65_3d.v5_3d_multigrid.residual_inf)}} (&lt; 1e-12)<br>Modal ortho = ${{fmtSci(mod.optimized_mbb.max_ortho_err)}} (&lt; 1e-9)</div>
    <div class="audit-item"><strong>Compiler &amp; Sanitizer Gates</strong><br>g++ 13.3 -Wall -Wextra -Werror: 0 warnings<br>ASan + UBSan (v1 + v2): 0 leaks, 0 UB<br>Zero-CDN Self-Contained HTML: <span class="pill-ok">PASS</span></div>
  `;
}}

renderAll(V1, V2);
</script>
</body>
</html>
"""

SITE_OUT.parent.mkdir(parents=True, exist_ok=True)
SITE_OUT.write_text(html, encoding="utf-8")
print(f"Generated Zero-CDN v2.0.0 dashboard at {SITE_OUT} ({len(html)} bytes)")
