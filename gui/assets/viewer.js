(() => {
  "use strict";
  const rec = RECORDING || {};
  const frames = rec.frames || [];
  if (!frames.length) {
    document.getElementById("panel").innerHTML = "<div class='card'>Sin frames en la grabación.</div>";
    return;
  }

  const dtMin = rec.dt_min || 10.0;
  const maxStep = frames.length - 1;
  const SKIN = Object.keys(frames[0].parents).find(n => frames[0].parents[n] === null) || Object.keys(frames[0].parents)[0];
  const ruleByName = {};
  Object.values(rec.rule_defs || {}).forEach(d => { ruleByName[d.name] = d; });

  // Populate dynamic object color options
  const objSet = new Set();
  frames.forEach(f => Object.values(f.objects || {}).forEach(m => Object.keys(m).forEach(k => objSet.add(k))));
  const colorSel = document.getElementById("color-mode");
  Array.from(objSet).sort().forEach(o => {
    const opt = document.createElement("option");
    opt.value = "obj:" + o;
    opt.textContent = "Obj: " + o;
    colorSel.appendChild(opt);
  });

  // Search datalist
  const dl = document.getElementById("mem-list");
  Object.keys(rec.membranes || {}).sort().forEach(m => {
    const opt = document.createElement("option");
    opt.value = m;
    dl.appendChild(opt);
  });

  // Header metadata
  document.getElementById("sim-title").textContent = rec.name || "Entosys-SIM v3";
  const modeStr = rec.mode || "symbolic";
  const nStat = rec.n_cells_stat ? ` · N_stat=${rec.n_cells_stat}` : "";
  document.getElementById("sim-meta").textContent = `${modeStr} · semilla=${rec.seed ?? "—"} · dt=${dtMin} min${nStat}`;

  const invBadge = document.getElementById("inv-badge");
  if (rec.invariants_ok === false) {
    invBadge.className = "inv-badge bad";
    invBadge.textContent = `⚠ Invariantes: ${rec.invariant_violations || 1} violación(es)`;
  } else {
    invBadge.className = "inv-badge ok";
    invBadge.textContent = "✓ Conservación OK";
  }

  // Global precomputed ranges
  let maxTotal = 1, maxPmlc2 = 1, maxDM = 1;
  const objMax = {};
  frames.forEach(f => {
    Object.values(f.objects || {}).forEach(m => {
      let sum = 0;
      for (const [k, v] of Object.entries(m)) {
        sum += v;
        if (!objMax[k] || v > objMax[k]) objMax[k] = v;
      }
      if (sum > maxTotal) maxTotal = sum;
    });
    Object.values(f.cell_meta || {}).forEach(cm => {
      if ((cm.pmlc2 || 0) > maxPmlc2) maxPmlc2 = cm.pmlc2;
      if ((cm.dM || 0) > maxDM) maxDM = cm.dM;
    });
  });

  // State
  let curT = 0;
  let selected = SKIN;
  let playing = false;
  let timer = null;
  let searchQ = "";
  const dragOffsets = {};  // membrane -> [dx, dy]

  // Color scales
  const STATE_COLORS = {
    E0: "#cbd5e1", E1: "#7dd3fc", E2: "#fcd34d", E3: "#fb923c", E4: "#a855f7", Muerta: "#ef4444"
  };
  const ROLE_COLORS = {
    Libre: "#cbd5e1", IC: "#f43f5e", HC: "#0ea5e9", Interna: "#9333ea", "Huésped": "#0284c7", Muerta: "#475569"
  };
  const depthColors = ["#f1f5f9", "#dbeafe", "#fef3c7", "#fce7f3", "#dcfce7"];
  const seqTotal = d3.scaleSequential(d3.interpolateYlGnBu).domain([0, maxTotal]);
  const seqPmlc2 = d3.scaleSequential(d3.interpolateInferno).domain([0, maxPmlc2]);
  const seqDM = d3.scaleSequential(d3.interpolatePlasma).domain([0, maxDM]);
  const seqObj = d3.scaleSequential(d3.interpolateBlues);

  function esc(s) {
    return String(s ?? "").replace(/[&<>"']/g, c => ({"&":"&amp;","<":"&lt;",">":"&gt;",'"':"&quot;","'":"&#39;"}[c]));
  }

  function sumObj(objs) {
    if (!objs) return 0;
    return Object.values(objs).reduce((a, b) => a + b, 0);
  }

  function nodeColor(name, depth, frame) {
    if (name === SKIN) return "#f8fafc";
    const mInfo = (rec.membranes || {})[name] || {};
    const mType = mInfo.type || "";
    const cm = (frame.cell_meta || {})[name];
    const objs = (frame.objects || {})[name] || {};
    const mode = colorSel.value;

    if (mode === "depth") return depthColors[depth % depthColors.length];
    if (mode === "charge") {
      const ch = (frame.charges || {})[name] || 0;
      return ch > 0 ? "#fca5a5" : (ch < 0 ? "#93c5fd" : "#e2e8f0");
    }
    if (mode === "state") {
      if (mType === "Vacuole") return "#f3e8ff";
      if (mType === "Cx_P") return "#bfdbfe";
      if (mType === "Cx_D") return "#fed7aa";
      if (cm && STATE_COLORS[cm.state]) return STATE_COLORS[cm.state];
      return "#e2e8f0";
    }
    if (mode === "role") {
      if (mType === "Vacuole") return "#e9d5ff";
      if (mType === "Cx_P") return "#dbeafe";
      if (mType === "Cx_D") return "#ffedd5";
      if (cm && ROLE_COLORS[cm.role]) return ROLE_COLORS[cm.role];
      return "#e2e8f0";
    }
    if (mode === "pmlc2") {
      if (cm) return seqPmlc2(cm.pmlc2 || 0);
      const pm = (objs.pMLC2 || 0) + (objs.Actomiosina || 0);
      return seqPmlc2(pm);
    }
    if (mode === "dm") {
      if (cm) return seqDM(cm.dM || 0);
      return "#e2e8f0";
    }
    if (mode.startsWith("obj:")) {
      const k = mode.slice(4);
      seqObj.domain([0, Math.max(1, objMax[k] || 1)]);
      return objs[k] ? seqObj(objs[k]) : "#f1f5f9";
    }
    return seqTotal(sumObj(objs));
  }

  function updateLegend() {
    const mode = colorSel.value;
    const leg = document.getElementById("legend");
    if (mode === "state") {
      leg.innerHTML = "<b>Estado celular (E0–E4)</b>" + Object.entries(STATE_COLORS).map(
        ([k, c]) => `<div class="leg-row"><span class="leg-sw" style="background:${c}"></span>${k}</div>`
      ).join("") + `<div class="leg-row"><span class="leg-sw" style="background:#bfdbfe"></span>Cx_P (proximal)</div>`
        + `<div class="leg-row"><span class="leg-sw" style="background:#fed7aa"></span>Cx_D (distal)</div>`
        + `<div class="leg-row"><span class="leg-sw" style="background:#f3e8ff"></span>Vacuole</div>`;
    } else if (mode === "role") {
      leg.innerHTML = "<b>Rol en par entótico</b>" + Object.entries(ROLE_COLORS).map(
        ([k, c]) => `<div class="leg-row"><span class="leg-sw" style="background:${c}"></span>${k}</div>`
      ).join("");
    } else if (mode === "charge") {
      leg.innerHTML = `<b>Carga de membrana (P04)</b>
        <div class="leg-row"><span class="leg-sw" style="background:#fca5a5"></span>+1 (IC/polar)</div>
        <div class="leg-row"><span class="leg-sw" style="background:#e2e8f0"></span>0 (basal)</div>
        <div class="leg-row"><span class="leg-sw" style="background:#93c5fd"></span>−1 (HC/opuesta)</div>`;
    } else {
      leg.innerHTML = `<b>Escala continua</b><div style="font-size:10px;color:#64748b">${esc(colorSel.options[colorSel.selectedIndex].text)}</div>`;
    }
  }

  // D3 SVG setup
  const svg = d3.select("#svg");
  const gRoot = svg.append("g");
  const gLinks = gRoot.append("g");
  const gNodes = gRoot.append("g");
  const zoom = d3.zoom().scaleExtent([0.25, 10]).on("zoom", e => gRoot.attr("transform", e.transform));
  svg.call(zoom);

  function buildHierarchy(frame) {
    const parents = frame.parents || {};
    const childrenMap = {};
    Object.keys(parents).forEach(n => { childrenMap[n] = []; });
    Object.entries(parents).forEach(([n, p]) => {
      if (p !== null && childrenMap[p]) childrenMap[p].push(n);
    });
    const mk = name => {
      const ch = (childrenMap[name] || []).sort().map(mk);
      const objs = (frame.objects || {})[name] || {};
      const mType = ((rec.membranes || {})[name] || {}).type || "";
      const baseVal = mType === "Cx_P" || mType === "Cx_D" ? 8 + Math.min(24, sumObj(objs) * 0.08) : 14;
      return ch.length ? { name, children: ch } : { name, value: baseVal };
    };
    return d3.hierarchy(mk(SKIN)).sum(d => d.value || 0).sort((a, b) => b.value - a.value);
  }

  function applyLayoutOffsets(root) {
    const w = 820, h = 640;
    const layout = rec.layout || {};
    const topCells = (root.children || []).filter(c => layout[c.data.name]);
    if (topCells.length > 0 && topCells.length >= (root.children || []).length * 0.7) {
      const xs = topCells.map(c => layout[c.data.name][0]);
      const ys = topCells.map(c => layout[c.data.name][1]);
      const minX = Math.min(...xs), maxX = Math.max(...xs);
      const minY = Math.min(...ys), maxY = Math.max(...ys);
      const spanX = Math.max(1, maxX - minX), spanY = Math.max(1, maxY - minY);
      const rCell = Math.min((w - 140) / (spanX + 1), (h - 140) / (spanY + 1)) * 0.42;
      const sx = d3.scaleLinear().domain([minX - 0.5, maxX + 0.5]).range([90, w - 90]);
      const sy = d3.scaleLinear().domain([minY - 0.5, maxY + 0.5]).range([90, h - 90]);
      topCells.forEach(c => {
        const [lx, ly] = layout[c.data.name];
        const dx = sx(lx) - c.x, dy = sy(ly) - c.y;
        const scale = c.r > 0 ? Math.max(0.5, Math.min(1.5, rCell / c.r)) : 1;
        c.descendants().forEach(d => {
          d.x = sx(lx) + (d.x - c.x) * scale;
          d.y = sy(ly) + (d.y - c.y) * scale;
          d.r = d.r * scale;
        });
      });
      root.x = w / 2; root.y = h / 2; root.r = Math.max(w, h) * 0.53;
    }
    // Apply user drag offsets
    root.descendants().forEach(d => {
      const off = dragOffsets[d.data.name];
      if (off) {
        d.descendants().forEach(sub => { sub.x += off[0]; sub.y += off[1]; });
      }
    });
  }

  function fitView() {
    const el = document.getElementById("stage");
    const cw = el.clientWidth || 800, ch = el.clientHeight || 600;
    const bb = gRoot.node().getBBox();
    if (!bb.width || !bb.height) return;
    const s = 0.90 * Math.min(cw / bb.width, ch / bb.height);
    const tx = cw / 2 - s * (bb.x + bb.width / 2);
    const ty = ch / 2 - s * (bb.y + bb.height / 2);
    svg.transition().duration(300).call(zoom.transform, d3.zoomIdentity.translate(tx, ty).scale(s));
  }

  function renderFrame(t, doFit = false) {
    curT = Math.max(0, Math.min(maxStep, t));
    const frame = frames[curT];
    const tH = frame.t_h !== undefined ? frame.t_h : (frame.t * dtMin / 60);
    document.getElementById("slider").value = curT;
    document.getElementById("step-label").textContent = `t = ${frame.t} / ${frames[maxStep].t} (${Number(tH).toFixed(1)} h)`;

    // Cumulative fate badges up to curT
    const cumF = {};
    for (let i = 0; i <= curT; i++) {
      (frames[i].fates || []).forEach(x => { cumF[x.event] = (cumF[x.event] || 0) + 1; });
    }
    const fDiv = document.getElementById("fate-badges");
    const bList = [];
    if (cumF.internalization) bList.push(`<span class="badge int">Int: ${cumF.internalization}</span>`);
    const deaths = (cumF.death_internal || 0) + (cumF.death || 0);
    if (deaths) bList.push(`<span class="badge death">Muerte: ${deaths}</span>`);
    if (cumF.release || cumF.escape) bList.push(`<span class="badge rel">Escape: ${(cumF.release || 0) + (cumF.escape || 0)}</span>`);
    if (cumF.division) bList.push(`<span class="badge div">Div: ${cumF.division}</span>`);
    fDiv.innerHTML = bList.join("");

    // Pack layout
    const root = buildHierarchy(frame);
    d3.pack().size([820, 640]).padding(4)(root);
    applyLayoutOffsets(root);
    const nodes = root.descendants();
    const pos = {};
    nodes.forEach(d => { pos[d.data.name] = [d.x, d.y]; });

    // Contact links
    const linksData = (frame.contacts || []).filter(([a, b]) => pos[a] && pos[b]);
    const ls = gLinks.selectAll("line.contact-link").data(linksData, d => d[0] + "|" + d[1]);
    ls.exit().remove();
    ls.enter().append("line").attr("class", "contact-link")
      .merge(ls)
      .attr("x1", d => pos[d[0]][0]).attr("y1", d => pos[d[0]][1])
      .attr("x2", d => pos[d[1]][0]).attr("y2", d => pos[d[1]][1]);

    // Drag behavior for non-skin direct children (cells)
    const drag = d3.drag()
      .on("drag", function(event, d) {
        if (d.depth !== 1) return;
        const cur = dragOffsets[d.data.name] || [0, 0];
        dragOffsets[d.data.name] = [cur[0] + event.dx, cur[1] + event.dy];
        renderFrame(curT, false);
      });

    const q = searchQ.trim().toLowerCase();
    const sel = gNodes.selectAll("g.node").data(nodes, d => d.data.name);
    sel.exit().remove();
    const enter = sel.enter().append("g").attr("class", "node")
      .on("click", (event, d) => { event.stopPropagation(); selected = d.data.name; renderFrame(curT, false); })
      .call(drag);
    enter.append("circle");
    enter.append("text").attr("text-anchor", "middle").attr("dy", "0.35em");

    const merged = enter.merge(sel)
      .attr("transform", d => `translate(${d.x},${d.y})`)
      .classed("selected", d => d.data.name === selected)
      .classed("match", d => q && d.data.name.toLowerCase().includes(q));

    merged.select("circle")
      .attr("r", d => Math.max(2, d.r))
      .attr("fill", d => nodeColor(d.data.name, d.depth, frame))
      .attr("stroke", d => d.data.name === SKIN ? "#94a3b8" : (d.depth === 1 ? "#334155" : "#64748b"))
      .attr("stroke-dasharray", d => d.data.name === SKIN ? "5 4" : null)
      .attr("stroke-width", d => d.depth === 1 ? 1.4 : 0.9);

    merged.select("text")
      .text(d => {
        if (d.data.name === SKIN) return "";
        if (d.r < 11) return "";
        const mType = ((rec.membranes || {})[d.data.name] || {}).type || "";
        if (mType === "Cx_P") return d.r > 13 ? "P" : "";
        if (mType === "Cx_D") return d.r > 13 ? "D" : "";
        if (mType === "Vacuole") return d.r > 13 ? "V" : "";
        return d.data.name;
      })
      .attr("font-size", d => Math.max(8, Math.min(12, d.r * 0.45)))
      .attr("y", d => d.children && d.depth === 1 ? -d.r + 11 : 0);

    renderPanel(frame);
    if (doFit) fitView();
  }

  function miniLineChartSVG(series, cursorIdx, title, yLabel, color, refPoints = null, yMaxFix = null) {
    if (!series || !series.length) return "";
    const W = 290, H = 76, padL = 28, padR = 8, padT = 6, padB = 16;
    const xMax = Math.max(1, series.length - 1);
    const allY = series.slice();
    if (refPoints) refPoints.forEach(p => allY.push(p.y));
    const yMax = yMaxFix !== null ? yMaxFix : Math.max(10, Math.max(...allY) * 1.12);
    const sx = i => padL + (i / xMax) * (W - padL - padR);
    const sy = v => H - padB - (Math.max(0, v) / yMax) * (H - padT - padB);
    const dPath = series.map((v, i) => `${i === 0 ? "M" : "L"}${sx(i).toFixed(1)},${sy(v).toFixed(1)}`).join(" ");
    const cx = sx(Math.min(xMax, cursorIdx));
    const refs = (refPoints || []).map(p =>
      `<circle cx="${sx(p.idx).toFixed(1)}" cy="${sy(p.y).toFixed(1)}" r="2.8" fill="#dc2626" stroke="#fff" stroke-width="0.6"/>`
    ).join("");
    const curVal = series[Math.min(series.length - 1, cursorIdx)];
    return `<div class="chart-box">
      <div class="chart-title"><span>${esc(title)}</span><span>${curVal !== undefined ? Number(curVal).toFixed(1) + yLabel : ""}</span></div>
      <svg width="100%" viewBox="0 0 ${W} ${H}">
        <line x1="${padL}" y1="${padT}" x2="${padL}" y2="${H-padB}" stroke="#cbd5e1" stroke-width="1"/>
        <line x1="${padL}" y1="${H-padB}" x2="${W-padR}" y2="${H-padB}" stroke="#cbd5e1" stroke-width="1"/>
        <text x="${padL-3}" y="${padT+6}" text-anchor="end" font-size="8" fill="#64748b">${Math.round(yMax)}</text>
        <text x="${padL-3}" y="${H-padB}" text-anchor="end" font-size="8" fill="#64748b">0</text>
        <path d="${dPath}" fill="none" stroke="${color}" stroke-width="1.8"/>
        ${refs}
        <line x1="${cx.toFixed(1)}" y1="${padT}" x2="${cx.toFixed(1)}" y2="${H-padB}" stroke="#e11d48" stroke-width="1.2" stroke-dasharray="2 2"/>
      </svg>
    </div>`;
  }

  function renderPanel(frame) {
    const panel = document.getElementById("panel");
    const parents = frame.parents || {};
    if (!(selected in parents)) selected = SKIN;
    const prevFrame = curT > 0 ? frames[curT - 1] : null;
    const objs = (frame.objects || {})[selected] || {};
    const prevObjs = prevFrame ? ((prevFrame.objects || {})[selected] || {}) : {};
    const cm = (frame.cell_meta || {})[selected];

    // Hierarchy path
    const pathArr = [];
    let cur = selected;
    while (cur !== null && cur !== undefined) { pathArr.push(cur); cur = parents[cur]; }
    const pathStr = pathArr.reverse().join(" / ");
    const children = Object.entries(parents).filter(([, p]) => p === selected).map(([n]) => n).sort();
    const mInfo = (rec.membranes || {})[selected] || {};

    // Objects table
    const objKeys = Array.from(new Set([...Object.keys(objs), ...Object.keys(prevObjs)])).sort();
    const objRows = objKeys.map(k => {
      const v = objs[k] || 0, pv = prevObjs[k] || 0, d = v - pv;
      const dStr = d === 0 ? "" : (d > 0 ? `<span class="delta-pos">+${d}</span>` : `<span class="delta-neg">${d}</span>`);
      return `<tr><td>${esc(k)}</td><td>${v}</td><td>${dStr}</td></tr>`;
    }).join("") || `<tr><td colspan="3" style="color:#94a3b8">Sin objetos</td></tr>`;

    // Conservation bars if available
    let invHtml = "";
    if (cm && cm.inv) {
      invHtml = `<div class="card"><h3>Balances de conservación</h3>` +
        Object.entries(cm.inv).map(([pool, [got, exp]]) => {
          const ok = got === exp;
          const pct = exp > 0 ? Math.min(100, (got / exp) * 100) : 100;
          return `<div class="inv-row"><span style="width:48px">${esc(pool)}</span>
            <div class="inv-bar"><div class="inv-fill ${ok ? "" : "bad"}" style="width:${pct}%"></div></div>
            <span>${got}/${exp} ${ok ? "✓" : "⚠"}</span></div>`;
        }).join("") + `</div>`;
    }

    // Step events
    const evs = frame.events || [];
    const evHtml = evs.slice(0, 18).map(e => {
      const rdef = ruleByName[e.rule] || {};
      const lvl = rdef.level || "N1";
      const acts = (e.actions || []).join("; ");
      return `<div class="ev-item"><b>${esc(e.membrane)}</b> · ${esc(e.rule)} <span class="lvl lvl-${lvl}">${lvl}</span>`
        + (acts ? `<div style="color:#475569">${esc(acts)}</div>` : "") + `</div>`;
    }).join("") + (evs.length > 18 ? `<div style="font-size:10px;color:#64748b">+ ${evs.length - 18} eventos más…</div>` : "");
    const fHtml = (frame.fates || []).map(f =>
      `<div class="ev-item fate"><b>Suceso: ${esc(f.event)}</b> — ${esc(f.cell)}${f.other ? " ↔ " + esc(f.other) : ""}</div>`
    ).join("");

    // Scientific mini curves if present
    let sciHtml = "";
    const sc = rec.scientific_series || {};
    if (sc.pmlc2_rel && sc.pmlc2_rel.length) {
      const d3Refs = (rec.params && rec.params.narc_uM >= 0.5)
        ? [{idx: 12, y: 170}, {idx: 24, y: 185}, {idx: 36, y: 180}, {idx: 96, y: 105}]
        : null;
      sciHtml = `<div class="card"><h3>Cinética científica (cursor t)</h3>`
        + miniLineChartSVG(sc.pmlc2_rel, curT, "pMLC2 relativa (%) vs D3", "%", "#2563eb", d3Refs)
        + miniLineChartSVG(sc.entosis_pct, curT, "Entosis acumulada (%)", "%", "#059669", null)
        + `</div>`;
    }

    // Selected membrane rules
    const rList = (mInfo.rules || []).map(rid => (rec.rule_defs || {})[rid]).filter(Boolean);
    const rulesHtml = rList.map(d => {
      const fired = evs.some(e => e.membrane === selected && e.rule === d.name);
      const lvl = d.level || "N1";
      return `<div class="rule-row ${fired ? "rule-fired" : ""}">
        ${esc(d.name)} <span class="lvl lvl-${lvl}">${lvl}</span>
        ${d.module && d.module !== "YAML" ? `<span style="color:#64748b">[${esc(d.module)}]</span>` : ""}
        <div style="color:#64748b;font-size:10px">${esc(d.cond || d.text || "")}</div>
      </div>`;
    }).join("") || `<div style="color:#94a3b8;font-size:11px">Sin reglas asignadas</div>`;

    panel.innerHTML = `
      <div class="card">
        <h3>${esc(selected)} <span style="font-weight:400;color:#64748b">${esc(mInfo.type || "Skin/Env")}</span></h3>
        <div class="path">${esc(pathStr)}</div>
        ${cm ? `<div class="kv"><span>Estado / Rol</span><b>${esc(cm.state)} / ${esc(cm.role)}</b></div>
                <div class="kv"><span>pMLC2 tot / ΔM</span><b>${cm.pmlc2} / ${cm.dM ?? 0}</b></div>` : ""}
        ${children.length ? `<div class="chip-row">${children.slice(0, 12).map(c => `<span class="chip" data-sel="${esc(c)}">${esc(c)}</span>`).join("")}</div>` : ""}
      </div>
      ${invHtml}
      <div class="card">
        <h3>Objetos en t = ${frame.t}</h3>
        <table class="mini"><thead><tr><th>Objeto</th><th>Cant.</th><th>Δ</th></tr></thead><tbody>${objRows}</tbody></table>
      </div>
      ${sciHtml}
      <div class="card">
        <h3>Eventos en este paso (${evs.length + (frame.fates || []).length})</h3>
        ${fHtml}${evHtml || (!fHtml ? '<div style="color:#94a3b8;font-size:11px">Sin cambios discretos</div>' : "")}
      </div>
      <div class="card">
        <h3>Reglas (${rList.length})</h3>
        ${rulesHtml}
      </div>
    `;

    panel.querySelectorAll(".chip[data-sel]").forEach(el => {
      el.onclick = () => { selected = el.getAttribute("data-sel"); renderFrame(curT, false); };
    });
  }

  // Export SVG / PNG
  document.getElementById("btn-svg").onclick = () => {
    const src = new XMLSerializer().serializeToString(svg.node());
    const blob = new Blob([src], { type: "image/svg+xml;charset=utf-8" });
    const a = document.createElement("a");
    a.href = URL.createObjectURL(blob);
    a.download = `entosys_t${frames[curT].t}.svg`;
    a.click();
  };
  document.getElementById("btn-png").onclick = () => {
    const svgNode = svg.node();
    const bb = svgNode.getBoundingClientRect();
    const src = new XMLSerializer().serializeToString(svgNode);
    const img = new Image();
    img.onload = () => {
      const c = document.createElement("canvas");
      c.width = bb.width * 2; c.height = bb.height * 2;
      const ctx = c.getContext("2d");
      ctx.fillStyle = "#ffffff"; ctx.fillRect(0, 0, c.width, c.height);
      ctx.drawImage(img, 0, 0, c.width, c.height);
      const a = document.createElement("a");
      a.href = c.toDataURL("image/png");
      a.download = `entosys_t${frames[curT].t}.png`;
      a.click();
    };
    img.src = "data:image/svg+xml;charset=utf-8," + encodeURIComponent(src);
  };

  // Playback controls
  const slider = document.getElementById("slider");
  slider.max = maxStep;
  slider.oninput = () => renderFrame(+slider.value, false);

  function setPlay(on) {
    playing = on;
    document.getElementById("btn-play").textContent = playing ? "⏸" : "▶";
    clearInterval(timer);
    if (playing) {
      timer = setInterval(() => {
        if (curT >= maxStep) { setPlay(false); return; }
        renderFrame(curT + 1, false);
      }, +document.getElementById("speed").value);
    }
  }
  document.getElementById("btn-first").onclick = () => { setPlay(false); renderFrame(0, false); };
  document.getElementById("btn-prev").onclick = () => { setPlay(false); renderFrame(curT - 1, false); };
  document.getElementById("btn-next").onclick = () => { setPlay(false); renderFrame(curT + 1, false); };
  document.getElementById("btn-last").onclick = () => { setPlay(false); renderFrame(maxStep, false); };
  document.getElementById("btn-play").onclick = () => setPlay(!playing);
  document.getElementById("speed").onchange = () => { if (playing) setPlay(true); };
  document.getElementById("btn-fit").onclick = fitView;
  colorSel.onchange = () => { updateLegend(); renderFrame(curT, false); };
  document.getElementById("search").oninput = e => { searchQ = e.target.value; renderFrame(curT, false); };
  svg.on("click", () => { selected = SKIN; renderFrame(curT, false); });

  window.addEventListener("keydown", e => {
    if (["INPUT", "SELECT", "TEXTAREA"].includes(document.activeElement.tagName)) return;
    if (e.key === "ArrowLeft") renderFrame(curT - 1, false);
    else if (e.key === "ArrowRight") renderFrame(curT + 1, false);
    else if (e.key === " ") { e.preventDefault(); setPlay(!playing); }
    else if (e.key === "Home") renderFrame(0, false);
    else if (e.key === "End") renderFrame(maxStep, false);
  });

  updateLegend();
  renderFrame(0, true);
})();
