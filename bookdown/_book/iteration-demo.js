/* Inline data only: works offline and under file://, with no dependencies. */
(() => {
  "use strict";
  const NS = "http://www.w3.org/2000/svg";
  const colors = ["#c45b28", "#2f6f9f"];
  const names = ["小步长", "特征值步长"];
  const svgNode = (name, attrs, parent, text) => {
    const node = document.createElementNS(NS, name);
    Object.entries(attrs || {}).forEach(([key, value]) => node.setAttribute(key, value));
    if (text !== undefined) node.textContent = text;
    parent.appendChild(node);
    return node;
  };
  const number = value => Number(value).toPrecision(6);

  function validSelection(selection, runs) {
    if (!selection) return false;
    const {p, trueSupport, trueBeta, ylim} = selection;
    if (!Number.isInteger(p) || p < 2 || !Array.isArray(ylim) || ylim.length !== 2 ||
        !ylim.every(Number.isFinite) || ylim[0] > 0 || ylim[1] < 0 || ylim[0] >= ylim[1]) return false;
    const validIndex = j => Number.isInteger(j) && j >= 1 && j <= p;
    const validValue = value => Number.isFinite(value) && value !== 0 &&
      value >= ylim[0] && value <= ylim[1];
    if (!Array.isArray(trueSupport) || !Array.isArray(trueBeta) ||
        trueSupport.length !== trueBeta.length || !trueSupport.every(validIndex) ||
        new Set(trueSupport).size !== trueSupport.length || !trueBeta.every(validValue)) return false;
    return runs.every(run => Array.isArray(run.selection) && run.selection.length === run.loss.length &&
      run.selection.every(frame => Array.isArray(frame) && frame.every(pair => Array.isArray(pair) &&
        pair.length === 2 && validIndex(pair[0]) && validValue(pair[1])) &&
        new Set(frame.map(([j]) => j)).size === frame.length));
  }

  function initialize(container) {
    if (container.dataset.gdDemoReady) return;
    const source = container.querySelector('script.gd-demo-data[type="application/json"]');
    if (!source) return;
    const {mode} = container.dataset;
    const multi = mode === "multi-comparison";
    const lossOnly = mode === "loss-comparison" || multi;
    const smallOnly = mode === "small";
    let data;
    let inputRuns;
    try {
      data = JSON.parse(source.textContent);
      const finiteArray = a => Array.isArray(a) && a.length > 0 && a.every(Number.isFinite);
      inputRuns = multi ? data.runs : [data.small, data.spectral];
      const validRuns = Array.isArray(inputRuns) && (!multi || (inputRuns.length === 3 &&
        inputRuns.every(run => run && typeof run.name === "string" && run.name.trim() &&
          /^#[0-9a-f]{6}$/i.test(run.color)))) && inputRuns.every(run =>
        run && Number.isFinite(run.alpha) && run.alpha > 0 && finiteArray(run.loss) &&
        (run.alphaHistory === undefined || (Array.isArray(run.alphaHistory) &&
          run.alphaHistory.length === run.loss.length - 1 &&
          run.alphaHistory.every(a => Number.isFinite(a) && a > 0))) &&
        (lossOnly || (Array.isArray(run.beta) && run.beta.length === run.loss.length &&
          run.beta.every(b => finiteArray(b) && b.length === 2))));
      if (!validRuns || !Number.isFinite(data.tolerance) || data.tolerance <= 0 ||
          (data.lossLabel !== undefined && (typeof data.lossLabel !== "string" || !data.lossLabel.trim()))) {
        throw new Error("数据结构不完整");
      }
      if ((multi && (!data.selection || inputRuns.some(run => run.selection?.[0]?.length !== 0))) ||
          (lossOnly && data.selection !== undefined && !validSelection(data.selection, inputRuns))) {
        throw new Error("变量选择轨迹数据结构不完整");
      }
      if (!lossOnly && (!finiteArray(data.x) || !finiteArray(data.y) || data.x.length !== data.y.length ||
          ![data.xlim, data.ylim].every(a => finiteArray(a) && a.length === 2 && a[1] > a[0]) ||
          (data.outliers !== undefined && (!Array.isArray(data.outliers) ||
            data.outliers.length !== data.x.length || !data.outliers.every(flag => typeof flag === "boolean"))) ||
          (data.references !== undefined && (!Array.isArray(data.references) || !data.references.every(ref =>
            ref && typeof ref.name === "string" && ref.name.trim() && finiteArray(ref.beta) &&
            ref.beta.length === 2 && /^#[0-9a-f]{6}$/i.test(ref.color)))))) {
        throw new Error("数据结构不完整");
      }
    } catch (error) {
      const message = document.createElement("p");
      message.textContent = `迭代演示数据无法读取：${error.message}`;
      message.setAttribute("role", "alert");
      container.appendChild(message);
      return;
    }
    container.dataset.gdDemoReady = "true";
    const runs = smallOnly ? [data.small] : inputRuns;
    const runNames = multi ? runs.map(run => run.name) : names;
    const runColors = multi ? runs.map(run => run.color) : colors;
    const selection = lossOnly ? data.selection : undefined;
    const lossLabel = data.lossLabel ?? "平方损失";
    const logIterations = data.iterationScale === "log1p";
    const iterationPosition = logIterations ? Math.log1p : value => value;
    const references = lossOnly ? [] : (data.references ?? []);
    const hasOutliers = !lossOnly && data.outliers?.some(Boolean);
    const leftLegendSize = references.length + Number(Boolean(hasOutliers));
    const last = Math.max(...runs.map(run => run.loss.length - 1));
    let k = 0;
    let timer = null;
    const plotDescription = lossOnly ? `近端梯度下降步长比较。图中显示${runs.length}种步长的${lossLabel}轨迹。` :
      `${smallOnly ? "小步长梯度下降" : "梯度下降比较"}。左图为散点与当前拟合线，右图为${lossLabel}轨迹。`;
    const selectionDescription = selection ? `${multi ? "右侧三图" : "下方两图"}分别显示当前非零系数、真实系数及变量选择计数。` : "";
    const svg = svgNode("svg", {
      viewBox: `0 0 ${multi ? 1120 : (lossOnly ? 680 : 1000)} ${selection ? (multi ? 590 : 668) : Math.max(390, 375 + 21 * leftLegendSize)}`,
      width: "100%", role: "img", tabindex: "0",
      "aria-label": `${plotDescription}${selectionDescription}左右方向键步进，Home 回到初值，End 到终点。`
    }, container);
    svgNode("title", {}, svg, multi ? "三种学习率的近端梯度比较" : smallOnly ? "固定小步长的梯度下降过程" : "同一迭代次数下的小步长与特征值步长比较");
    const toleranceLabel = lossOnly ? "梯度映射范数容差" : "梯度范数容差";
    svgNode("desc", {}, svg, smallOnly ? "从零初值开始，以固定小步长更新，直到梯度范数小于容差。" :
      `${runs.length}种方法使用相同数据、零初值与${lossOnly ? toleranceLabel : "梯度容差"}。较快的方法收敛后保持终点。`);
    const fitPanel = { x: 65, y: 65, w: 375, h: 235 };
    const lossPanel = multi ? { x: 75, y: 62, w: 610, h: 390 } :
      lossOnly ? { x: 84, y: 65, w: 570, h: 235 } : { x: 575, y: 65, w: 375, h: 235 };
    const scale = (v, domain, start, span) => start + (v - domain[0]) / (domain[1] - domain[0]) * span;
    const px = (v, panel, domain) => scale(v, domain, panel.x, panel.w);
    const py = (v, panel, domain) => scale(v, domain, panel.y + panel.h, -panel.h);
    let lossMin = Infinity;
    let lossMax = -Infinity;
    for (const {loss} of runs) {
      for (const value of loss) {
        lossMin = Math.min(lossMin, value);
        lossMax = Math.max(lossMax, value);
      }
    }
    const lossPad = Math.max((lossMax - lossMin) * .04, 1e-8);
    const lossDomain = [lossMin - lossPad, lossMax + lossPad];
    const iterationDomain = [0, iterationPosition(Math.max(1, last))];
    const iterationX = value => px(iterationPosition(value), lossPanel, iterationDomain);
    let iterationTicks;
    if (logIterations) {
      const powers = Array.from({length: Math.ceil(Math.log10(Math.max(1, last)))}, (_, i) => 10 ** i);
      iterationTicks = [0, ...powers, last];
      if (lossOnly) {
        // Keep the endpoint readable when it falls near a power of ten.
        iterationTicks = [0, ...powers.filter(value => iterationX(last) - iterationX(value) >= 40)];
        if (last > 0) iterationTicks.push(last);
      }
    } else if (lossOnly) {
      iterationTicks = [...new Set(Array.from({length: 5}, (_, i) => Math.round(i * last / 4)))];
    }

    function axes(panel, xDomain, yDomain, title, xLabel, yLabel, {xTicks, yTicks, positionX, group = svg, compact = false} = {}) {
      svgNode("text", { x: panel.x + panel.w / 2, y: panel.y - (compact ? 23 : 41), "text-anchor": "middle", "font-size": multi ? 20 : 17 }, group, title);
      svgNode("rect", { x: panel.x, y: panel.y, width: panel.w, height: panel.h, fill: "white", stroke: "#777" }, group);
      const regularTicks = domain => Array.from({length:5}, (_, i) =>
        domain[0] + i / 4 * (domain[1] - domain[0]));
      for (const xv of xTicks ?? regularTicks(xDomain)) {
        const tx = positionX ? positionX(xv) : px(xv, panel, xDomain);
        svgNode("line", { x1: tx, x2: tx, y1: panel.y + panel.h, y2: panel.y + panel.h + 5, stroke: "#777" }, group);
        svgNode("text", { x: tx, y: panel.y + panel.h + (compact ? 17 : 22), "text-anchor": "middle", "font-size": multi ? 16 : 12 }, group,
          String(xTicks ? xv : Number(xv.toPrecision(3))));
      }
      for (const yv of yTicks ?? regularTicks(yDomain)) {
        const ty = py(yv, panel, yDomain);
        svgNode("line", { x1: panel.x - 5, x2: panel.x, y1: ty, y2: ty, stroke: "#777" }, group);
        svgNode("text", { x: panel.x - 9, y: ty + 4, "text-anchor": "end", "font-size": multi ? 16 : 12 }, group, String(Number(yv.toPrecision(3))));
      }
      if (xLabel) svgNode("text", { x: panel.x + panel.w / 2, y: panel.y + panel.h + (compact ? 67 : 50), "text-anchor": "middle", "font-size": multi ? 18 : 14 }, group, xLabel);
      svgNode("text", { transform: `translate(${panel.x - 48} ${panel.y + panel.h / 2}) rotate(-90)`, "text-anchor": "middle", "font-size": multi ? 18 : 14 }, group, yLabel);
    }
    if (!lossOnly) axes(fitPanel, data.xlim, data.ylim, "散点与当前拟合线", "x", "y");
    const lossGroup = svgNode("g", {class: "gd-loss-panel"}, svg);
    axes(lossPanel, iterationDomain, lossDomain, `${lossLabel}轨迹`,
      logIterations ? "迭代次数 k（对数间距）" : "迭代次数 k", lossLabel,
      {xTicks: iterationTicks, positionX: iterationX, group: lossGroup});
    const outlierStyle = { r: 4, fill: "#a33d63", stroke: "white", "stroke-width": 1 };
    if (!lossOnly) data.x.forEach((x, i) => {
      const style = data.outliers?.[i] ? { ...outlierStyle, class: "gd-outlier" } :
        { r: 2.1, fill: "#879eae", opacity: .55 };
      svgNode("circle", { ...style, cx: px(x, fitPanel, data.xlim), cy: py(data.y[i], fitPanel, data.ylim) }, svg);
    });
    function positionFit(line, beta) {
      data.xlim.forEach((x, i) => {
        line.setAttribute(`x${i + 1}`, px(x, fitPanel, data.xlim));
        line.setAttribute(`y${i + 1}`, py(beta[0] + beta[1] * x, fitPanel, data.ylim));
      });
    }
    const legendLine = (style, name, x, y) => {
      svgNode("line", { ...style, x1: x, x2: x + 30, y1: y, y2: y }, svg);
      svgNode("text", { x: x + 37, y: y + 4, "font-size": multi ? 17 : 14, fill: style.stroke }, svg, name);
    };
    references.forEach((ref, i) => {
      const style = { stroke: ref.color, "stroke-width": 2, "stroke-dasharray": i % 2 ? "8 3 2 3" : "2 4" };
      const line = svgNode("line", { ...style, class: "gd-reference" }, svg);
      positionFit(line, ref.beta);
      legendLine(style, ref.name, fitPanel.x, 375 + i * 21);
    });
    if (hasOutliers) {
      const y = 375 + references.length * 21;
      svgNode("circle", { ...outlierStyle, cx: fitPanel.x + 15, cy: y }, svg);
      svgNode("text", { x: fitPanel.x + 37, y: y + 4, "font-size": 14, fill: outlierStyle.fill }, svg, "异常点");
    }
    const fitLines = [];
    const lossPaths = [];
    const lossDots = [];
    runs.forEach((_, i) => {
      const style = { stroke: runColors[i], "stroke-width": 2.5, fill: "none" };
      if (i === 0) style["stroke-dasharray"] = "7 4";
      if (!lossOnly) fitLines.push(svgNode("line", { ...style, class: "gd-fit" }, svg));
      lossPaths.push(svgNode("path", { ...style, class: "gd-loss-path" }, lossGroup));
      lossDots.push(svgNode("circle", { r: 4.5, fill: runColors[i], stroke: "white", "stroke-width": 1 }, lossGroup));
      legendLine(style, runNames[i], multi ? 80 + i * 205 : (lossOnly ? 165 : (leftLegendSize ? lossPanel.x : 285)) + i * 175, multi ? 540 : 380);
    });

    function selectionPanel(run, i) {
      const {p, trueSupport, trueBeta, ylim} = selection;
      const truth = new Set(trueSupport);
      const panel = multi ? { x: 800, y: 45 + i * 175, w: 290, h: 92 } :
        { x: 76 + i * 321, y: 482, w: 250, h: 106 };
      const xDomain = [1, p];
      const xTicks = [...new Set([1, Math.round(p / 4), Math.round(p / 2), Math.round(p * 3 / 4), p])];
      // Use rounded ticks so the zero baseline is labeled on both panels.
      const targetStep = (ylim[1] - ylim[0]) / 4;
      const magnitude = 10 ** Math.floor(Math.log10(targetStep));
      const step = Math.round(targetStep / magnitude) * magnitude;
      const first = Math.ceil(ylim[0] / step);
      const yTicks = Array.from({length: Math.floor(ylim[1] / step) - first + 1}, (_, idx) => (first + idx) * step);
      const group = svgNode("g", {class: "gd-selection-panel"}, svg);
      axes(panel, xDomain, ylim, runNames[i], multi && i < runs.length - 1 ? "" : "变量序号 j", "系数 βⱼ", {xTicks, yTicks, group, compact: multi});
      const zero = py(0, panel, ylim);
      svgNode("line", {x1: panel.x, x2: panel.x + panel.w, y1: zero, y2: zero, stroke: "#aaa"}, group);
      const estimates = svgNode("g", {class: "gd-selection-estimates"}, group);
      trueSupport.forEach((j, idx) => {
        const x = px(j, panel, xDomain);
        const y = py(trueBeta[idx], panel, ylim);
        const mark = svgNode("path", {class: "gd-selection-truth", "data-variable": j,
          d: `M${x},${y - 5} L${x + 5},${y} L${x},${y + 5} L${x - 5},${y} Z`,
          fill: "none", stroke: "#283641", "stroke-width": 1.5}, group);
        svgNode("title", {}, mark, `真实系数 β[${j}] = ${trueBeta[idx]}`);
      });
      const counts = svgNode("text", {class: "gd-selection-counts", x: panel.x + panel.w / 2,
        y: multi ? panel.y + panel.h + 35 : 657, "text-anchor": "middle", "font-size": 15}, group);
      let renderedIndex;
      return index => {
        if (index === renderedIndex) return;
        renderedIndex = index;
        const frame = run.selection[index];
        const marks = document.createDocumentFragment();
        let tp = 0;
        for (const [j, value] of frame) {
          if (truth.has(j)) tp++;
          const x = px(j, panel, xDomain);
          const y = py(value, panel, ylim);
          svgNode("line", {x1: x, x2: x, y1: zero, y2: y, stroke: runColors[i]}, marks);
          const dot = svgNode("circle", {class: "gd-selection-estimate", "data-variable": j,
            cx: x, cy: y, r: 2, fill: runColors[i]}, marks);
          svgNode("title", {}, dot, `估计系数 β[${j}] = ${number(value)}`);
        }
        estimates.replaceChildren(marks);
        counts.textContent = `已选 ${frame.length} · TP ${tp} · FP ${frame.length - tp} · FN ${truth.size - tp}`;
      };
    }
    if (selection) svgNode("text", {x: multi ? 380 : 340, y: multi ? 577 : 413, "text-anchor": "middle", "font-size": 15}, svg,
      "◇ 真实系数　　● 非零估计");
    const renderSelection = selection ? runs.map(selectionPanel) : [];
    const iterationLabel = multi ? svgNode("text", {class: "gd-current-iteration", x: lossPanel.x, y: 47, "font-size": 17}, lossGroup) : null;

    const controls = document.createElement("div");
    controls.setAttribute("role", "group");
    controls.setAttribute("aria-label", "迭代播放控制");
    container.appendChild(controls);
    const button = text => {
      const node = document.createElement("button");
      node.type = "button";
      node.textContent = text;
      controls.appendChild(node);
      return node;
    };
    const play = button("播放");
    const reset = button("重置");
    const step = button("步进");
    const label = document.createElement("label");
    label.appendChild(document.createTextNode(" 迭代次数 "));
    const slider = document.createElement("input");
    slider.type = "range";
    slider.min = "0";
    slider.max = String(last);
    slider.step = "1";
    slider.value = "0";
    label.appendChild(slider);
    controls.appendChild(label);
    const status = document.createElement("p");
    status.setAttribute("aria-live", "off");
    container.appendChild(status);
    const note = document.createElement("p");
    note.textContent = `${smallOnly ? "零初值、固定小步长，" : "同一起点、同一"}${toleranceLabel} ${data.tolerance}；收敛后固定终点。滑块支持方向键，按钮支持 Enter 和空格。`;
    container.appendChild(note);

    function render() {
      const details = [];
      runs.forEach((run, i) => {
        const index = Math.min(k, run.loss.length - 1);
        if (!lossOnly) positionFit(fitLines[i], run.beta[index]);
        renderSelection[i]?.(index);
        const path = run.loss.slice(0, index + 1).map((loss, j) =>
          `${j === 0 ? "M" : "L"}${iterationX(j)},${py(loss, lossPanel, lossDomain)}`);
        if (k > index) path.push(`L${iterationX(k)},${py(run.loss[index], lossPanel, lossDomain)}`);
        lossPaths[i].setAttribute("d", path.join(" "));
        lossDots[i].setAttribute("cx", iterationX(k));
        lossDots[i].setAttribute("cy", py(run.loss[index], lossPanel, lossDomain));
        const rate = run.alphaHistory !== undefined
          ? (index > 0 ? `最近接受 α=${number(run.alphaHistory[index - 1])}` : "尚无接受步长")
          : `${multi && run.name === "回溯步长" ? "末步 α" : "α"}=${number(run.alpha)}`;
        details.push(`${runNames[i]} ${rate}，${lossLabel}=${number(run.loss[index])}${index === run.loss.length - 1 ? "（已收敛）" : ""}`);
      });
      if (iterationLabel) iterationLabel.textContent = `k = ${k} / ${last}`;
      slider.value = String(k);
      slider.setAttribute("aria-valuetext", `第 ${k} 次迭代`);
      status.textContent = `k=${k} / ${last}；${details.join("；")}`;
      step.disabled = k === last;
      play.setAttribute("aria-pressed", String(timer !== null));
    }
    function pause() {
      if (timer !== null) window.clearInterval(timer);
      timer = null;
      play.textContent = "播放";
      play.setAttribute("aria-pressed", "false");
    }
    play.addEventListener("click", () => {
      if (timer !== null) { pause(); return; }
      if (k === last) k = 0;
      play.textContent = "暂停";
      timer = window.setInterval(() => {
        if (!container.isConnected) { pause(); return; }
        k = Math.min(last, k + 1);
        if (k === last) pause();
        render();
      }, 25);
      render();
    });
    reset.addEventListener("click", () => { pause(); k = 0; render(); });
    step.addEventListener("click", () => { pause(); k = Math.min(last, k + 1); render(); });
    slider.addEventListener("input", () => { pause(); k = Number(slider.value); render(); });
    svg.addEventListener("keydown", event => {
      if (!["ArrowLeft", "ArrowRight", "Home", "End"].includes(event.key)) return;
      event.preventDefault();
      if (lossOnly) event.stopPropagation(); // Keep Gitbook's arrow shortcuts from changing chapters.
      pause();
      if (event.key === "Home") k = 0;
      else if (event.key === "End") k = last;
      else k = Math.max(0, Math.min(last, k + (event.key === "ArrowRight" ? 1 : -1)));
      render();
    });
    render();
  }
  let gitbookBound = false;
  const initializeAll = () => {
    document.querySelectorAll(".gd-demo").forEach(initialize);
    if (!gitbookBound && window.gitbook && window.gitbook.events) {
      window.gitbook.events.bind("page.change", initializeAll);
      gitbookBound = true;
    }
  };
  if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", initializeAll, { once: true });
  else initializeAll();
})();
