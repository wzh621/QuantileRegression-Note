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

  function initialize(container) {
    if (container.dataset.gdDemoReady) return;
    const source = container.querySelector('script.gd-demo-data[type="application/json"]');
    if (!source) return;
    let data;
    try {
      data = JSON.parse(source.textContent);
      const finiteArray = a => Array.isArray(a) && a.length > 0 && a.every(Number.isFinite);
      if (!finiteArray(data.x) || !finiteArray(data.y) || data.x.length !== data.y.length ||
          ![data.xlim, data.ylim].every(a => finiteArray(a) && a.length === 2 && a[1] > a[0]) ||
          !Number.isFinite(data.tolerance) || data.tolerance <= 0 ||
          ![data.small, data.spectral].every(run => run && Number.isFinite(run.alpha) &&
            run.alpha > 0 && finiteArray(run.loss) && Array.isArray(run.beta) &&
            run.beta.length === run.loss.length && run.beta.every(b => finiteArray(b) && b.length === 2))) {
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
    const smallOnly = container.dataset.mode === "small";
    const runs = smallOnly ? [data.small] : [data.small, data.spectral];
    const last = Math.max(...runs.map(run => run.loss.length - 1));
    let k = 0;
    let timer = null;
    const svg = svgNode("svg", {
      viewBox: "0 0 1000 390", width: "100%", role: "img", tabindex: "0",
      "aria-label": `${smallOnly ? "小步长梯度下降" : "梯度下降比较"}。左图为散点与当前拟合线，右图为目标轨迹。左右方向键步进，Home 回到初值，End 到终点。`
    }, container);
    svgNode("title", {}, svg, smallOnly ? "固定小步长的梯度下降过程" : "同一迭代次数下的小步长与特征值步长比较");
    svgNode("desc", {}, svg, smallOnly ? "从零初值开始，以固定小步长更新，直到梯度范数小于容差。" : "两种方法使用相同数据、零初值与梯度容差。较快的方法收敛后保持终点。");
    const panels = [{ x: 65, y: 65, w: 375, h: 235 }, { x: 575, y: 65, w: 375, h: 235 }];
    const scale = (v, domain, start, span) => start + (v - domain[0]) / (domain[1] - domain[0]) * span;
    const px = (v, panel, domain) => scale(v, domain, panel.x, panel.w);
    const py = (v, panel, domain) => scale(v, domain, panel.y + panel.h, -panel.h);
    const lossMin = Math.min(...runs.map(run => Math.min(...run.loss)));
    const lossMax = Math.max(...runs.map(run => Math.max(...run.loss)));
    const lossPad = Math.max((lossMax - lossMin) * .04, 1e-8);
    const lossDomain = [lossMin - lossPad, lossMax + lossPad];
    const iterationDomain = [0, Math.max(1, last)];

    function axes(panel, xDomain, yDomain, title, xLabel, yLabel) {
      svgNode("text", { x: panel.x + panel.w / 2, y: 24, "text-anchor": "middle", "font-size": 17 }, svg, title);
      svgNode("rect", { x: panel.x, y: panel.y, width: panel.w, height: panel.h, fill: "white", stroke: "#777" }, svg);
      for (let i = 0; i <= 4; i += 1) {
        const xv = xDomain[0] + i / 4 * (xDomain[1] - xDomain[0]);
        const yv = yDomain[0] + i / 4 * (yDomain[1] - yDomain[0]);
        const tx = px(xv, panel, xDomain);
        const ty = py(yv, panel, yDomain);
        svgNode("line", { x1: tx, x2: tx, y1: panel.y + panel.h, y2: panel.y + panel.h + 5, stroke: "#777" }, svg);
        svgNode("text", { x: tx, y: panel.y + panel.h + 22, "text-anchor": "middle", "font-size": 12 }, svg, String(Number(xv.toPrecision(3))));
        svgNode("line", { x1: panel.x - 5, x2: panel.x, y1: ty, y2: ty, stroke: "#777" }, svg);
        svgNode("text", { x: panel.x - 9, y: ty + 4, "text-anchor": "end", "font-size": 12 }, svg, String(Number(yv.toPrecision(3))));
      }
      svgNode("text", { x: panel.x + panel.w / 2, y: 350, "text-anchor": "middle", "font-size": 14 }, svg, xLabel);
      svgNode("text", { transform: `translate(${panel.x - 48} ${panel.y + panel.h / 2}) rotate(-90)`, "text-anchor": "middle", "font-size": 14 }, svg, yLabel);
    }
    axes(panels[0], data.xlim, data.ylim, "散点与当前拟合线", "x", "y");
    axes(panels[1], iterationDomain, lossDomain, "平方损失轨迹", "迭代次数 k", "平方损失");
    data.x.forEach((x, i) => svgNode("circle", {
      cx: px(x, panels[0], data.xlim), cy: py(data.y[i], panels[0], data.ylim),
      r: 2.1, fill: "#879eae", opacity: .55
    }, svg));
    const fitLines = [];
    const lossPaths = [];
    const lossDots = [];
    runs.forEach((run, i) => {
      const style = { stroke: colors[i], "stroke-width": 2.5, fill: "none" };
      if (i === 0) style["stroke-dasharray"] = "7 4";
      fitLines.push(svgNode("line", style, svg));
      lossPaths.push(svgNode("path", style, svg));
      lossDots.push(svgNode("circle", { r: 4.5, fill: colors[i], stroke: "white", "stroke-width": 1 }, svg));
      svgNode("line", { ...style, x1: 285 + i * 175, x2: 315 + i * 175, y1: 380, y2: 380 }, svg);
      svgNode("text", { x: 322 + i * 175, y: 384, "font-size": 14, fill: colors[i] }, svg, names[i]);
    });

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
    note.textContent = `${smallOnly ? "零初值、固定小步长，梯度范数容差" : "同一起点、同一梯度范数容差"} ${data.tolerance}；收敛后固定终点。滑块支持方向键，按钮支持 Enter 和空格。`;
    container.appendChild(note);

    function render() {
      const details = [];
      runs.forEach((run, i) => {
        const index = Math.min(k, run.loss.length - 1);
        const beta = run.beta[index];
        const panel = panels[0];
        fitLines[i].setAttribute("x1", px(data.xlim[0], panel, data.xlim));
        fitLines[i].setAttribute("x2", px(data.xlim[1], panel, data.xlim));
        fitLines[i].setAttribute("y1", py(beta[0] + beta[1] * data.xlim[0], panel, data.ylim));
        fitLines[i].setAttribute("y2", py(beta[0] + beta[1] * data.xlim[1], panel, data.ylim));
        const path = run.loss.slice(0, index + 1).map((loss, j) =>
          `${j === 0 ? "M" : "L"}${px(j, panels[1], iterationDomain)},${py(loss, panels[1], lossDomain)}`);
        if (k > index) path.push(`L${px(k, panels[1], iterationDomain)},${py(run.loss[index], panels[1], lossDomain)}`);
        lossPaths[i].setAttribute("d", path.join(" "));
        lossDots[i].setAttribute("cx", px(k, panels[1], iterationDomain));
        lossDots[i].setAttribute("cy", py(run.loss[index], panels[1], lossDomain));
        details.push(`${names[i]} α=${number(run.alpha)}，平方损失=${number(run.loss[index])}${index === run.loss.length - 1 ? "（已收敛）" : ""}`);
      });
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
