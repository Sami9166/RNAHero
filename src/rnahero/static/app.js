"use strict";

const app = document.querySelector("#app");

const ROLE_LABEL = { development: "개발", external: "보류" };
const VERDICT_LABEL = { pass: "통과", caution: "주의", fail: "미흡", unavailable: "점검 결과 없음" };

function tpl(id) {
  return document.querySelector("#tpl-" + id).content.firstElementChild.cloneNode(true);
}

function num(value) {
  return Number(value).toLocaleString("ko-KR");
}

function auc(value) {
  return Number(value).toFixed(3);
}

/** Map an AUC onto the 0.5-1.0 track; 0.5 is chance, so the axis never starts at zero. */
function trackPercent(value) {
  return Math.min(100, Math.max(0, ((Number(value) - 0.5) / 0.5) * 100));
}

function when(iso) {
  const date = new Date(iso);
  if (Number.isNaN(date.getTime())) return iso;
  const pad = (n) => String(n).padStart(2, "0");
  return `${date.getFullYear()}-${pad(date.getMonth() + 1)}-${pad(date.getDate())} ${pad(date.getHours())}:${pad(date.getMinutes())}`;
}

function bytes(size) {
  if (size < 1024) return size + " B";
  if (size < 1024 * 1024) return (size / 1024).toFixed(0) + " KB";
  return (size / 1024 / 1024).toFixed(1) + " MB";
}

function empty(title, lines) {
  const box = document.createElement("div");
  box.className = "empty";
  const heading = document.createElement("h1");
  heading.textContent = title;
  box.append(heading);
  for (const line of lines) {
    const paragraph = document.createElement("p");
    paragraph.innerHTML = line;
    box.append(paragraph);
  }
  app.replaceChildren(box);
}

function renderRun(data) {
  const node = tpl("run");
  node.querySelector(".disease").textContent = data.disease;
  node.querySelector(".meta").textContent = `${when(data.created_at)}   ${data.output}`;
  return node;
}

function renderLead(data) {
  const node = tpl("lead");
  const { candidates, locked } = data.counts;
  node.querySelector("p").textContent =
    `${num(candidates)}개 후보 중 ${num(locked)}개가 내부 기준을 통과했습니다.`;
  const t = data.thresholds;
  node.querySelector(".thresholds").innerHTML =
    `통과 기준  FDR <b>≤ ${t.fdr}</b>   AUC <b>≥ ${t.auc.toFixed(2)}</b>` +
    `   민감도 <b>≥ ${t.sensitivity.toFixed(2)}</b>   특이도 <b>≥ ${t.specificity.toFixed(2)}</b>`;
  const held = data.cohorts.find((cohort) => cohort.role === "external");
  if (held) {
    const caveat = document.createElement("p");
    caveat.className = "caveat";
    caveat.textContent =
      `외부 검증은 ${held.gse_id} 한 코호트에서 한 번만 했고, 환자군 ${held.case_count}명과 대조군 ` +
      `${held.control_count}명이 전부입니다. 이 규모에서는 AUC가 높아도 근거로 쓰기 어렵습니다.`;
    node.append(caveat);
  }
  return node;
}

function renderCohorts(data) {
  const node = tpl("cohorts");
  const rows = node.querySelector(".rows");
  for (const cohort of data.cohorts) {
    const row = document.createElement("div");
    row.className = "cohort" + (cohort.role === "external" ? " held" : "");
    const total = cohort.case_count + cohort.control_count || 1;
    row.innerHTML =
      `<span><span class="id"></span><span class="role"></span></span>` +
      `<span class="bar"><span class="c" style="width:${(cohort.case_count / total) * 100}%"></span>` +
      `<span class="n" style="width:${(cohort.control_count / total) * 100}%"></span></span>` +
      `<span class="counts"><b></b> / <b></b></span>` +
      `<span class="title"></span>`;
    row.querySelector(".id").textContent = cohort.gse_id;
    row.querySelector(".role").textContent = ROLE_LABEL[cohort.role] || cohort.role;
    const counts = row.querySelectorAll(".counts b");
    counts[0].textContent = cohort.case_count;
    counts[1].textContent = cohort.control_count;
    row.querySelector(".title").textContent = cohort.title || "";
    rows.append(row);
  }
  node.querySelector(".note").textContent =
    "보류 코호트는 후보를 고르거나 기준을 조정하는 데 쓰지 않았습니다. 마지막에 한 번만 평가했습니다.";
  return node;
}

function renderMarkers(data) {
  const node = tpl("markers");
  const rows = node.querySelector(".rows");
  for (const marker of data.markers) {
    const row = document.createElement("div");
    row.className = "marker";
    row.innerHTML =
      `<span><span class="gene"></span><span class="from"></span></span>` +
      `<span class="track"></span><span class="min"></span>`;
    row.querySelector(".gene").textContent = marker.gene_id;
    row.querySelector(".from").textContent = `발굴 ${marker.discovery}`;
    row.querySelector(".min").textContent = auc(marker.min_auc);
    const track = row.querySelector(".track");
    for (const point of marker.points) {
      const dot = document.createElement("span");
      dot.className = "dot" + (point.kind === "external" ? " ext" : "");
      dot.style.left = trackPercent(point.auc) + "%";
      dot.title = `${point.cohort} AUC ${auc(point.auc)}`;
      track.append(dot);
    }
    rows.append(row);
  }
  node.querySelector(".note").textContent =
    "점 하나가 검증 코호트 하나입니다. 속이 빈 점은 보류 코호트입니다. 오른쪽 숫자는 가장 낮은 AUC로, 코호트 중 최악의 성능입니다.";
  return node;
}

function renderFigures(heading, items, note) {
  const node = tpl("figures");
  node.querySelector("h2").textContent = heading;
  const pair = node.querySelector(".pair");
  if (items.length === 1) pair.classList.add("single");
  for (const item of items) {
    const figure = document.createElement("figure");
    if (item.role === "external") figure.className = "held";
    const image = document.createElement("img");
    image.src = item.url;
    image.alt = `${item.cohort} ${heading}`;
    image.loading = "lazy";
    const caption = document.createElement("figcaption");
    const label = document.createElement("b");
    label.textContent = item.cohort;
    caption.append(label, document.createTextNode("  " + (ROLE_LABEL[item.role] || "")));
    figure.append(image, caption);
    pair.append(figure);
  }
  if (note) node.querySelector(".note").textContent = note;
  else node.querySelector(".note").remove();
  return node;
}

function renderCritic(data) {
  const node = tpl("critic");
  const critic = node.querySelector(".critic");
  if (data.critic.verdict === "pass") critic.classList.add("pass");
  critic.querySelector(".verdict").textContent = VERDICT_LABEL[data.critic.verdict] || data.critic.verdict;
  critic.querySelector("p").textContent = data.critic.summary || "점검 사유가 기록되지 않았습니다.";
  return node;
}

function renderReport(data) {
  const node = tpl("report");
  node.querySelector(".report").innerHTML = data.report_html;
  return node;
}

function renderFiles(data) {
  const node = tpl("files");
  const list = node.querySelector(".files");
  for (const file of data.files) {
    const link = document.createElement("a");
    link.href = file.url;
    link.download = "";
    link.innerHTML = `<span class="name"></span><span class="size"></span>`;
    link.querySelector(".name").textContent = file.name;
    link.querySelector(".size").textContent = bytes(file.bytes);
    list.append(link);
  }
  return node;
}

function render(data) {
  const show = new Set(data.show);
  const parts = [renderRun(data), renderLead(data)];
  if (show.has("cohorts")) parts.push(renderCohorts(data));
  if (show.has("markers") && data.markers.length) parts.push(renderMarkers(data));
  if (show.has("pca") && data.figures.pca.length) {
    parts.push(renderFigures("PCA", data.figures.pca, "같은 상위 유전자로 그렸습니다. 보류 코호트에서 두 군이 갈리지 않으면 후보가 약한 것입니다."));
  }
  if (show.has("heatmap") && data.figures.heatmap.length) {
    parts.push(renderFigures("발현 heatmap", data.figures.heatmap, ""));
  }
  if (show.has("go") && data.figures.go.length) {
    parts.push(renderFigures("GO 기능 범주", data.figures.go, "발굴 코호트 하나의 DEG로 계산했습니다. 다른 코호트에도 적용되는지는 확인하지 않았습니다."));
  }
  if (show.has("critic") && data.critic) parts.push(renderCritic(data));
  if (show.has("report") && data.report_html) parts.push(renderReport(data));
  if (show.has("files") && data.files.length) parts.push(renderFiles(data));
  app.replaceChildren(...parts);
  document.title = `${data.disease} — RNAHero`;
}

async function load() {
  let data;
  try {
    const response = await fetch("api/run");
    data = await response.json();
  } catch (error) {
    empty("결과를 읽지 못했습니다.", [
      "뷰어 서버와 연결이 끊어졌습니다. 터미널에서 <code>rnahero view</code>가 아직 떠 있는지 확인하고 새로고침하세요.",
    ]);
    return;
  }
  if (data.stage === "empty") {
    empty("아직 볼 결과가 없습니다.", [
      `<code>${data.output}</code>에 완료된 실행 기록이 없습니다.`,
      "<code>rnahero run &lt;질환명&gt;</code>으로 분석을 돌리면 결과가 여기에 쌓입니다.",
    ]);
    return;
  }
  if (data.stage !== "complete") {
    empty("실행이 끝나지 않았습니다.", [
      `마지막 단계는 <code>${data.stage}</code>입니다.` + (data.reason ? ` 사유: ${data.reason}` : ""),
      "<code>rnahero resume</code>로 이어서 돌릴 수 있습니다.",
    ]);
    return;
  }
  render(data);
}

load();
