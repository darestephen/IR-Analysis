import {Chart, el} from "/static/chart.js";

const $ = id => document.getElementById(id);
const state = {status: null, compounds: [], file: null, run: 0, result: null, open: null, folder: "csv"};

async function api(path, options = {}) {
  let response;
  try {
    response = await fetch("/api/" + path, {...options, headers: {"X-IR-App": "1", ...(options.headers || {})}});
  } catch {
    throw new Error("The app is not running. Start it again with python app.py, then reload this page.");
  }
  const data = await response.json().catch(() => ({error: "The app sent an unreadable answer."}));
  if (!response.ok) {
    const message = data.error || "Something went wrong.";
    throw new Error(message[0].toUpperCase() + message.slice(1));
  }
  return data;
}
const post = (path, body) => api(path, {method: "POST", headers: {"Content-Type": "application/json"}, body: JSON.stringify(body)});
const spectra = new Map();
async function compound(id) {
  if (!spectra.has(id)) spectra.set(id, await api("compounds/" + id));
  return spectra.get(id);
}
const show = (node, message) => { node.textContent = message || ""; node.hidden = !message; };
// Two spectra can share a name, so those also show their library number.
const label = item => state.compounds.filter(c => c.name === item.name).length > 1 ? `${item.name} (no. ${item.id})` : item.name;
const plural = (n, word) => `${n} ${word}${n === 1 ? "" : "s"}`;
const fixed = n => n.toFixed(1);

const ICONS = {
  good: "M4 10.5l4 4 8-9", warn: "M10 4v8M10 15.5v.5", bad: "M5 5l10 10M15 5L5 15", wait: "M4 10h12",
};
function icon(kind) {
  const holder = document.createElementNS("http://www.w3.org/2000/svg", "svg");
  holder.setAttribute("viewBox", "0 0 20 20"); holder.setAttribute("aria-hidden", "true");
  const path = document.createElementNS("http://www.w3.org/2000/svg", "path");
  for (const [k, v] of Object.entries({d: ICONS[kind], fill: "none", stroke: "currentColor", "stroke-width": 2.6, "stroke-linecap": "round", "stroke-linejoin": "round"})) path.setAttribute(k, v);
  holder.append(path);
  return holder;
}

// ---------------------------------------------------------------- pages
const VIEWS = ["identify", "add", "library", "calculator", "files"];
function route() {
  const [name, id] = location.hash.slice(1).split("/");
  const view = VIEWS.includes(name) ? name : "identify";
  for (const v of VIEWS) $("view-" + v).hidden = v !== view;
  for (const link of document.querySelectorAll("nav a")) {
    if (link.hash === "#" + view) link.setAttribute("aria-current", "page"); else link.removeAttribute("aria-current");
  }
  document.title = (view === "identify" ? "" : document.querySelector(`#view-${view} h1`).textContent + " - ") + "IR Analysis";
  if (view === "library") openCompound(Number(id) || state.open || state.compounds[0]?.id);
  if (view === "files") loadFiles();
}

async function refresh() {
  [state.status, state.compounds] = await Promise.all([api("status"), api("compounds")]);
  const n = state.compounds.length;
  $("count").textContent = n;
  $("folder").textContent = state.status.folder;
  $("drop-note").replaceChildren(...(n
    ? [`CSV or JDX. It is compared with ${n === 1 ? "the one compound" : `all ${n} compounds`} in your library.`]
    : ["Your library is empty. ", el("a", {href: "#add"}, "Add some spectra"), " to compare with first."]));
  $("choose").disabled = !n;
  const ticked = new Set([...document.querySelectorAll("#opt-compounds input:checked")].map(i => i.value));
  $("opt-compounds").replaceChildren(...state.compounds.map(c => el("label", {class: "inline"}, el("input", {type: "checkbox", value: c.id, checked: ticked.has(String(c.id))}), label(c))));
  listCompounds();
}

function dropTarget(node, handle) {
  let depth = 0;
  node.addEventListener("dragenter", e => { e.preventDefault(); depth++; node.classList.add("over"); });
  node.addEventListener("dragover", e => e.preventDefault());
  node.addEventListener("dragleave", () => { if (--depth <= 0) { depth = 0; node.classList.remove("over"); } });
  node.addEventListener("drop", e => { e.preventDefault(); depth = 0; node.classList.remove("over"); if (e.dataTransfer.files.length) handle([...e.dataTransfer.files]); });
}
for (const type of ["dragover", "drop"]) window.addEventListener(type, e => e.preventDefault());

// ---------------------------------------------------------------- identify
let paper;
async function identify(file) {
  if (!file || !$("identify-busy").hidden) return;
  if (!state.compounds.length) return show($("identify-error"), "Your library is empty. Add some spectra to compare with first.");
  show($("identify-error"));
  const form = new FormData();
  form.append("file", file);
  form.append("maximum", $("opt-max").value);
  form.append("minimum", $("opt-min").value);
  if ($("opt-fft").files[0]) form.append("fft", $("opt-fft").files[0]);
  if (document.querySelector("[name=scope]:checked").value === "some") {
    const ids = [...document.querySelectorAll("#opt-compounds input:checked")].map(i => i.value);
    if (!ids.length) { $("options").open = true; return show($("identify-error"), "Tick at least one compound to compare with, or choose the whole library."); }
    form.append("ids", ids.join(","));
  }
  $("identify-busy").hidden = false;
  try {
    state.file = file;
    state.result = await api("identify", {method: "POST", body: form});
    await showResult();
  } catch (error) {
    show($("identify-error"), error.message);
  } finally {
    $("identify-busy").hidden = true;
  }
}

function newSpectrum() { $("identify-file").value = ""; $("identify-file").click(); }

async function showResult() {
  const r = state.result, best = r.ranking[0], run = ++state.run;
  const kind = {"STRONG MATCH": "good", "POSSIBLE MATCH": "warn", "NO CONFIDENT MATCH": "bad"}[r.verdict];
  const words = {good: "Strong match", warn: "Possible match", bad: "No confident match"}[kind];
  const mixed = r.components.length > 1;
  const other = best.exact && r.ranking.find(x => !x.exact);
  $("drop").hidden = true;
  $("verdict").hidden = false;
  $("verdict").replaceChildren(
    el("h2", {}, mixed ? r.components.map(x => x.name).join(" and ") : kind === "bad" ? `Closest is ${best.name}` : best.name),
    el("div", {class: "state " + kind}, icon(kind), mixed ? `Looks like a mixture. Closest single compound: ${best.name}, ${fixed(best.similarity)}% similar` : `${words}, ${fixed(best.similarity)}% similar`),
    el("p", {}, best.exact
      ? `This exact spectrum is already in your library, so it matched itself. That does not test the identification.${other ? ` The closest other spectrum is ${other.name} at ${fixed(other.similarity)}%.` : ""}`
      : mixed ? "Each compound was matched in turn, then subtracted before looking for the next." : r.explanation),
    el("div", {class: "actions row"}, el("button", {class: "primary", type: "button", onclick: newSpectrum}, "Identify another file")));

  const ranking = el("tbody");
  r.ranking.forEach(item => ranking.append(el("tr", {"data-id": item.id},
    el("td", {}, el("button", {class: "link", type: "button", onclick: async () => { await overlay(item); $("identify-paper").scrollIntoView({block: "nearest"}); }}, label(item))),
    el("td", {class: "meter"}, el("div", {}, el("i", {style: `width:${item.similarity}%`}), el("span", {}, fixed(item.similarity)))),
    el("td", {}, fixed(item.ir)), el("td", {}, fixed(item.fft)), el("td", {}, fixed(item.correlation)))));

  const parts = r.components.map(item => el("div", {class: "part"},
    el("div", {class: "structure"}, "Looking up on PubChem"),
    el("div", {}, el("h3", {}, item.name), el("dl", {},
      ...[["Similarity", fixed(item.similarity) + "%"], ["Signal explained", fixed(item.explained) + "%"], ["Spectral coefficient", item.coefficient],
          ["IR score", fixed(item.ir) + "%"], ["FFT score", fixed(item.fft) + "%"], ["Diagnostic score", fixed(item.diagnostic) + "%"],
          ["Nitrile score", fixed(item.nitrile) + "%"], ["Cosine similarity", fixed(item.cosine) + "%"]]
        .map(([k, v]) => el("div", {}, el("dt", {}, k), el("dd", {}, v)))))));

  $("results").hidden = false;
  $("results").replaceChildren(
    el("section", {class: "block"}, el("h2", {}, r.components.length > 1 ? `Mixture of ${r.components.length} compounds` : "Compounds identified"),
      el("p", {class: "hint"}, r.components.length
        ? "Similarity is a score, not a probability, and the spectral coefficient is not a concentration."
        : `Nothing in the library reached ${r.minimum}% similarity, so no compound was identified.`),
      el("div", {class: "parts"}, ...parts)),
    el("section", {class: "block"}, el("h2", {}, "Every compound compared"),
      el("p", {class: "hint"}, "Choose a compound to draw it over your spectrum."),
      el("div", {class: "scroll"}, el("table", {}, el("thead", {}, el("tr", {}, ...["Compound", "Similarity (%)", "IR (%)", "FFT (%)", "Correlation (%)"].map(h => el("th", {scope: "col"}, h)))), ranking))),
    el("section", {class: "block"}, el("h2", {}, "Saved results"),
      el("div", {class: "row"}, ...r.files.map(name => el("a", {href: `/files/Results/${encodeURIComponent(name)}?download`}, name)))));
  await overlay(best);
  $("verdict").scrollIntoView({block: "start"});
  if (r.components.length) addDetails(r, parts, run);
}

async function overlay(item) {
  const r = state.result;
  const pens = [{name: `Your file, ${r.sample}`, pen: "a", ...r.spectrum}];
  try {
    const match = await compound(item.id);
    if (r !== state.result) return;
    pens.push({name: label(item), pen: "b", ...match.ir});
  } catch (error) { show($("identify-error"), error.message); }
  paper.set(pens);
  for (const row of document.querySelectorAll("#results tr[data-id]")) row.setAttribute("aria-selected", row.dataset.id === String(item.id));
}

async function addDetails(r, parts, run) {
  let details;
  try { details = await post("details/" + r.key, {}); } catch { details = parts.map(() => null); }
  if (run !== state.run) return;
  parts.forEach((part, i) => {
    const info = details[i], box = part.querySelector(".structure");
    if (!info) { box.textContent = "PubChem has no details for this name, or you are offline"; return; }
    if (info.image) box.replaceChildren(el("img", {src: info.image, alt: `Structure of ${info.title}`})); else box.textContent = "No structure image";
    part.querySelector("dl").append(
      el("div", {}, el("dt", {}, "Formula"), el("dd", {}, info.formula)),
      el("div", {}, el("dt", {}, "PubChem"), el("dd", {}, el("a", {href: `https://pubchem.ncbi.nlm.nih.gov/compound/${encodeURIComponent(info.cid)}`, target: "_blank", rel: "noopener"}, `CID ${info.cid}`))),
      el("div", {class: "wide"}, el("dt", {}, "SMILES"), el("dd", {}, info.smiles)));
  });
}

// ---------------------------------------------------------------- add spectra
let queue = Promise.resolve();
function addJob(name, run) {
  const jobs = $("jobs");
  if (!jobs.firstChild) jobs.append(el("h2", {}, "Progress"));
  const note = el("span", {}, "Waiting"), row = el("div", {class: "job"}, icon("wait"), el("b", {}, name), note);
  jobs.children[0].after(row);
  queue = queue.then(async () => {
    note.textContent = "Working";
    try {
      const done = await run();
      row.classList.add("done"); row.firstChild.replaceWith(icon("good"));
      if (done.saved === false) note.textContent = "Files saved, but it could not be added to the library.";
      else note.replaceChildren(`Added with ${done.points.toLocaleString()} points. `, el("a", {href: "#library/" + done.id}, "View it"));
      await refresh();
    } catch (error) {
      row.classList.add("fail"); row.firstChild.replaceWith(icon("bad")); note.textContent = error.message;
    }
  });
}
function importFile(file, name) {
  addJob(name || file.name, () => { const form = new FormData(); form.append("file", file); if (name) form.append("name", name); return api("import", {method: "POST", body: form}); });
}
let pending = null;
function importFiles(files) {
  const usable = files.filter(f => /\.(jdx|dx|jcamp)$/i.test(f.name));
  $("name-form").hidden = true;
  if (!usable.length) return addJob(files.length === 1 ? files[0].name : plural(files.length, "file"), async () => { throw new Error("No .jdx files here. Choose files ending in .jdx or .dx."); });
  if (usable.length === 1) {
    pending = usable[0];
    $("import-name").value = pending.name.replace(/\.[^.]+$/, "");
    $("name-form").hidden = false; $("import-name").select();
  } else usable.forEach(f => importFile(f));
}

// ---------------------------------------------------------------- library
let irChart, fftChart;
function listCompounds() {
  const text = $("search").value.trim().toLowerCase();
  const found = state.compounds.filter(c => c.name.toLowerCase().includes(text));
  $("compounds").replaceChildren(...(found.length
    ? found.map(c => el("li", {}, el("button", {type: "button", "data-id": c.id, "aria-current": c.id === state.open ? "true" : null, onclick: () => { location.hash = "library/" + c.id; }}, label(c))))
    : [el("li", {class: "hint"}, state.compounds.length ? "No compound has that name." : "Nothing here yet.")]));
}
async function openCompound(id) {
  const box = $("detail");
  irChart?.destroy(); fftChart?.destroy(); irChart = fftChart = null;
  if (!id) { state.open = null; box.replaceChildren(el("p", {}, "Your library is empty. ", el("a", {href: "#add"}, "Add some spectra"), " to get started.")); return; }
  state.open = id; listCompounds();
  let c;
  try { c = await compound(id); } catch (error) { if (state.open === id) { state.open = null; box.replaceChildren(el("p", {class: "error"}, error.message)); } return; }
  if (state.open !== id) return;
  irChart?.destroy(); fftChart?.destroy();
  const ir = el("div", {class: "chart"}), fft = el("div", {class: "chart"});
  const versus = el("select", {onchange: draw}, el("option", {value: ""}, "Nothing"), ...state.compounds.filter(o => o.id !== id).map(o => el("option", {value: o.id}, label(o))));
  box.replaceChildren(
    el("div", {class: "head"}, el("div", {}, el("h2", {}, label(c)), el("p", {class: "hint"}, `${c.ir.x.length.toLocaleString()} points from ${Math.round(c.ir.x[0])} to ${Math.round(c.ir.x.at(-1))} cm⁻¹`)),
      el("div", {class: "row"}, el("label", {}, "Compare with", versus), el("button", {type: "button", onclick: () => remove(c)}, "Remove"))),
    el("h3", {}, "Infrared spectrum"), el("div", {class: "paper"}, ir),
    el("h3", {}, "Fourier transform"), el("div", {class: "paper"}, fft));
  irChart = new Chart(ir, {bands: state.status.bands});
  fftChart = new Chart(fft, {stems: true, reverse: false, xName: "Frequency index", yName: "FFT magnitude", height: 300});
  async function draw() {
    const both = [c];
    if (versus.value) both.push(await compound(Number(versus.value)));
    if (state.open !== id) return;
    const pens = kind => both.map((d, i) => ({name: label(d), pen: "ab"[i], ...d[kind]}));
    irChart.set(pens("ir")); fftChart.set(pens("fft"));
  }
  draw();
}
function remove(c) {
  $("dialog-title").textContent = `Remove ${c.name}?`;
  $("dialog-text").textContent = "It will no longer be used to identify spectra. This cannot be undone, but its saved files stay in your folders and you can import the .jdx file again.";
  $("dialog-ok").textContent = "Remove";
  const dialog = $("dialog"); dialog.returnValue = "";
  dialog.onclose = async () => {
    if (dialog.returnValue !== "ok") return;
    try { await api("compounds/" + c.id, {method: "DELETE"}); } catch (error) { $("detail").prepend(el("p", {class: "error", role: "alert"}, error.message)); return; }
    spectra.delete(c.id); state.open = null; await refresh();
    if (location.hash === "#library") route(); else location.hash = "library";
  };
  dialog.showModal();
}

// ---------------------------------------------------------------- calculator
const NAMES = {
  initial_temperature: ["Initial temperature", "K"], final_temperature: ["Final temperature", "K"],
  initial_volume: ["Initial volume", "cm³"], final_volume: ["Final volume", "cm³"],
  initial_pressure: ["Initial pressure", "bar"], final_pressure: ["Final pressure", "bar"],
};
const FROM = {
  final_temperature: [["initial_temperature", "initial_volume", "final_volume"], ["initial_temperature", "initial_pressure", "final_pressure"]],
  initial_temperature: [["final_temperature", "initial_volume", "final_volume"], ["final_temperature", "initial_pressure", "final_pressure"]],
  final_volume: [["initial_volume", "initial_temperature", "final_temperature"], ["initial_volume", "initial_pressure", "final_pressure"]],
  initial_volume: [["final_volume", "initial_temperature", "final_temperature"], ["final_volume", "initial_pressure", "final_pressure"]],
  final_pressure: [["initial_pressure", "initial_temperature", "final_temperature"]],
};
function calcTarget() {
  $("calc-from").replaceChildren(...FROM[$("calc-target").value].map((keys, i) => el("option", {value: i}, keys.map((k, n) => n ? NAMES[k][0].toLowerCase() : NAMES[k][0]).join(", "))));
  calcFrom();
}
function calcFrom() {
  const old = Object.fromEntries([...$("calc-values").querySelectorAll("input")].map(i => [i.name, i.value]));
  $("calc-values").replaceChildren(...FROM[$("calc-target").value][$("calc-from").value].map(k => el("label", {}, `${NAMES[k][0]} (${NAMES[k][1]})`, el("input", {type: "number", step: "any", name: k, required: true, value: old[k] || null}))));
  $("calc-result").textContent = ""; show($("calc-error"));
}
async function calculate(event) {
  event.preventDefault();
  const target = $("calc-target").value;
  show($("calc-error")); $("calc-result").textContent = "";
  try {
    const {result} = await post("calculate", {
      target, gamma: document.querySelector("[name=gas]:checked").value || $("gamma").value,
      values: Object.fromEntries([...$("calc-values").querySelectorAll("input")].map(i => [i.name, i.value]))});
    $("calc-result").textContent = `${NAMES[target][0]}: ${Number(result.toPrecision(5)).toLocaleString("en-US", {maximumSignificantDigits: 5})} ${NAMES[target][1]}`;
  } catch (error) { show($("calc-error"), error.message); }
}

// ---------------------------------------------------------------- files
const FOLDER_NAMES = {csv: "IR data", FFT: "FFT data", jdx: "JDX files", IR_image: "IR images", FFT_image: "FFT images", Results: "Results"};
async function loadFiles() {
  let folders;
  try { folders = await api("files"); } catch (error) { $("file-list").replaceChildren(el("p", {class: "error"}, error.message)); return; }
  const draw = () => {
    $("folders").replaceChildren(...folders.map(f => el("button", {type: "button", "aria-pressed": String(f.folder === state.folder), onclick: () => { state.folder = f.folder; draw(); }}, `${FOLDER_NAMES[f.folder]} (${f.files.length})`)));
    const {files} = folders.find(f => f.folder === state.folder);
    const url = f => `/files/${state.folder}/${encodeURIComponent(f.name)}`;
    const images = files.filter(f => f.name.endsWith(".png")), rest = files.filter(f => !f.name.endsWith(".png"));
    $("file-list").replaceChildren(
      ...(files.length ? [] : [el("p", {}, state.folder === "Results" ? "Results appear here after you identify a spectrum." : "Files appear here after you add a spectrum.")]),
      ...(rest.length ? [el("div", {class: "scroll block"}, el("table", {}, el("thead", {}, el("tr", {}, ...["File", "Size", "Saved"].map(h => el("th", {scope: "col"}, h)))),
        el("tbody", {}, ...rest.map(f => el("tr", {}, el("td", {}, el("a", {href: url(f) + "?download"}, f.name)), el("td", {}, `${Math.max(1, Math.round(f.size / 1024)).toLocaleString()} KB`), el("td", {}, new Date(f.modified * 1000).toLocaleString([], {dateStyle: "medium", timeStyle: "short"})))))))] : []),
      ...(images.length ? [el("div", {class: "gallery"}, ...images.map(f => el("button", {type: "button", onclick: () => { $("viewer-image").src = url(f); $("viewer-image").alt = f.name; $("viewer-save").href = url(f) + "?download"; $("viewer").showModal(); }}, el("img", {src: url(f), alt: "", loading: "lazy"}), el("span", {}, f.name))))] : []));
  };
  draw();
}

// ---------------------------------------------------------------- start
$("choose").onclick = newSpectrum;
$("identify-file").onchange = e => identify(e.target.files[0]);
dropTarget($("identify-paper"), files => identify(files[0]));
for (const radio of document.querySelectorAll("[name=scope]")) radio.onchange = () => { $("opt-compounds").hidden = radio.value !== "some"; };
$("download-form").onsubmit = e => {
  e.preventDefault();
  const names = [...new Set($("names").value.split(",").map(n => n.trim()).filter(Boolean))];
  names.forEach(name => addJob(name, () => post("download", {name})));
  $("names").value = "";
};
$("import-choose").onclick = () => $("import-files").click();
$("import-folder").onclick = () => $("import-dir").click();
for (const id of ["import-files", "import-dir"]) $(id).onchange = e => { const files = [...e.target.files]; e.target.value = ""; if (files.length) importFiles(files); };
dropTarget($("import-drop"), importFiles);
$("name-form").onsubmit = e => { e.preventDefault(); importFile(pending, $("import-name").value.trim()); $("name-form").hidden = true; };
$("name-cancel").onclick = () => { $("name-form").hidden = true; };
$("search").oninput = listCompounds;
$("calc-target").replaceChildren(...Object.keys(FROM).map(k => el("option", {value: k}, NAMES[k][0])));
$("calc-target").onchange = calcTarget; $("calc-from").onchange = calcFrom; $("calc").onsubmit = calculate;
for (const radio of document.querySelectorAll("[name=gas]")) radio.onchange = () => { $("gamma").disabled = radio.value !== ""; if (!radio.value) $("gamma").focus(); };
calcTarget();
window.addEventListener("hashchange", () => { route(); scrollTo(0, 0); });
try {
  await refresh();
  $("opt-max").value = state.status.defaults.maximum; $("opt-min").value = state.status.defaults.minimum;
} catch (error) { show($("identify-error"), error.message); }
paper = new Chart($("identify-chart"), {bands: state.status?.bands || []});
paper.set([]);
route();
