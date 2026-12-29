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
// The same compound can be in the library as a gas, a liquid and a solid.
const known = item => item.phase && item.phase !== "unknown" ? item.phase : "";
const label = item => {
  const twins = state.compounds.filter(c => c.name === item.name);
  if (twins.length < 2) return item.name;
  const alike = twins.filter(c => c.phase === item.phase);
  const which = known(item) || "sample";
  return `${item.name} (${which}${alike.length > 1 ? ` ${alike.findIndex(c => c.id === item.id) + 1}` : ""})`;
};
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
  if (view === "add") starter();
}

async function refresh() {
  [state.status, state.compounds] = await Promise.all([api("status"), api("compounds")]);
  const n = state.compounds.length;
  $("count").textContent = n;
  $("folder").textContent = state.status.folder;
  $("drop-note").replaceChildren(...(n
    ? [`It is compared with ${n === 1 ? "the one spectrum" : `all ${n.toLocaleString()} spectra`} in your library.`]
    : ["Your library is empty. ", el("a", {href: "#add"}, "Add the common compounds"), " to compare with first."]));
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
  form.append("signal", $("opt-signal").value);
  form.append("phase", document.querySelector("[name=phase]:checked").value);
  if ($("opt-atr").checked) form.append("atr", "1");
  if (document.querySelector("[name=scope]:checked").value === "some") {
    const ids = [...document.querySelectorAll("#opt-compounds input:checked")].map(i => i.value);
    if (!ids.length) { $("options").open = true; return show($("identify-error"), "Tick at least one spectrum to compare with, or choose the whole library."); }
    form.append("ids", ids.join(","));
  }
  $("identify-busy").hidden = false;
  try {
    state.file = file;
    state.result = await api("identify", {method: "POST", body: form});
    $("again").hidden = false;
    await showResult();
  } catch (error) {
    show($("identify-error"), `${file.name}: ${error.message}`);
    $("identify-error").scrollIntoView({block: "nearest"});
  } finally {
    $("identify-busy").hidden = true;
  }
}

function newSpectrum() { $("identify-file").value = ""; $("identify-file").click(); }

const VERDICTS = {
  strong: ["good", "Strong match"], likely: ["good", "Likely match"], mixture: ["warn", "Looks like a mixture"],
  group: ["warn", "Too similar to tell apart"], weak: ["warn", "Weak match"], none: ["bad", "No match in your library"],
};
const list = names => names.length < 3 ? names.join(" or ") : names.slice(0, -1).join(", ") + " or " + names.at(-1);

async function showResult() {
  const r = state.result, best = r.found[0], run = ++state.run;
  const [kind, words] = VERDICTS[r.verdict];
  const names = r.found.map(x => x.name);
  const title = {mixture: names.join(" and "), group: list(names), none: "Unknown compound", weak: `Possibly ${best.name}`}[r.verdict] || best.name;
  const exact = r.found.find(x => x.exact);
  $("drop").hidden = true;
  $("verdict").hidden = false;
  $("verdict").replaceChildren(
    el("h2", {}, title),
    el("div", {class: "state " + kind}, icon(kind), r.verdict === "none" ? `${words}. Closest is ${best.name}, ${fixed(best.similarity)}% similar` : `${words}, ${fixed(r.similarity)}% similar`),
    el("p", {}, exact ? "This exact spectrum is already in your library, so it matched itself. That does not test the identification." : r.explanation),
    el("div", {class: "facts"},
      el("span", {}, `${r.file_type}, read as ${r.signal}`),
      el("span", {}, r.phase === "unknown" ? "Sample type not known" : `Compared as a ${r.phase}`),
      r.air.length ? el("span", {}, `Subtracted ${r.air.join(" and ")} from the air`) : null,
      ...r.notes.map(n => el("span", {}, n))),
    el("div", {class: "actions row"}, el("button", {class: "primary", type: "button", onclick: newSpectrum}, "Identify another file")));

  const showParts = r.verdict !== "none";
  const parts = showParts ? r.found.slice(0, 5).map(item => el("div", {class: "part"},
    el("div", {class: "structure"}, "Looking up on PubChem"),
    el("div", {}, el("h3", {}, item.name), el("dl", {},
      ...[["Similarity", fixed(item.similarity) + "%"], ...(item.share ? [["Share of signal", item.share + "%"]] : []), ["Library sample", known(item) || "not known"]]
        .map(([k, v]) => el("div", {}, el("dt", {}, k), el("dd", {}, v))))))) : [];

  const ranking = el("tbody", {}, ...r.ranking.map(item => el("tr", {"data-id": item.id},
    el("td", {}, el("button", {class: "link", type: "button", onclick: async () => { await overlay(item); $("identify-paper").scrollIntoView({block: "nearest"}); }}, item.name)),
    el("td", {class: "meter"}, el("div", {}, el("i", {style: `width:${item.similarity}%`}), el("span", {}, fixed(item.similarity)))),
    el("td", {}, known(item) || "not known"))));

  $("results").hidden = false;
  $("results").replaceChildren(...[
    showParts && el("section", {class: "block"}, el("h2", {}, r.verdict === "mixture" ? `Mixture of ${names.length} compounds` : names.length > 1 ? "Compounds that fit" : "Compound"),
      el("p", {class: "hint"}, "Similarity is a score, not a probability."), el("div", {class: "parts"}, ...parts)),
    el("section", {class: "block groups"}, el("h2", {}, "Functional groups in this spectrum"),
      el("p", {class: "hint"}, "Read from the peaks, without using the library. A group that is not listed may still be present."),
      r.groups.length ? el("div", {class: "scroll"}, el("table", {}, el("thead", {}, el("tr", {}, ...["Group", "Certainty", "Seen at (cm⁻¹)", "Because of"].map(h => el("th", {scope: "col"}, h)))),
        el("tbody", {}, ...r.groups.map(g => el("tr", {}, el("td", {}, g.name), el("td", {}, g.certainty), el("td", {}, g.bands.join(", ")), el("td", {}, g.reason)))))) : el("p", {}, "No clear groups were found.")),
    el("section", {class: "block"}, el("h2", {}, "Closest compounds"),
      el("p", {class: "hint"}, `Compared with ${plural(r.compared, "compound")}. Choose one to draw it over your spectrum.`),
      el("div", {class: "scroll"}, el("table", {}, el("thead", {}, el("tr", {}, ...["Compound", "Similarity (%)", "Library sample"].map(h => el("th", {scope: "col"}, h)))), ranking))),
    el("section", {class: "block"}, el("h2", {}, "Saved results"),
      el("div", {class: "row"}, ...r.files.map(name => el("a", {href: `/files/Results/${encodeURIComponent(name)}?download`}, name)))),
  ].filter(Boolean));
  await overlay(best);
  $("verdict").scrollIntoView({block: "start"});
  if (parts.length) addDetails(r, parts, run);
}

async function overlay(item) {
  const r = state.result;
  const pens = [{name: `Your file, ${r.sample}`, pen: "a", ...r.spectrum}];
  try {
    const match = await compound(item.id);
    if (r !== state.result) return;
    pens.push({name: known(item) ? `${item.name}, ${item.phase}` : item.name, pen: "b", ...match.ir});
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
      note.replaceChildren(done.phases ? `Added ${done.phases.length === 1 ? "one spectrum" : done.phases.length + " spectra"}${done.phases.some(p => p !== "unknown") ? ` (${done.phases.filter(p => p !== "unknown").join(", ")})` : ""}. ` : `Added with ${done.points.toLocaleString()} points. ${done.notes.join(" ")} `, el("a", {href: "#library/" + done.id}, "View it"));
      await refresh();
    } catch (error) {
      row.classList.add("fail"); row.firstChild.replaceWith(icon("bad")); note.textContent = error.message;
    }
  });
}
function importFile(file, name, phase) {
  addJob(name || file.name, () => { const form = new FormData(); form.append("file", file); if (name) form.append("name", name); if (phase) form.append("phase", phase); return api("import", {method: "POST", body: form}); });
}
const usableFile = name => state.status.types.some(t => name.toLowerCase().endsWith(t)) || /\.\d{1,4}$/.test(name);
let pending = null;
function importFiles(files) {
  const usable = files.filter(f => usableFile(f.name));
  $("name-form").hidden = true;
  if (!usable.length) return addJob(files.length === 1 ? files[0].name : plural(files.length, "file"), async () => { throw new Error("No supported spectrum files here. Export them as CSV or JCAMP-DX."); });
  if (usable.length === 1) {
    pending = usable[0];
    $("import-name").value = pending.name.replace(/\.[^.]+$/, "");
    $("name-form").hidden = false; $("import-name").select();
  } else usable.forEach(f => importFile(f));
}

let starterTimer = null, starterSeen = -1;
async function starter(action) {
  clearTimeout(starterTimer);
  let s;
  try { s = action ? await post("starter", {action}) : await api("starter"); } catch (error) { $("starter-note").textContent = error.message; return; }
  const left = s.total - s.finished, minutes = Math.round(left * 18 / 60);
  const time = minutes > 90 ? `about ${Math.round(minutes / 60)} hours` : `about ${Math.max(1, minutes)} minutes`;
  $("starter-text").textContent = left
    ? `A bigger library identifies more compounds. This downloads gas, liquid and solid spectra of ${s.total} common compounds, the most common first. NIST asks for a pause between downloads, so the ${s.finished ? "rest takes" : "whole set takes"} ${time}. You can use the app meanwhile, and stop and continue whenever you like.`
    : `All ${s.total} common compounds have been checked.`;
  $("starter-bar").hidden = !s.finished && !s.running;
  $("starter-bar").max = s.total; $("starter-bar").value = s.finished;
  const button = $("starter-button");
  button.hidden = !left; button.disabled = s.stopping;
  button.textContent = s.running ? "Stop for now" : s.finished ? "Continue downloading" : "Download common compounds";
  button.onclick = () => starter(s.running ? "stop" : "start");
  $("starter-note").textContent = s.stopping ? "Stopping after this compound" : s.running ? `${s.finished} of ${s.total}. Downloading ${s.current}` : s.message || (s.finished && left ? `${s.finished} of ${s.total} done` : "");
  if (s.finished !== starterSeen) { if (starterSeen >= 0) await refresh(); starterSeen = s.finished; }
  if (s.running) starterTimer = setTimeout(starter, 4000);
}

// ---------------------------------------------------------------- library
let irChart, fftChart;
function listCompounds() {
  const text = $("search").value.trim().toLowerCase();
  const found = state.compounds.filter(c => c.name.toLowerCase().includes(text));
  $("compounds").replaceChildren(...(found.length
    ? found.map(c => el("li", {}, el("button", {type: "button", "data-id": c.id, "aria-current": c.id === state.open ? "true" : null, onclick: () => { location.hash = "library/" + c.id; }}, known(c) ? el("span", {class: "phase"}, c.phase) : null, c.name)))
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
  const sample = el("select", {onchange: async () => { await post(`compounds/${c.id}/phase`, {phase: sample.value}); c.phase = sample.value; await refresh(); }},
    ...[["unknown", "Not known"], ["gas", "Gas"], ["liquid", "Liquid or solution"], ["solid", "Solid"]].map(([v, t]) => el("option", {value: v, selected: v === c.phase}, t)));
  const ir = el("div", {class: "chart"}), fft = el("div", {class: "chart"});
  const versus = el("select", {onchange: draw}, el("option", {value: ""}, "Nothing"), ...state.compounds.filter(o => o.id !== id).map(o => el("option", {value: o.id}, label(o))));
  box.replaceChildren(
    el("div", {class: "head"}, el("div", {}, el("h2", {}, label(c)), el("p", {class: "hint"}, [`${Math.round(c.ir.x[0])} to ${Math.round(c.ir.x.at(-1))} cm⁻¹`, c.formula, c.cas && `CAS ${c.cas}`, c.source && `from ${c.source}`].filter(Boolean).join(", "))),
      el("div", {class: "row"}, el("label", {}, "Sample", sample), el("label", {}, "Compare with", versus), el("button", {type: "button", onclick: () => remove(c)}, "Remove"))),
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
async function accuracy() {
  const box = $("detail");
  irChart?.destroy(); fftChart?.destroy(); irChart = fftChart = null; state.open = null; listCompounds();
  box.replaceChildren(el("p", {role: "status"}, "Checking every compound that has two or more spectra"));
  let a;
  try { a = await api("accuracy"); } catch (error) { box.replaceChildren(el("p", {class: "error"}, error.message)); return; }
  if (state.open) return;
  const of = ([right, total]) => total ? `${right} of ${total} right` : "none to test yet";
  box.replaceChildren(el("h2", {}, "Accuracy with your library"),
    ...(a.tested ? [
      el("p", {class: "big"}, `${a.right} of ${a.tested} right`),
      el("p", {}, "Each spectrum was hidden in turn and identified from other measurements of the same compound."),
      el("dl", {}, ...[["In the top three", `${a.top_three} of ${a.tested}`], ["Same sample type", of(a.same)], ["Gas against liquid or solid", of(a.different)]].map(([k, v]) => el("div", {}, el("dt", {}, k), el("dd", {}, v)))),
      ...(a.mistakes.length ? [el("div", {class: "scroll block"}, el("h3", {}, "Mistakes"), el("table", {}, el("thead", {}, el("tr", {}, ...["Compound", "Sample", "Named as"].map(h => el("th", {scope: "col"}, h)))), el("tbody", {}, ...a.mistakes.map(m => el("tr", {}, el("td", {}, m.name), el("td", {}, m.phase), el("td", {}, m.answer))))))] : []),
      el("p", {class: "hint"}, `This tests compounds that are in the library, among ${a.compounds} compounds. It gets harder as the library grows, and it does not cover compounds you have not added.`),
    ] : [el("p", {}, "To test accuracy, the library needs at least one compound with two different spectra, such as a gas and a liquid. ", el("a", {href: "#add"}, "Add the common compounds"), " to get these.")]));
}
function remove(c) {
  $("dialog-title").textContent = `Remove ${c.name}?`;
  $("dialog-text").textContent = "It will no longer be used to identify spectra. This cannot be undone, but its saved files stay in your folders and you can add it again.";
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
$("name-form").onsubmit = e => { e.preventDefault(); importFile(pending, $("import-name").value.trim(), $("import-phase").value); $("name-form").hidden = true; };
$("name-cancel").onclick = () => { $("name-form").hidden = true; };
$("search").oninput = listCompounds;
$("accuracy-button").onclick = accuracy;
$("again").onclick = () => identify(state.file);
$("calc-target").replaceChildren(...Object.keys(FROM).map(k => el("option", {value: k}, NAMES[k][0])));
$("calc-target").onchange = calcTarget; $("calc-from").onchange = calcFrom; $("calc").onsubmit = calculate;
for (const radio of document.querySelectorAll("[name=gas]")) radio.onchange = () => { $("gamma").disabled = radio.value !== ""; if (!radio.value) $("gamma").focus(); };
calcTarget();
window.addEventListener("hashchange", () => { route(); scrollTo(0, 0); });
try {
  await refresh();
} catch (error) { show($("identify-error"), error.message); }
paper = new Chart($("identify-chart"), {bands: state.status?.bands || []});
paper.set([]);
route();
