// Motor de cálculo: Python (Pyodide) + SymPy dentro de un Web Worker.
const PYODIDE_VERSION = "0.26.4";
importScripts(`https://cdn.jsdelivr.net/pyodide/v${PYODIDE_VERSION}/full/pyodide.js`);
let py = null;
const post = m => self.postMessage(m);

async function init() {
  post({type: "progress", text: "Descargando el motor de Python…"});
  py = await loadPyodide();
  post({type: "progress", text: "Cargando SymPy y NumPy (solo tarda la primera vez)…"});
  await py.loadPackage(["sympy", "numpy"]);
  post({type: "progress", text: "Iniciando el motor algebraico…"});
  for (const f of ["engine.py", "steps.py", "catalog.py", "plots.py"]) {
    const t = await (await fetch("py/" + f)).text();
    py.FS.writeFile("/home/pyodide/" + f, t);
  }
  py.runPython(`
import sys, json, base64
sys.path.insert(0, "/home/pyodide")
from engine import Session
_S = Session()
def run_json(text, settings_json):
    r = _S.run(text, json.loads(settings_json))
    r["snapshot"] = base64.b64encode(r["snapshot"]).decode()
    return json.dumps(r)
def steps_json(sid):
    return json.dumps(_S.get_steps(int(sid)))
def restore_b64(b):
    _S.restore(base64.b64decode(b))
    return json.dumps(_S.var_info())
`);
  post({type: "ready"});
}

self.onmessage = async (e) => {
  const m = e.data;
  try {
    if (m.type === "init") await init();
    else if (m.type === "exec") post({type: "result", data: JSON.parse(py.globals.get("run_json")(m.text, JSON.stringify(m.settings)))});
    else if (m.type === "steps") post({type: "steps", id: m.id, list: JSON.parse(py.globals.get("steps_json")(m.id))});
    else if (m.type === "restore") { post({type: "restored", vars: JSON.parse(py.globals.get("restore_b64")(m.snapshot))}); }
  } catch (err) {
    post({type: "error", text: String(err && err.message || err)});
  }
};
