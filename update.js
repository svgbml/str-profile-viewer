'use strict';
// The updater of https://github.com/svgbml/tool-starter. The release workflow puts the newest program and latest.json
// on the branch "program". Only for the downloaded file: a page on the web is always the newest version.
const canUpdate = location.protocol === 'file:';
const updateSource = `https://raw.githubusercontent.com/svgbml/${TOOL.id}/program/`;
let updateState = null, newest = null, later = false, sealed = false; // newest: { version, bytes }, downloaded and checked

const isNewer = (a, b) => { // compares number by number, so 1.10.0 is newer than 1.9.0
  const [x, y] = [a, b].map((v) => v.split('.').map(Number)), i = x.findIndex((n, k) => n !== y[k]);
  return i >= 0 && x[i] > y[i];
};
async function getUpdate(name) {
  const r = await fetch(updateSource + name, { cache: 'no-store', credentials: 'omit', referrerPolicy: 'no-referrer', signal: AbortSignal.timeout(20000) });
  if (!r.ok) throw new Error(r.status);
  return r;
}
function renderUpdate() {
  const vars = { v: newest?.version, now: TOOL.version };
  $('update').hidden = !newest || later;
  $('updateText').textContent = newest ? t(updateState === 'updateSaved' || updateState === 'updateWriteFail' ? updateState : 'updateNew', vars) : '';
  $('updates').hidden = !canUpdate;
  $('version').textContent = t('version', vars);
  $('updateAuto').checked = recall('auto') !== 'no';
  $('updateCheck').disabled = sealed || updateState === 'updateBusy';
  $('updatePage').href = `https://github.com/svgbml/${TOOL.id}/releases/latest`;
  $('updateState').textContent = sealed && !newest ? t('updateSealed') : updateState ? t(updateState, vars) : '';
}
async function checkUpdate() {
  updateState = 'updateBusy';
  renderUpdate();
  try {
    const { version, sha256 } = await (await getUpdate('latest.json')).json();
    if (!/^\d+\.\d+\.\d+$/.test(version)) throw new Error('version');
    remember('newest', version);
    if (isNewer(version, TOOL.version)) {
      const bytes = await (await getUpdate(`v${version}.html`)).arrayBuffer();
      const hash = [...new Uint8Array(await crypto.subtle.digest('SHA-256', bytes))].map((b) => b.toString(16).padStart(2, '0')).join('');
      if (hash !== sha256) throw new Error('incomplete download');
      newest = { version, bytes };
      later = false;
      updateState = 'updateNew';
    } else updateState = 'updateNone';
  } catch { updateState = 'updateFail'; } // offline, no release yet, or an incomplete download
  remember('checked', Date.now());
  renderUpdate();
}
/** Chrome and Edge can replace the program itself; other browsers save the new file as a download. */
async function installUpdate() {
  const { version, bytes } = newest;
  if (!globalThis.showSaveFilePicker) {
    download(TOOL.file, [bytes]);
    updateState = 'updateSaved';
    return renderUpdate();
  }
  try {
    const own = decodeURIComponent(location.pathname.split('/').pop()) || TOOL.file;
    const handle = await showSaveFilePicker({ id: 'program', startIn: 'downloads', suggestedName: own, types: [{ accept: { 'text/html': ['.html'] } }] });
    const out = await handle.createWritable();
    await out.write(bytes);
    await out.close();
    remember('installed', version);
    location.reload(); // the same file, now with the new version in it
  } catch (e) {
    if (e.name === 'AbortError') return; // the person closed the window
    updateState = 'updateWriteFail';
    renderUpdate();
  }
}
/** After this the browser refuses every connection until the page is loaded again. Called before a file is read. */
function seal() {
  if (sealed) return;
  sealed = true;
  const policy = document.createElement('meta');
  policy.httpEquiv = 'Content-Security-Policy';
  policy.content = "connect-src 'none'";
  document.head.append(policy);
  renderUpdate();
}
/** Called once, at the end of app.js. */
function startUpdates() {
  $('updateCheck').onclick = checkUpdate;
  $('updateInstall').onclick = installUpdate;
  $('updateLater').onclick = () => { later = true; renderUpdate(); };
  $('updateAuto').onchange = (e) => remember('auto', e.target.checked ? 'yes' : 'no');
  const installed = recall('installed'); // set just before the restart after an update
  if (installed) {
    remember('installed', '');
    setStatus(() => t(installed === TOOL.version ? 'updateDone' : 'updateElsewhere', { v: installed }));
    if (installed !== TOOL.version) return;
  }
  if (canUpdate && recall('auto') !== 'no' && (!(Date.now() - recall('checked') < 864e5) || isNewer(recall('newest') || TOOL.version, TOOL.version))) checkUpdate();
}
