// Headless DOM + Canvas2D smoke test for T011 single-file replay.html. Pure ASCII.
'use strict';
const fs = require('fs');
const path = require('path');
const vm = require('vm');

const ROOT = path.resolve(__dirname, '..');
const htmlPath = path.join(ROOT, 'replay.html');
const jsPath = path.join(ROOT, 'data', 'replay_script.js');
const html = fs.readFileSync(htmlPath, 'utf8');

for (let i = 0; i < html.length; i++) {
  if (html.charCodeAt(i) > 127) {
    throw new Error('Non-ASCII char in replay.html at ' + i);
  }
}
if (html.includes('__T011_BUNDLE_JSON__')) {
  throw new Error('Unreplaced bundle placeholder in replay.html');
}
const mBundle = html.match(/<script id="bundle-data" type="application\/json">([\s\S]*?)<\/script>/);
if (!mBundle) throw new Error('bundle-data script block not found');
const parsedBundle = JSON.parse(mBundle[1]);

let drawCalls = 0;
function checkNums(name, args) {
  for (const a of args) {
    if (typeof a === 'number' && !Number.isFinite(a)) {
      throw new Error('Non-finite numeric argument to ' + name + ': ' + a);
    }
  }
}
function makeCtx() {
  const target = {};
  return new Proxy(target, {
    get(t, prop) {
      if (prop in t) return t[prop];
      if (prop === 'setLineDash') {
        return function (arr) {
          if (!Array.isArray(arr) || arr.some(x => !(typeof x === 'number' && x >= 0))) {
            throw new Error('Invalid setLineDash array');
          }
        };
      }
      return function (...args) {
        drawCalls++;
        if (prop === 'arc') {
          checkNums('arc', args);
          if (args[2] < 0) throw new Error('Negative arc radius: ' + args[2]);
        } else {
          checkNums(String(prop), args);
        }
      };
    },
    set(t, prop, value) {
      t[prop] = value;
      return true;
    }
  });
}

const CANVAS_SIZES = {
  cvOn: [740, 400], cvOff: [740, 400], cvInitEq: [780, 360], cvNat: [780, 360],
  chRadVsPos: [700, 330], chRadVsPosNet: [700, 330], chSameVsMixed: [1400, 330],
  chShape: [1400, 330], chNet: [1400, 330], chRec: [1400, 330], chSpin: [1400, 330]
};

const elements = {};
elements['bundle-data'] = {
  id: 'bundle-data', value: '', checked: false, textContent: mBundle[1], innerHTML: mBundle[1],
  style: {}, width: 0, height: 0, children: [], _ev: {},
  appendChild() {}, addEventListener() {}, getContext() { return null; }
};
function getEl(id) {
  if (!elements[id]) {
    const sz = CANVAS_SIZES[id] || [1400, 330];
    const ctx = makeCtx();
    const el = {
      id, value: '0', checked: (id === 'chkGhost'), textContent: '', innerHTML: '',
      style: {}, width: sz[0], height: sz[1], children: [], _ev: {},
      appendChild(c) { this.children.push(c); },
      addEventListener(type, fn) { (this._ev[type] = this._ev[type] || []).push(fn); },
      getContext() { return ctx; }
    };
    elements[id] = el;
  }
  return elements[id];
}

const rafQueue = [];
const context = {
  console,
  performance: { now: (() => { let t = 0; return () => (t += 16.7); })() },
  requestAnimationFrame: (cb) => { rafQueue.push(cb); return rafQueue.length; },
  Math, JSON, Number, String, Array, Object, parseInt, parseFloat, isFinite,
  document: {
    getElementById: getEl,
    createElement: (tag) => ({ tag, value: '', textContent: '', innerHTML: '' })
  },
  window: { addEventListener: () => {} }
};
vm.createContext(context);
const jsCode = fs.readFileSync(jsPath, 'utf8');
for (let i = 0; i < jsCode.length; i++) {
  if (jsCode.charCodeAt(i) > 127) throw new Error('Non-ASCII char in replay_script.js at ' + i);
}
vm.runInContext(jsCode, context, { filename: 'replay_script.js' });

function fire(id, ev, arg) {
  const el = getEl(id);
  (el._ev[ev] || []).forEach(fn => fn.call(el, arg !== undefined ? arg : { target: el }));
  if ((el.innerHTML || '').includes('NaN') || (el.innerHTML || '').includes('undefined')) {
    throw new Error('Bad token NaN/undefined in innerHTML of ' + id + ' after ' + ev);
  }
  if ((el.textContent || '').includes('NaN')) {
    throw new Error('NaN in textContent of ' + id);
  }
}

const scenSel = getEl('scenSel');
const nScen = parsedBundle.scenarios.length;
if (nScen < 1) throw new Error('No scenarios bundled in replay');
if (scenSel.children.length !== nScen) throw new Error('scenSel option count mismatch');

const testIndices = Array.from(new Set([0, 1, Math.floor(nScen / 2), nScen - 1]));
for (const si of testIndices) {
  scenSel.value = String(si);
  fire('scenSel', 'change');
  getEl('chkAligned').checked = true; fire('chkAligned', 'change');
  getEl('chkAligned').checked = false; fire('chkAligned', 'change');
  getEl('posModeSel').value = 'mag'; getEl('magSel').value = '2000';
  getEl('radMagSel').value = '1000'; getEl('zoomSel').value = '2';
  fire('posModeSel', 'change'); fire('magSel', 'change');
  fire('radMagSel', 'change'); fire('zoomSel', 'change');
  getEl('posModeSel').value = 'true'; getEl('radMagSel').value = '1';
  getEl('zoomSel').value = '1'; fire('posModeSel', 'change');
  fire('timeSlider', 'input', { target: { value: '500' } });
  for (const mv of ['net_mean_edge_um', 'net_center_disp_um', 'net_mean_r_delta_um',
                    'net_e01_e23_um', 'net_V_um3', 'net_V_abs_um3', 'net_H_um']) {
    getEl('netMetricSel').value = mv;
    fire('netMetricSel', 'change');
  }
}

// Play / tick / pause cycle
getEl('btnPlay').textContent = 'Play';
fire('btnPlay', 'click');
if (getEl('btnPlay').textContent !== 'Pause') throw new Error('Play button did not switch to Pause');
let kCounter = 10;
function performanceNowStep() { return 16.7 * (kCounter++); }
for (let k = 0; k < 3 && rafQueue.length; k++) {
  const cb = rafQueue.shift();
  cb(performanceNowStep());
}
fire('btnPlay', 'click');
if (getEl('btnPlay').textContent !== 'Play') throw new Error('Pause button did not switch back to Play');

for (const v of ['0', '500', '1000']) {
  getEl('natSlider').value = v;
  fire('natSlider', 'input');
}
if (!getEl('recNote').textContent || getEl('recNote').textContent.includes('Loading')) {
  throw new Error('Recovery note not rendered');
}
if (!getEl('tableWrap').innerHTML.includes('<table')) throw new Error('Metric tables missing');

process.stdout.write('SMOKE_OK scenarios=' + nScen + ' drawCalls=' + drawCalls +
  ' pulseRec=' + (parsedBundle.recovery.series.length > 0) + '\n');
