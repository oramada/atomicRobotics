"""Self-contained single-file HTML template for T011 interactive replay. Pure ASCII."""

HTML_TEMPLATE = r"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<title>T011 Four-Particle Interactive Replay and Evidence Plots</title>
<style>
body { font-family: "Segoe UI", Arial, sans-serif; margin: 0; background: #f4f6f8; color: #1d2733; }
header { background: #16283f; color: #fff; padding: 14px 22px; }
header h1 { margin: 0 0 6px 0; font-size: 20px; }
header .sub { font-size: 12px; color: #cfe0f5; line-height: 1.45; }
.card { background: #fff; margin: 14px 18px; padding: 14px 16px; border-radius: 8px; box-shadow: 0 1px 4px rgba(0,0,0,0.08); }
.card h2 { margin: 0 0 8px 0; font-size: 16px; color: #16283f; }
.card p.note { margin: 4px 0 10px 0; font-size: 12px; color: #4a5868; line-height: 1.45; }
.controls { display: flex; flex-wrap: wrap; gap: 10px 18px; align-items: center; font-size: 13px; margin-bottom: 8px; }
.controls label { display: inline-flex; align-items: center; gap: 6px; }
select, button, input[type=range] { font-size: 13px; }
button { background: #1f5fa8; color: #fff; border: 0; border-radius: 5px; padding: 6px 12px; cursor: pointer; }
button:hover { background: #194e8a; }
canvas { background: #fbfcfe; border: 1px solid #d5dde8; border-radius: 6px; display: block; max-width: 100%; }
.row2 { display: flex; flex-wrap: wrap; gap: 14px; }
.row2 > div { flex: 1 1 460px; }
.small-title { font-size: 13px; font-weight: 600; margin: 4px 0; }
table.metrics { border-collapse: collapse; font-size: 12px; width: 100%; margin-top: 8px; }
table.metrics th, table.metrics td { border: 1px solid #d8e0ea; padding: 4px 6px; text-align: right; }
table.metrics th { background: #eef3f9; text-align: left; }
table.metrics td.k { text-align: left; font-weight: 600; background: #f8fafc; }
table.cred { border-collapse: collapse; font-size: 11px; width: 100%; margin-top: 8px; }
table.cred th, table.cred td { border: 1px solid #d8e0ea; padding: 3px 5px; text-align: left; }
.warn { background: #fff6e5; border-left: 4px solid #e6a23c; padding: 8px 10px; font-size: 12px; margin: 8px 0; color: #5c3d00; }
.okbox { background: #eef7ee; border-left: 4px solid #2d8a3c; padding: 8px 10px; font-size: 12px; margin: 8px 0; color: #1f4d28; }
</style>
</head>
<body>
<header>
  <h1>T011 Four-Particle Interactive Trajectory Replay</h1>
  <div class="sub">Every coordinate, radius and curve comes from real scheme-C solver trajectories (or is labelled UNOBSERVED if a run did not complete). Left: driven tetrahedron. Right: synchronous undriven control at the same physical time. Drag cvOn / cvOff / cvInitEq canvases to rotate the shared 3D camera. MAT_S blue, MAT_D orange. Pure offline single file, zero external libraries.</div>
</header>

<div class="card" id="sec1">
  <h2>1. Initial compressed structure vs exact static equilibrium structure (TRUE SCALE M = 1)</h2>
  <p class="note">True scale (camera zoom only, M = 1). Initial compressed TET has edge 0.048 m (q = 0.96, red elastic-overlap edges where d_ij &lt; r_i + r_j = 0.05 m); static equilibrium X0 has edge 0.05 m (q = 1, touching rest). Core overlap distance is core_d = 1.4h = 0.035 m, far below 0.048 m: initial overlap is ordinary elastic contact, NOT core overlap. Below right is the real sealed T010 G4 S0 un-driven natural decompression trajectory (u = 0) from that compressed state; this natural relaxation is physics relaxation, not a command response.</p>
  <div class="row2">
    <div><div class="small-title">True scale: Initial compressed (left) and Equilibrium X0 (right)</div><canvas id="cvInitEq" width="780" height="360"></canvas></div>
    <div>
      <div class="small-title">Natural relaxation from compressed state (T010 Q4_S0 G4, u = 0, TRUE SCALE): <span id="natTimeTxt">t = 0 s</span></div>
      <canvas id="cvNat" width="780" height="360"></canvas>
      <div class="controls"><label>Frame: <input type="range" id="natSlider" min="0" max="1000" value="0" style="width:260px"></label><span id="natMeanTxt"></span></div>
    </div>
  </div>
</div>

<div class="card" id="secReplay">
  <h2>2. Synchronous replay: driven vs undriven tetrahedron (real trajectories + live exact metrics)</h2>
  <div class="controls">
    <label>Scenario: <select id="scenSel"></select></label>
    <label><input type="checkbox" id="chkAligned"> Remove rigid translation/rotation (Kabsch align on to off at each frame)</label>
    <label><input type="checkbox" id="chkGhost" checked> Draw off ghost wireframe on driven canvas</label>
  </div>
  <div class="controls">
    <label><input type="range" id="timeSlider" min="0" max="1000" value="0" style="width:360px"></label>
    <button id="btnPlay">Play</button>
    <label>Speed: <select id="speedSel"><option value="0.25">0.25x</option><option value="0.5">0.5x</option><option value="1" selected>1x</option><option value="2">2x</option><option value="4">4x</option><option value="10">10x</option></select></label>
    <span id="timeTxt"></span>
  </div>
  <div class="controls">
    <label>Position mode:
      <select id="posModeSel">
        <option value="true">True scale M_pos = 1 (positions exact)</option>
        <option value="mag">Magnify net position difference (p_on - p_off) by M_pos</option>
      </select>
    </label>
    <label>M_pos: <select id="magSel"><option value="5">5x</option><option value="10">10x</option><option value="50">50x</option><option value="100">100x</option><option value="500" selected>500x</option><option value="2000">2000x</option><option value="10000">10000x</option></select></label>
    <label>Radius-change magnification M_r (left canvas only): <select id="radMagSel"><option value="1" selected>1x (true radii)</option><option value="10">10x</option><option value="50">50x</option><option value="100">100x</option><option value="500">500x</option></select></label>
    <label>Camera zoom: <select id="zoomSel"><option value="0.25">0.25x</option><option value="0.5">0.5x</option><option value="0.75">0.75x</option><option value="1" selected>1x</option><option value="1.5">1.5x</option><option value="2">2x</option><option value="3">3x</option><option value="5">5x</option></select></label>
  </div>
  <div id="magWarning" class="warn"></div>
  <div id="credLine" class="note"></div>
  <div class="row2">
    <div><div class="small-title">Driven trajectory (<span id="drvLabel"></span>)</div><canvas id="cvOn" width="740" height="400"></canvas></div>
    <div><div class="small-title">Undriven control at TRUE positions and TRUE radii (M_pos = 1, M_r = 1)</div><canvas id="cvOff" width="740" height="400"></canvas></div>
  </div>
  <div id="tableWrap"></div>
</div>

<div class="card">
  <h2>3. Particle radius change vs center-position change (Item 3, independent curves)</h2>
  <p class="note">Left: driven-run physical changes from its own t=0 (mean radius change mean(r_i - h) in um and mean center-to-center edge change in um). Right: pure net command contribution relative to synchronous undriven control (net mean radius change on-off in um and mean per-particle net center displacement mean |x_on - x_off| in um, plus net mean edge change on-off). True solver values, never magnified.</p>
  <div class="row2">
    <div><canvas id="chRadVsPos" width="700" height="330"></canvas></div>
    <div><canvas id="chRadVsPosNet" width="700" height="330"></canvas></div>
  </div>
</div>

<div class="card">
  <h2>4. Mean edge change: same-material (4S) vs mixed-material (2S2D) (Item 4)</h2>
  <p class="note" id="smNote">Comparable pre-registered pair on same grid and horizon.</p>
  <canvas id="chSameVsMixed" width="1400" height="330"></canvas>
</div>

<div class="card">
  <h2>5. True shape change after removing translation, rotation and global scale (Item 5)</h2>
  <p class="note">shape_dev_um: Kabsch RMS between centered positions divided by current mean edge and initial centered positions divided by initial mean edge, times initial mean edge (um). Pure uniform size scaling gives zero on this curve. Net shape: Kabsch RMS between on and off current normalized shapes, times initial off mean edge (um).</p>
  <canvas id="chShape" width="1400" height="330"></canvas>
</div>

<div class="card">
  <h2>6. Net drive effect Y_on - Y_off vs time (Item 6, true solver values)</h2>
  <div class="controls"><label>Net metric: <select id="netMetricSel">
    <option value="net_mean_edge_um">net mean edge on-off (um)</option>
    <option value="net_center_disp_um">mean net |x_on - x_off| (um)</option>
    <option value="net_mean_r_delta_um">net mean radius change on-off (um)</option>
    <option value="net_e01_e23_um">net (e01 - e23) on-off (um)</option>
    <option value="net_V_abs_um3">net |V| volume change on-off (um^3)</option>
    <option value="net_V_um3">net signed V on-off (um^3, X0 V &lt; 0)</option>
    <option value="net_H_um">net signed H on-off (um, X0 H &lt; 0)</option>
  </select></label></div>
  <canvas id="chNet" width="1400" height="330"></canvas>
</div>

<div class="card">
  <h2>7. Recovery after switch-off (Item 7: real pulse data only, NEVER synthesized)</h2>
  <p class="note" id="recNote">Loading recovery data...</p>
  <canvas id="chRec" width="1400" height="330"></canvas>
</div>

<div class="card">
  <h2>8. Q2/Q5 early-spin convergence curves on scheme C (Item 8)</h2>
  <p class="note">Plain and trapezoid-weighted (TW) RMS differences of spin w between adjacent grids over early window [0, 3.125e-4] s from sealed a004, legacy tolerance w &lt;= 0.01 s^-1 (red dashed line). Logarithmic y axis. Reference G7 established per frozen a004 rule.</p>
  <canvas id="chSpin" width="1400" height="330"></canvas>
</div>

<div class="card">
  <h2>Section 10 net-drive credibility table (verbatim frozen analyzer verdicts)</h2>
  <p class="note">Copied read-only from a008 / a009 frozen analyzer outputs (a008_net_credibility.csv and a009_net_credibility.csv). Units of net_g1/net_g2/net_g3 and U_num are native metric units (m for mean_edge, dimensionless for shape_dev_norm, etc.). Verdict UNRESOLVED_* means unresolved net drive, NOT proof of zero physical effect.</p>
  <div id="credTableWrap"></div>
</div>

<div class="card">
  <h2>Coverage, non-completed runs and provenance notes</h2>
  <div id="coverageWrap"></div>
</div>

<script id="bundle-data" type="application/json">__T011_BUNDLE_JSON__</script>
<script>
var DATA = JSON.parse(document.getElementById('bundle-data').textContent);
var PAIRS = [[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]];
var ENAMES = ['01','02','03','12','13','23'];
var yaw = 0.55, pitch = 0.35;
var playing = false, lastTick = 0;
var frameIdx = 0;

function dist(a, b) { var dx=a[0]-b[0], dy=a[1]-b[1], dz=a[2]-b[2]; return Math.sqrt(dx*dx+dy*dy+dz*dz); }
function centroid(P) {
  var c=[0,0,0];
  for (var i=0;i<P.length;i++){ c[0]+=P[i][0]; c[1]+=P[i][1]; c[2]+=P[i][2]; }
  return [c[0]/P.length, c[1]/P.length, c[2]/P.length];
}
function rotPt(p) {
  var cy=Math.cos(yaw), sy=Math.sin(yaw), cp=Math.cos(pitch), sp=Math.sin(pitch);
  var x1 = cy*p[0] + sy*p[2];
  var z1 = -sy*p[0] + cy*p[2];
  var y2 = cp*p[1] - sp*z1;
  var z2 = sp*p[1] + cp*z1;
  return [x1, y2, z2];
}
function proj(p, cx, cy, s) {
  var q = rotPt(p);
  return [cx + q[0]*s, cy - q[1]*s, q[2]];
}
function meanRads(R) { return (R[0]+R[1]+R[2]+R[3])/4; }
function edgesOf(P) { var e=[]; for(var k=0;k<6;k++) e.push(dist(P[PAIRS[k][0]], P[PAIRS[k][1]])); return e; }
function meanEdge(P) { var e=edgesOf(P), s=0; for(var k=0;k<6;k++) s+=e[k]; return s/6; }

function drawTet(canvas, pos, rad, opts) {
  opts = opts || {};
  var ctx = canvas.getContext('2d');
  if (!opts.overlay) { ctx.clearRect(0, 0, canvas.width, canvas.height); }
  var c = centroid(pos);
  var s = opts.scale || 3900;
  var p2 = [];
  for (var i=0;i<4;i++){ p2.push(proj([pos[i][0]-c[0], pos[i][1]-c[1], pos[i][2]-c[2]], canvas.width/2, canvas.height/2+8, s)); }
  var order = [0,1,2,3];
  order.sort(function(a,b){ return p2[a][2] - p2[b][2]; });
  var cols = opts.matColors || ['#2b78c5','#2b78c5','#e8862b','#e8862b'];
  for (var k=0;k<PAIRS.length;k++){
    var i0 = PAIRS[k][0], j0 = PAIRS[k][1];
    ctx.save();
    if (opts.dash) ctx.setLineDash(opts.dash);
    ctx.strokeStyle = opts.edgeColor || '#3a4b5c';
    ctx.lineWidth = opts.lineW || 2.0;
    ctx.beginPath(); ctx.moveTo(p2[i0][0], p2[i0][1]); ctx.lineTo(p2[j0][0], p2[j0][1]); ctx.stroke();
    ctx.restore();
  }
  for (var ii=0; ii<4 && !opts.edgesOnly; ii++){
    var idx = order[ii];
    var rpx = Math.max(2, rad[idx]*s);
    ctx.globalAlpha = opts.alpha !== undefined ? opts.alpha : 0.40;
    ctx.fillStyle = cols[idx];
    ctx.beginPath(); ctx.arc(p2[idx][0], p2[idx][1], rpx, 0, 2*Math.PI); ctx.fill();
    ctx.globalAlpha = 0.95;
    ctx.lineWidth = 1.2; ctx.strokeStyle = cols[idx];
    ctx.stroke();
    ctx.fillStyle = '#111';
    ctx.font = 'bold 12px sans-serif';
    ctx.fillText('p'+idx, p2[idx][0]-6, p2[idx][1]+4);
  }
  ctx.globalAlpha = 1.0;
  if (opts.drawScaleBar !== false) {
    var barPx = 0.01 * s;
    ctx.strokeStyle = '#333'; ctx.lineWidth = 2;
    ctx.beginPath(); ctx.moveTo(16, 28); ctx.lineTo(16+barPx, 28); ctx.stroke();
    ctx.fillStyle = '#333'; ctx.font = '11px sans-serif';
    ctx.fillText('bar = 10 mm (' + barPx.toFixed(1) + ' px)', 16, 18);
  }
  if (opts.banner) {
    ctx.fillStyle = opts.bannerColor || '#8c1d18';
    ctx.font = 'bold 11.5px sans-serif';
    ctx.fillText(opts.banner, 12, canvas.height-26);
  }
  if (opts.banner2) {
    ctx.fillStyle = '#333'; ctx.font = '11px sans-serif';
    ctx.fillText(opts.banner2, 12, canvas.height-10);
  }
}

function bindRotate(cv) {
  var drag = false, lx = 0, ly = 0;
  cv.addEventListener('mousedown', function(e){ drag=true; lx=e.clientX; ly=e.clientY; });
  window.addEventListener('mouseup', function(){ drag=false; });
  window.addEventListener('mousemove', function(e){
    if (!drag) return;
    yaw += (e.clientX-lx)*0.008; pitch += (e.clientY-ly)*0.008;
    lx=e.clientX; ly=e.clientY;
    renderAll();
    renderNat();
  });
}

function curS() {
  if (!DATA.scenarios || DATA.scenarios.length === 0) return null;
  var v = parseInt(document.getElementById('scenSel').value || '0', 10);
  if (!isFinite(v) || v < 0 || v >= DATA.scenarios.length) v = 0;
  return DATA.scenarios[v];
}

function initReplayControls() {
  var sel = document.getElementById('scenSel');
  sel.innerHTML = '';
  DATA.scenarios.forEach(function(s, i){
    var o = document.createElement('option');
    o.value = i; o.textContent = s.label;
    sel.appendChild(o);
  });
  sel.addEventListener('change', function(){ frameIdx=0; document.getElementById('timeSlider').value=0; renderAll(); });
  ['chkAligned','chkGhost','posModeSel','magSel','radMagSel','zoomSel'].forEach(function(id){
    document.getElementById(id).addEventListener('change', renderAll);
  });
  document.getElementById('timeSlider').addEventListener('input', function(e){
    var s = curS(); if (!s) return;
    frameIdx = Math.round(e.target.value/1000*(s.times.length-1)); renderAll();
  });
  document.getElementById('btnPlay').addEventListener('click', function(){
    playing = !playing; this.textContent = playing ? 'Pause' : 'Play';
    lastTick = performance.now();
    if (playing) requestAnimationFrame(tick);
  });
  document.getElementById('speedSel').addEventListener('change', function(){ renderAll(); });
  document.getElementById('netMetricSel').addEventListener('change', function(){ drawNetChart(); });
  document.getElementById('natSlider').addEventListener('input', renderNat);
}

function tick(now) {
  if (!playing) return;
  var s = curS(); if (!s) { playing = false; return; }
  var dt = (now - lastTick)/1000; lastTick = now;
  var n = s.times.length;
  var dur = Math.max(1e-6, s.times[n-1] - s.times[0]);
  var frac = (n > 1 ? frameIdx/(n-1) : 0) + dt*(parseFloat(document.getElementById('speedSel').value))*(0.25/dur);
  if (frac >= 1.0) frac = 1.0;
  frameIdx = Math.round(frac*(n-1));
  document.getElementById('timeSlider').value = Math.round(frac*1000);
  renderAll();
  if (frac >= 1.0) { playing=false; document.getElementById('btnPlay').textContent='Play'; }
  else requestAnimationFrame(tick);
}

function computeScale(cv, P, rads, zoom) {
  var base = 3900 * zoom;
  var c = centroid(P);
  var maxR = 1e-6;
  for (var i=0;i<P.length;i++){
    var p = [P[i][0]-c[0], P[i][1]-c[1], P[i][2]-c[2]];
    var q = rotPt(p);
    var xy = Math.sqrt(q[0]*q[0]+q[1]*q[1]) + rads[i];
    if (xy > maxR) maxR = xy;
  }
  var half = 0.44 * Math.min(cv.width, cv.height-40);
  var fit = half / maxR;
  return {s: Math.min(base, fit), autofit: (fit < base*0.999), base: base};
}

function renderAll() {
  var s = curS();
  if (!s) {
    document.getElementById('tableWrap').innerHTML = '<p class="note">No completed paired scenarios available.</p>';
    return;
  }
  var n = s.times.length;
  frameIdx = Math.max(0, Math.min(n-1, frameIdx));
  var idx = frameIdx;
  var aligned = document.getElementById('chkAligned').checked;
  var pOn0 = aligned ? s.pos_on_al[idx] : s.pos_on[idx];
  var pOff0 = aligned ? s.pos_off_al[idx] : s.pos_off[idx];
  var mode = document.getElementById('posModeSel').value;
  var M = parseFloat(document.getElementById('magSel').value);
  var rmag = parseFloat(document.getElementById('radMagSel').value);
  var zoom = parseFloat(document.getElementById('zoomSel').value);
  var effM = (mode === 'true') ? 1.0 : M;
  var pOnDraw = [], rOnDraw = [], rOffTrue = [];
  for (var i=0;i<4;i++) {
    pOnDraw.push([
      pOff0[i][0] + effM*(pOn0[i][0]-pOff0[i][0]),
      pOff0[i][1] + effM*(pOn0[i][1]-pOff0[i][1]),
      pOff0[i][2] + effM*(pOn0[i][2]-pOff0[i][2])
    ]);
    rOnDraw.push(DATA.h + rmag*(s.r_on[idx][i]-DATA.h));
    rOffTrue.push(s.r_off[idx][i]);
  }
  var bannerOn = (mode === 'true' ? 'TRUE POSITION SCALE (M_pos=1x)' : 'MAGNIFIED POSITION DIFF: M_pos=' + effM + 'x') +
                 (rmag !== 1 ? ' | RADIUS MAG M_r=' + rmag + 'x' : ' | True radii (M_r=1x)') + (aligned ? ' | Kabsch aligned' : ' | Lab frame');
  var cvOn = document.getElementById('cvOn');
  var csOn = computeScale(cvOn, pOnDraw, rOnDraw, zoom);
  var mcolors = s.matColors || ['#2b78c5','#2b78c5','#e8862b','#e8862b'];
  drawTet(cvOn, pOnDraw, rOnDraw, {scale: csOn.s, matColors: mcolors, banner: bannerOn,
      banner2: (csOn.autofit ? 'Camera auto-fit applied to keep spheres in frame. ' : '') + 'p_draw = p_off + M_pos*(p_on - p_off); r_draw = h + M_r*(r-h)',
      edgeColor: '#2c3e50', dash: (mode==='mag') ? [6,3] : null});
  if (document.getElementById('chkGhost').checked) {
    drawTet(cvOn, pOff0, rOffTrue, {overlay: true, edgesOnly: true, scale: csOn.s,
      edgeColor: '#6c7a89', dash: [4,4], lineW: 1.4, drawScaleBar: false});
  }
  drawTet(document.getElementById('cvOff'), pOff0, rOffTrue, {scale: computeScale(document.getElementById('cvOff'), pOff0, rOffTrue, zoom).s,
      matColors: mcolors, banner: 'OFF CONTROL TRUE SCALE: M_pos=1x, M_r=1x' + (aligned ? ' (centered Kabsch frame)' : ''),
      bannerColor: '#2d5f2d', banner2: 'Same physical time, u_off = 0, drawn at exact solver positions and radii'});

  var warn = document.getElementById('magWarning');
  if (mode === 'true' && rmag === 1) {
    warn.textContent = 'Current left view: TRUE SCALE (M_pos = 1x, M_r = 1x, camera zoom ' + zoom + 'x only). Net changes of micrometers are tiny next to a 50 mm edge; read exact values in the tables and plots below. Right view is always true scale.';
    warn.style.background = '#eef7ee';
  } else {
    warn.textContent = 'MAGNIFICATION ACTIVE ON LEFT CANVAS ONLY: ' + (mode==='true' ? 'positions M_pos = 1x' : 'position difference (p_on - p_off) multiplied by M_pos = ' + effM + 'x') +
      '; ' + (rmag===1 ? 'true radii M_r = 1x' : 'radius change M_r = ' + rmag + 'x via r_draw = h + M_r*(r-h)') +
      '. Right canvas and all tables/plots remain at true solver values. Magnified views show relative direction, not physical proportions.';
    warn.style.background = '#fff6e5';
  }
  document.getElementById('drvLabel').textContent = s.label;
  var t = s.times[idx];
  document.getElementById('timeTxt').textContent = 't = ' + (t*1000).toFixed(5) + ' ms (' + t.toExponential(5) + ' s), u_on = ' + s.u_on[idx].toFixed(5) + ' (frame ' + (idx+1) + '/' + n + ')';
  document.getElementById('credLine').textContent = s.source_note + (s.cred_note ? ' | Section 10: ' + s.cred_note : '');

  var eOn = edgesOf(s.pos_on[idx]), eOff = edgesOf(s.pos_off[idx]);
  var e0 = edgesOf(s.pos_on[0]);
  var meOn = meanEdge(s.pos_on[idx]), meOff = meanEdge(s.pos_off[idx]);
  var drUm = [0,1,2,3].map(function(i){ return (s.r_on[idx][i]-s.r_off[idx][i])*1e6; });
  var dxUm = [0,1,2,3].map(function(i){ return dist(s.pos_on[idx][i], s.pos_off[idx][i])*1e6; });
  var qOn = [0,1,2,3]; // computed per edge below
  var htm = '<div class="small-title">A. Per-particle exact quantities at current frame (never magnified)</div><table class="metrics">' +
    '<tr><th>Quantity</th><th>p0 (' + s.matNames[0] + ')</th><th>p1 (' + s.matNames[1] + ')</th><th>p2 (' + s.matNames[2] + ')</th><th>p3 (' + s.matNames[3] + ')</th></tr>';
  htm += '<tr><td class="k">z_i (on)</td>' + [0,1,2,3].map(function(i){ return '<td>'+s.z_on[idx][i].toExponential(4)+'</td>'; }).join('') + '</tr>';
  htm += '<tr><td class="k">r_i - h on (um)</td>' + [0,1,2,3].map(function(i){ return '<td>'+((s.r_on[idx][i]-DATA.h)*1e6).toFixed(4)+'</td>'; }).join('') + '</tr>';
  htm += '<tr><td class="k">net dr_i (on-off, um)</td>' + drUm.map(function(v){ return '<td>'+v.toFixed(5)+'</td>'; }).join('') + '</tr>';
  htm += '<tr><td class="k">|x_on - x_off| (um)</td>' + dxUm.map(function(v){ return '<td>'+v.toFixed(5)+'</td>'; }).join('') + '</tr></table>';
  htm += '<div class="small-title">B. Edge lengths and contact ratios q_ij (on run; q_ij = d_ij / (r_i+r_j), rest q = 1, core_d/h sum = 0.7)</div><table class="metrics">' +
    '<tr><th>Edge</th><th>e01</th><th>e02</th><th>e03</th><th>e12</th><th>e13</th><th>e23</th></tr>';
  htm += '<tr><td class="k">d_ij on (mm)</td>' + eOn.map(function(v){ return '<td>'+(v*1000).toFixed(7)+'</td>'; }).join('') + '</tr>';
  htm += '<tr><td class="k">change from t0 (um)</td>' + eOn.map(function(v,k){ return '<td>'+((v-e0[k])*1e6).toFixed(4)+'</td>'; }).join('') + '</tr>';
  htm += '<tr><td class="k">net on-off (um)</td>' + eOn.map(function(v,k){ return '<td>'+((v-eOff[k])*1e6).toFixed(5)+'</td>'; }).join('') + '</tr>';
  htm += '<tr><td class="k">q_ij on</td>' + eOn.map(function(v,k){ var pr=PAIRS[k]; return '<td>'+(v/(s.r_on[idx][pr[0]]+s.r_on[idx][pr[1]])).toFixed(8)+'</td>'; }).join('') + '</tr></table>';
  htm += '<table class="metrics"><tr><td class="k">Summary (true values)</td>' +
    '<td>mean edge on = ' + (meOn*1000).toFixed(7) + ' mm</td>' +
    '<td>mean edge off = ' + (meOff*1000).toFixed(7) + ' mm</td>' +
    '<td>net mean edge = ' + ((meOn-meOff)*1e6).toFixed(5) + ' um</td></tr>' +
    '<tr><td class="k">Shape / work</td><td>shape_dev = ' + s.curves.shape_dev_um[idx].toFixed(5) + ' um</td>' +
    '<td>net shape = ' + s.curves.net_shape_dev_um[idx].toFixed(5) + ' um</td>' +
    '<td>W_drive on = ' + s.curves.W_drive[idx].toExponential(4) + ' J; D_resp on = ' + s.curves.D_resp[idx].toExponential(4) + ' J</td></tr></table>';
  document.getElementById('tableWrap').innerHTML = htm;

  drawLineChart('chRadVsPos', [
    {label: 'mean(r_i-h) on (um)', xs: s.times, ys: s.curves.mean_r_delta_um, color: '#7b3fb2'},
    {label: 'mean edge change from t0 on (um)', xs: s.times, ys: s.curves.mean_edge_delta_um, color: '#148f8b'}
  ], s.times[0], s.times[n-1], 'on-run change (um)', 'time (s)', t, false);
  drawLineChart('chRadVsPosNet', [
    {label: 'net mean radius change (um)', xs: s.times, ys: s.curves.net_mean_r_delta_um, color: '#d62728'},
    {label: 'net mean edge (um)', xs: s.times, ys: s.curves.net_mean_edge_um, color: '#1f5fa8'},
    {label: 'net mean |x_on-x_off| (um)', xs: s.times, ys: s.curves.net_center_disp_um, color: '#e8862b', dash: '6,4'}
  ], s.times[0], s.times[n-1], 'net value (um)', 'time (s)', t, false);
  drawSameVsMixed(t);
  drawLineChart('chShape', [
    {label: 'shape_dev_um on vs own t0 (scale-free)', xs: s.times, ys: s.curves.shape_dev_um, color: '#148f8b'},
    {label: 'net Kabsch shape diff on vs off (um)', xs: s.times, ys: s.curves.net_shape_dev_um, color: '#d62728'}
  ], s.times[0], s.times[n-1], 'um at initial edge scale', 'time (s)', t, false);
  drawNetChart();
  drawRecChart();
}

function drawLineChart(id, series, xmin, xmax, ylab, xlab, cursorT, logy, xticks) {
  var cv = document.getElementById(id);
  if (!cv) return;
  var ctx = cv.getContext('2d');
  ctx.clearRect(0,0,cv.width,cv.height);
  var L=72, R=cv.width-25, T=44, B=cv.height-48;
  var ymin=Infinity, ymax=-Infinity;
  series.forEach(function(s){
    if (!s.ys) return;
    s.ys.forEach(function(v){
      if (v===null || !isFinite(v)) return;
      if (logy && !(v > 0)) return;
      var vv = logy ? Math.log10(v) : v;
      if (vv<ymin) ymin=vv; if (vv>ymax) ymax=vv;
    });
  });
  if (!isFinite(ymin) || !isFinite(ymax)) { ymin=0; ymax=1; }
  if (logy) {
    ymin = Math.floor(ymin); ymax = Math.ceil(ymax);
    if (Math.log10(0.01) > ymin && Math.log10(0.01) < ymax) {}
    else if (Math.log10(0.01) >= ymax) ymax = Math.ceil(Math.log10(0.01)) + 1;
    if (ymax-ymin < 2) ymax=ymin+2;
  }
  if (ymax - ymin < 1e-30) { ymin -= 1; ymax += 1; }
  var pad = 0.08*(ymax-ymin); ymin -= pad; ymax += pad;
  function X(x){ return L + (x-xmin)/Math.max(1e-30, (xmax-xmin))*(R-L); }
  function Y(y){ var v = logy ? Math.log10(Math.max(y,1e-30)) : y; return B - (v-ymin)/(ymax-ymin)*(B-T); }
  ctx.strokeStyle = '#6a7785'; ctx.lineWidth=1;
  ctx.beginPath(); ctx.moveTo(L,T); ctx.lineTo(L,B); ctx.lineTo(R,B); ctx.stroke();
  ctx.fillStyle='#333'; ctx.font='11px sans-serif';
  for (var g=0; g<=5; g++) {
    var yv = ymin + (ymax-ymin)*g/5;
    var ypx = B - (B-T)*g/5;
    ctx.strokeStyle='#edf0f4'; ctx.beginPath(); ctx.moveTo(L,ypx); ctx.lineTo(R,ypx); ctx.stroke();
    var lab = logy ? ('1e'+Math.round(yv)) : (Math.abs(yv)>=100?yv.toFixed(0):(Math.abs(yv)>=0.01?yv.toPrecision(3):yv.toExponential(1)));
    ctx.fillText(lab, 4, ypx+4);
  }
  if (xticks) {
    xticks.forEach(function(tk){
      var xpx = X(tk.x);
      ctx.fillText(tk.label, xpx-24, B+17);
    });
  } else {
    for (var g2=0; g2<=5; g2++) {
      var xv = xmin + (xmax-xmin)*g2/5, xpx = X(xv);
      ctx.fillText(xv.toExponential(1), xpx-22, B+17);
    }
  }
  ctx.fillStyle='#333'; ctx.fillText(ylab, L, 14); ctx.fillText(xlab, R-110, B+36);
  if (!logy && ymin<0 && ymax>0) { ctx.strokeStyle='#b8c2cc'; ctx.beginPath(); ctx.moveTo(L,Y(0)); ctx.lineTo(R,Y(0)); ctx.stroke(); }
  if (logy && Math.log10(0.01) > ymin && Math.log10(0.01) < ymax) {
    var yt = Y(0.01);
    ctx.save(); ctx.setLineDash([6,4]); ctx.strokeStyle='#d62728'; ctx.lineWidth=1.8;
    ctx.beginPath(); ctx.moveTo(L,yt); ctx.lineTo(R,yt); ctx.stroke(); ctx.restore();
    ctx.fillStyle='#d62728'; ctx.fillText('legacy tol w = 0.01 (1e-2)', R-190, yt-6);
  }
  var stepL = Math.min(300, Math.max(150, (R-L-20)/Math.max(1, series.length)));
  series.forEach(function(s, si){
    if (!s.ys) return;
    ctx.save();
    if (s.dash) ctx.setLineDash(typeof s.dash === 'string' ? s.dash.split(',').map(Number) : [6,4]);
    ctx.strokeStyle = s.color || '#1f77b4'; ctx.lineWidth = 2;
    ctx.beginPath();
    var started=false;
    for (var i=0;i<s.xs.length;i++){
      var v=s.ys[i]; if (v===null || !isFinite(v)) continue;
      var px=X(s.xs[i]), py=Y(v);
      if (!started){ ctx.moveTo(px,py); started=true; } else ctx.lineTo(px,py);
    }
    ctx.stroke(); ctx.restore();
    var lx = L+10+(si%2)*stepL, ly = T-26 + Math.floor(si/2)*14;
    if (series.length <= 2) { lx = L+10+si*stepL; ly = T-22; }
    ctx.fillStyle = s.color || '#1f77b4'; ctx.fillRect(lx, ly, 14, 4);
    ctx.fillText(s.label, lx+18, ly+5);
  });
  if (cursorT !== null && cursorT !== undefined && cursorT>=xmin && cursorT<=xmax) {
    ctx.strokeStyle='#444'; ctx.setLineDash([3,3]);
    ctx.beginPath(); ctx.moveTo(X(cursorT),T); ctx.lineTo(X(cursorT),B); ctx.stroke();
    ctx.setLineDash([]);
  }
}

function drawSameVsMixed(cursorT) {
  var d = DATA.same_vs_mixed;
  if (!d || !d.series || !d.series.length) { drawLineChart('chSameVsMixed', [], 0, 1, 'um', 'time (s)', cursorT, false); return; }
  drawLineChart('chSameVsMixed', d.series, d.series[0].xs[0], d.series[0].xs[d.series[0].xs.length-1], 'mean edge change (um)', 'time (s)', cursorT, false);
  document.getElementById('smNote').textContent = d.note || '';
}

function drawNetChart() {
  var s = curS(); if (!s) return;
  var k = document.getElementById('netMetricSel').value;
  var lblMap = {net_mean_edge_um:'net mean edge (um)', net_center_disp_um:'mean net |x_on-x_off| (um)',
    net_mean_r_delta_um:'net mean radius change (um)', net_e01_e23_um:'net (e01-e23) (um)',
    net_V_um3:'net signed V (um^3)', net_V_abs_um3:'net |V| volume (um^3)', net_H_um:'net signed H (um)'};
  var lbl = lblMap[k] || k;
  var n = s.times.length;
  drawLineChart('chNet', [{label: lbl, xs: s.times, ys: s.curves[k], color: '#1f5fa8'}], s.times[0], s.times[n-1], lbl, 'time (s)', s.times[frameIdx], false);
}

function drawRecChart() {
  var r = DATA.recovery;
  var note = document.getElementById('recNote');
  if (!r || !r.series || !r.series.length) {
    note.textContent = r && r.note ? r.note : 'Recovery after switch-off not observed in completed runs (UNOBSERVED, never synthesized).';
    drawLineChart('chRec', [], 0, 1, 'unobserved', 'time (s)', null, false);
    return;
  }
  note.textContent = r.note + ' Vertical grey dashed line marks t = 0.20 s (u has ramped to 0.0 and stays 0 thereafter).';
  drawLineChart('chRec', r.series, r.tmin, r.tmax, 'value (see legend units)', 'time (s)', null, false);
  if (r.t_off >= r.tmin && r.t_off <= r.tmax) {
    var cv = document.getElementById('chRec');
    var ctx = cv.getContext('2d');
    var L=72, R=cv.width-25;
    var xp = L + (r.t_off - r.tmin)/(r.tmax-r.tmin)*(R-L);
    ctx.strokeStyle='#888'; ctx.setLineDash([4,4]); ctx.beginPath(); ctx.moveTo(xp,44); ctx.lineTo(xp,cv.height-48); ctx.stroke(); ctx.setLineDash([]);
  }
}

function drawInitEqAndNat() {
  var Xc = DATA.initial_compressed_x, Xe = DATA.equilibrium_x;
  var cv = document.getElementById('cvInitEq'), ctx = cv.getContext('2d');
  ctx.clearRect(0,0,cv.width,cv.height);
  drawMiniTet(ctx, Xc, DATA.h, 200, 188, 2850, 'Initial compressed TET (edge 0.048 m, q=0.96)', true);
  drawMiniTet(ctx, Xe, DATA.h, 585, 188, 2850, 'Equilibrium X0 (edge 0.050 m, q=1)', false);
  renderNat();
  function drawMiniTet(c2, P, r, cx, cy, sc, title, isComp) {
    var cen = centroid(P);
    var q = P.map(function(p){ return proj([p[0]-cen[0],p[1]-cen[1],p[2]-cen[2]], cx, cy, sc); });
    for (var k=0;k<6;k++){
      var i=PAIRS[k][0], j=PAIRS[k][1];
      var dd = dist(P[i],P[j]);
      c2.strokeStyle = dd < 2*r ? '#d62728' : '#2d8a3c';
      c2.lineWidth = 2.2;
      c2.beginPath(); c2.moveTo(q[i][0],q[i][1]); c2.lineTo(q[j][0],q[j][1]); c2.stroke();
    }
    for (var i2=0;i2<4;i2++){
      c2.globalAlpha=0.35; c2.fillStyle='#2b78c5';
      c2.beginPath(); c2.arc(q[i2][0],q[i2][1],r*sc,0,2*Math.PI); c2.fill();
      c2.globalAlpha=1; c2.strokeStyle='#2b78c5'; c2.stroke();
    }
    c2.fillStyle='#16283f'; c2.font='bold 12px sans-serif'; c2.fillText(title, cx-168, 24);
    c2.font='11px sans-serif';
    c2.fillStyle = isComp ? '#b3261e' : '#2d5f2d';
    if (isComp) {
      c2.fillText('All 6 edges = 48.000 mm vs r_i+r_j = 50.000 mm', cx-168, 332);
      c2.fillText('Elastic overlap only (core_d = 35 mm < 48 mm)', cx-168, 348);
    } else {
      c2.fillText('All 6 edges = 50.000 mm = r_i+r_j (touching)', cx-168, 332);
      c2.fillText('Exact rest equilibrium (off drift = 0 bit-exact)', cx-168, 348);
    }
  }
}

function renderNat() {
  var nr = DATA.natural_relax;
  if (!nr || !nr.pos || !nr.pos.length) return;
  var sl = document.getElementById('natSlider');
  var idx = Math.round(parseFloat(sl.value)/1000*(nr.pos.length-1));
  idx = Math.max(0, Math.min(nr.pos.length-1, idx));
  var P = nr.pos[idx];
  drawTet(document.getElementById('cvNat'), P, nr.rads[idx], {scale: 2850, matColors:['#2b78c5','#2b78c5','#2b78c5','#2b78c5'],
      banner: 'TRUE SCALE (M_pos=1x, M_r=1x): natural un-driven decompression u = 0', bannerColor: '#2d5f2d'});
  document.getElementById('natTimeTxt').textContent = 't = ' + (nr.times[idx]*1000).toFixed(4) + ' ms';
  document.getElementById('natMeanTxt').textContent = 'mean edge = ' + (nr.mean_edge[idx]*1000).toFixed(5) + ' mm (change from t=0: ' + ((nr.mean_edge[idx]-nr.mean_edge[0])*1e6).toFixed(1) + ' um)';
}

function drawSpinChart() {
  var sc = DATA.spin_convergence;
  var ser = [];
  ['Q2','Q5'].forEach(function(c){
    if (sc[c]) {
      ser.push({label: c+' plain RMS', xs: sc[c].pair_x, ys: sc[c].early_plain, color: c==='Q2'?'#1f77b4':'#d62728'});
      ser.push({label: c+' TW RMS', xs: sc[c].pair_x, ys: sc[c].early_tw, color: c==='Q2'?'#6ab0de':'#f08c8c', dash: [5,4]});
    }
  });
  if (ser.length) {
    drawLineChart('chSpin', ser, 0.5, 3.5, 'RMS spin w difference (1/s)', 'adjacent grid pair', null, true, [{x:1,label:'G4-G5'},{x:2,label:'G5-G6'},{x:3,label:'G6-G7'}]);
  }
}

function renderCredAndCoverage() {
  var rows = DATA.credibility_rows || [];
  var cols = ['attempt','group','comp','signal','metric','window','stat','net_g1','net_g2','net_g3','U_num','verdict'];
  var ht = '<table class="cred"><tr>' + cols.map(function(c){return '<th>'+c+'</th>';}).join('') + '</tr>';
  rows.forEach(function(r){
    ht += '<tr>' + cols.map(function(c){
      var v = r[c];
      if (v === '' || v === undefined || v === null) return '<td></td>';
      if (typeof v === 'number') return '<td>'+(Math.abs(v) > 0 && (Math.abs(v) < 1e-4 || Math.abs(v) >= 1e4) ? v.toExponential(4) : v.toPrecision(6))+'</td>';
      return '<td>'+String(v)+'</td>';
    }).join('') + '</tr>';
  });
  if (!rows.length) ht += '<tr><td colspan="12">Credibility tables not available at build time.</td></tr>';
  ht += '</table>';
  document.getElementById('credTableWrap').innerHTML = ht;
  document.getElementById('coverageWrap').innerHTML = (DATA.coverage_notes || []).map(function(x){ return '<p class="note">'+x+'</p>'; }).join('');
}

bindRotate(document.getElementById('cvOn'));
bindRotate(document.getElementById('cvOff'));
bindRotate(document.getElementById('cvInitEq'));
initReplayControls();
drawInitEqAndNat();
renderAll();
drawSpinChart();
renderCredAndCoverage();
</script>
</body>
</html>
"""
