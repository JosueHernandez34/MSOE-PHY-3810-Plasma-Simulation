// view3d.js -- the 3D view: the box is drawn by marching rays through a 3D texture of
// the chosen field (WebGL2). Two looks: 'volume' (glowing fog, brighter where the value
// is higher) and 'surface' (the shell where the field crosses one level, see-through).
// Coordinates: the box is the unit cube; x right, y up (the source enters through y = 0), z toward the viewer.
'use strict';
function createView3D(canvas) {
  const gl = canvas.getContext('webgl2', {antialias: true, alpha: false, premultipliedAlpha: false});
  if (!gl) return null;
  const VS = `#version 300 es
in vec2 a; void main(){ gl_Position = vec4(a, 0., 1.); }`;
  const FS = `#version 300 es
precision highp float; precision highp sampler3D;
uniform sampler3D uVol; uniform sampler2D uLut;
uniform vec3 uEye, uF, uR, uU; uniform vec2 uRes; uniform float uTan, uOpacity, uLevel, uTexel;
uniform int uMode, uDiv;
out vec4 o;
float val(vec3 p){ return texture(uVol, p).r; }
void main(){
  vec2 ndc = (gl_FragCoord.xy / uRes) * 2. - 1.;
  vec3 rd = normalize(uF + uR * ndc.x * uTan * uRes.x / uRes.y + uU * ndc.y * uTan);
  vec3 inv = 1. / rd, t0 = (vec3(0.) - uEye) * inv, t1 = (vec3(1.) - uEye) * inv, lo = min(t0, t1), hi = max(t0, t1);
  float tn = max(max(max(lo.x, lo.y), lo.z), 0.), tf = min(min(hi.x, hi.y), hi.z);
  vec4 acc = vec4(0.);
  if (tf > tn) {
    const int N = 110;
    float dt = (tf - tn) / float(N);
    float jit = fract(sin(dot(gl_FragCoord.xy, vec2(12.9898, 78.233))) * 43758.5453);
    vec3 p = uEye + rd * (tn + dt * jit);
    float prev = val(p);
    for (int i = 0; i < N; i++) {
      if (uMode == 0) {
        float v = val(p), w = uDiv == 1 ? abs(v - .5) * 2. : v;
        float a = 1. - exp(-uOpacity * 16. * w * w * w * dt);
        acc.rgb += (1. - acc.a) * a * texture(uLut, vec2(v, .5)).rgb; acc.a += (1. - acc.a) * a;
      } else {
        vec3 q = p + rd * dt; float v = val(q);
        if ((prev - uLevel) * (v - uLevel) < 0.) {
          vec3 s = p + rd * dt * (uLevel - prev) / (v - prev); float h = uTexel;
          vec3 g = vec3(val(s + vec3(h,0,0)) - val(s - vec3(h,0,0)), val(s + vec3(0,h,0)) - val(s - vec3(0,h,0)), val(s + vec3(0,0,h)) - val(s - vec3(0,0,h)));
          float lit = .25 + .75 * abs(dot(normalize(g + 1e-6), rd));
          float rim = pow(1. - abs(dot(normalize(g + 1e-6), rd)), 3.);
          vec3 c = texture(uLut, vec2(uLevel, .5)).rgb * lit + vec3(.6) * rim;
          float a = .5;
          acc.rgb += (1. - acc.a) * a * c; acc.a += (1. - acc.a) * a;
        }
        prev = v;
      }
      if (acc.a > .985) break;
      p += rd * dt;
    }
  }
  vec3 bg = vec3(0.043, 0.047, 0.055);
  o = vec4(acc.rgb + (1. - acc.a) * bg, 1.);
}`;
  const LVS = `#version 300 es
in vec3 a; uniform mat4 uM; void main(){ gl_Position = uM * vec4(a, 1.); }`;
  const LFS = `#version 300 es
precision mediump float; uniform vec4 uC; out vec4 o; void main(){ o = uC; }`;
  function program(vs, fs) {
    const p = gl.createProgram();
    for (const [type, src] of [[gl.VERTEX_SHADER, vs], [gl.FRAGMENT_SHADER, fs]]) {
      const s = gl.createShader(type); gl.shaderSource(s, src); gl.compileShader(s);
      if (!gl.getShaderParameter(s, gl.COMPILE_STATUS)) throw new Error(gl.getShaderInfoLog(s));
      gl.attachShader(p, s);
    }
    gl.linkProgram(p);
    if (!gl.getProgramParameter(p, gl.LINK_STATUS)) throw new Error(gl.getProgramInfoLog(p));
    return p;
  }
  let vol, lines;
  try { vol = program(VS, FS); lines = program(LVS, LFS); } catch (e) { console.error(e); return null; }
  const U = (p, n) => gl.getUniformLocation(p, n);
  const quad = gl.createBuffer(); gl.bindBuffer(gl.ARRAY_BUFFER, quad); gl.bufferData(gl.ARRAY_BUFFER, new Float32Array([-1, -1, 3, -1, -1, 3]), gl.STATIC_DRAW);
  const lineBuf = gl.createBuffer();
  const tex = gl.createTexture(), lutTex = gl.createTexture();
  gl.pixelStorei(gl.UNPACK_ALIGNMENT, 1);
  gl.bindTexture(gl.TEXTURE_3D, tex);
  for (const [k, v] of [[gl.TEXTURE_MIN_FILTER, gl.LINEAR], [gl.TEXTURE_MAG_FILTER, gl.LINEAR], [gl.TEXTURE_WRAP_S, gl.CLAMP_TO_EDGE], [gl.TEXTURE_WRAP_T, gl.CLAMP_TO_EDGE], [gl.TEXTURE_WRAP_R, gl.CLAMP_TO_EDGE]]) gl.texParameteri(gl.TEXTURE_3D, k, v);
  gl.bindTexture(gl.TEXTURE_2D, lutTex);
  for (const [k, v] of [[gl.TEXTURE_MIN_FILTER, gl.LINEAR], [gl.TEXTURE_MAG_FILTER, gl.LINEAR], [gl.TEXTURE_WRAP_S, gl.CLAMP_TO_EDGE], [gl.TEXTURE_WRAP_T, gl.CLAMP_TO_EDGE]]) gl.texParameteri(gl.TEXTURE_2D, k, v);

  const cam = {yaw: 0.65, pitch: 0.36, dist: 3.25, fov: 32 * Math.PI / 180};
  const S = {mode: 0, div: 0, opacity: 0.6, level: 0.5, n: 1, has: false, groups: []};
  let onChange = () => {};
  const sub = (a, b) => [a[0] - b[0], a[1] - b[1], a[2] - b[2]], cross = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
  const norm = a => { const l = Math.hypot(a[0], a[1], a[2]) || 1; return [a[0] / l, a[1] / l, a[2] / l]; };
  const dot = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
  function basis() {
    const c = [.5, .36, .5], cp = Math.cos(cam.pitch);     // aim a little low: the membrane and source sit under the box
    const eye = [c[0] + cam.dist * cp * Math.sin(cam.yaw), c[1] + cam.dist * Math.sin(cam.pitch), c[2] + cam.dist * cp * Math.cos(cam.yaw)];
    const f = norm(sub(c, eye)), r = norm(cross(f, [0, 1, 0])), u = cross(r, f);
    return {eye, f, r, u, tan: Math.tan(cam.fov / 2)};
  }
  const size = () => [canvas.clientWidth || 1, canvas.clientHeight || 1];
  // CSS-pixel position of a point of the box (unit-cube coordinates), or null when behind the eye.
  function project(p) {
    const b = basis(), d = sub(p, b.eye), z = dot(d, b.f); if (z <= 0.01) return null;
    const [w, h] = size();
    return [w / 2 + dot(d, b.r) / (z * b.tan) * h / 2, h / 2 - dot(d, b.u) / (z * b.tan) * h / 2];
  }
  function ray(x, y) {
    const b = basis(), [w, h] = size(), nx = (x / w * 2 - 1) * w / h, ny = 1 - y / h * 2;
    return {ro: b.eye, rd: norm([b.f[0] + b.r[0] * nx * b.tan + b.u[0] * ny * b.tan, b.f[1] + b.r[1] * nx * b.tan + b.u[1] * ny * b.tan, b.f[2] + b.r[2] * nx * b.tan + b.u[2] * ny * b.tan])};
  }
  function mvp() {            // perspective * lookAt, column-major
    const b = basis(), [w, h] = size(), fl = 1 / b.tan, near = 0.05, far = 30, e = b.eye;
    const V = [b.r[0], b.u[0], -b.f[0], 0, b.r[1], b.u[1], -b.f[1], 0, b.r[2], b.u[2], -b.f[2], 0, -dot(b.r, e), -dot(b.u, e), dot(b.f, e), 1];
    const P = [fl * h / w, 0, 0, 0, 0, fl, 0, 0, 0, 0, (far + near) / (near - far), -1, 0, 0, 2 * far * near / (near - far), 0];
    const M = new Float32Array(16);
    for (let c = 0; c < 4; c++) for (let r = 0; r < 4; r++) { let s = 0; for (let k = 0; k < 4; k++) s += P[k * 4 + r] * V[c * 4 + k]; M[c * 4 + r] = s; }
    return M;
  }
  function render() {
    const dpr = Math.min(window.devicePixelRatio || 1, 1.5), [w, h] = size();
    const W = Math.max(2, Math.round(w * dpr)), H = Math.max(2, Math.round(h * dpr));
    if (canvas.width !== W || canvas.height !== H) { canvas.width = W; canvas.height = H; }
    gl.viewport(0, 0, W, H); gl.disable(gl.DEPTH_TEST); gl.disable(gl.BLEND);
    const b = basis();
    gl.useProgram(vol);
    gl.bindBuffer(gl.ARRAY_BUFFER, quad); const a = gl.getAttribLocation(vol, 'a'); gl.enableVertexAttribArray(a); gl.vertexAttribPointer(a, 2, gl.FLOAT, false, 0, 0);
    gl.activeTexture(gl.TEXTURE0); gl.bindTexture(gl.TEXTURE_3D, tex); gl.uniform1i(U(vol, 'uVol'), 0);
    gl.activeTexture(gl.TEXTURE1); gl.bindTexture(gl.TEXTURE_2D, lutTex); gl.uniform1i(U(vol, 'uLut'), 1);
    gl.uniform3fv(U(vol, 'uEye'), b.eye); gl.uniform3fv(U(vol, 'uF'), b.f); gl.uniform3fv(U(vol, 'uR'), b.r); gl.uniform3fv(U(vol, 'uU'), b.u);
    gl.uniform2f(U(vol, 'uRes'), W, H); gl.uniform1f(U(vol, 'uTan'), b.tan);
    gl.uniform1f(U(vol, 'uOpacity'), S.has ? S.opacity : 0); gl.uniform1f(U(vol, 'uLevel'), S.level); gl.uniform1f(U(vol, 'uTexel'), 1 / S.n);
    gl.uniform1i(U(vol, 'uMode'), S.has ? S.mode : 0); gl.uniform1i(U(vol, 'uDiv'), S.div);
    gl.drawArrays(gl.TRIANGLES, 0, 3);
    gl.useProgram(lines); gl.enable(gl.BLEND); gl.blendFunc(gl.SRC_ALPHA, gl.ONE_MINUS_SRC_ALPHA);
    gl.uniformMatrix4fv(U(lines, 'uM'), false, mvp());
    gl.bindBuffer(gl.ARRAY_BUFFER, lineBuf); const la = gl.getAttribLocation(lines, 'a'); gl.enableVertexAttribArray(la); gl.vertexAttribPointer(la, 3, gl.FLOAT, false, 0, 0);
    for (const g of S.groups) { gl.bufferData(gl.ARRAY_BUFFER, new Float32Array(g.pts), gl.DYNAMIC_DRAW); gl.uniform4fv(U(lines, 'uC'), g.color); gl.drawArrays(gl.LINES, 0, g.pts.length / 3); }
  }
  let queued = false;
  const request = () => { if (!queued) { queued = true; requestAnimationFrame(() => { queued = false; render(); onChange(); }); } };

  // orbit with the pointer, pinch or ctrl+wheel to zoom, arrow keys when focused
  const ptrs = new Map(); let pinch = 0, moved = 0, onPick = null;
  canvas.addEventListener('pointerdown', e => { canvas.setPointerCapture(e.pointerId); ptrs.set(e.pointerId, [e.clientX, e.clientY]); moved = 0; pinch = 0; });
  canvas.addEventListener('pointermove', e => {
    const p = ptrs.get(e.pointerId); if (!p) return;
    const dx = e.clientX - p[0], dy = e.clientY - p[1]; ptrs.set(e.pointerId, [e.clientX, e.clientY]); moved += Math.abs(dx) + Math.abs(dy);
    if (ptrs.size === 1) { cam.yaw -= dx * 0.008; cam.pitch = Math.max(-1.45, Math.min(1.45, cam.pitch + dy * 0.008)); }
    else { const q = [...ptrs.values()], d = Math.hypot(q[0][0] - q[1][0], q[0][1] - q[1][1]); if (pinch) cam.dist = Math.max(1.2, Math.min(6, cam.dist * pinch / d)); pinch = d; }
    request();
  });
  const up = e => { const had = ptrs.delete(e.pointerId); if (had && moved < 5 && ptrs.size === 0 && onPick && e.type === 'pointerup') { const r = canvas.getBoundingClientRect(); onPick(ray(e.clientX - r.left, e.clientY - r.top)); } pinch = 0; };
  canvas.addEventListener('pointerup', up); canvas.addEventListener('pointercancel', up);
  canvas.addEventListener('wheel', e => { if (!(e.ctrlKey || e.metaKey)) return; e.preventDefault(); cam.dist = Math.max(1.2, Math.min(6, cam.dist * Math.exp(e.deltaY * 0.004))); request(); }, {passive: false});
  canvas.addEventListener('keydown', e => {
    const k = e.key; let hit = true;
    if (k === 'ArrowLeft') cam.yaw -= 0.1; else if (k === 'ArrowRight') cam.yaw += 0.1;
    else if (k === 'ArrowUp') cam.pitch = Math.min(1.45, cam.pitch + 0.1); else if (k === 'ArrowDown') cam.pitch = Math.max(-1.45, cam.pitch - 0.1);
    else if (k === '+' || k === '=') cam.dist = Math.max(1.2, cam.dist / 1.1); else if (k === '-') cam.dist = Math.min(6, cam.dist * 1.1); else hit = false;
    if (hit) { e.preventDefault(); request(); }
  });
  return {
    cam, project, ray, request, render,
    zoom(f) { cam.dist = Math.max(1.2, Math.min(6, cam.dist * f)); request(); },
    setField(u8, n) { gl.bindTexture(gl.TEXTURE_3D, tex); gl.texImage3D(gl.TEXTURE_3D, 0, gl.R8, n, n, n, 0, gl.RED, gl.UNSIGNED_BYTE, u8); S.n = n; S.has = true; },
    setLUT(lut) { gl.bindTexture(gl.TEXTURE_2D, lutTex); gl.texImage2D(gl.TEXTURE_2D, 0, gl.RGBA, 256, 1, 0, gl.RGBA, gl.UNSIGNED_BYTE, lut); },
    setLook(o) { Object.assign(S, o); },
    setLines(groups) { S.groups = groups; },
    onChange(f) { onChange = f; }, onPick(f) { onPick = f; },
    destroy() { const x = gl.getExtension('WEBGL_lose_context'); if (x) x.loseContext(); },
  };
}
