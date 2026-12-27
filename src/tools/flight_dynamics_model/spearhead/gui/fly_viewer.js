// Spearhead Fly view: WebGL 2 airframe viewer driven by FDM truth samples.
//
// The renderer comes from the approved PT1.5 visual prototype (same shading, camera
// projection and colours). Samples are numeric (see fly_view.py): simulation time,
// a viewer-frame attitude quaternion and effective actuator commands. Motion is
// interpolated between received samples with a small bounded delay and never
// extrapolated past the newest sample. Frozen states render once and stop.

const MODEL_CACHE = new Map();
const MAX_MODEL_BYTES = 8 * 1024 * 1024;
const LOAD_TIMEOUT_MS = 20000;
const MAX_PIXELS = 2.6e6;
const GAP_RESET_S = 2.0;
const LIVE = 1;
const PIVOTS = ["AileronL", "AileronR", "RuddervatorL", "RuddervatorR",
  "M1_FR_prop", "M4_RR_prop", "M2_RL_prop", "M3_FL_prop", "Pusher_prop"];
// FDM lift order FR, RR, RL, FL (ArduPilot motors 1, 4, 2, 3).
const LIFT_NODES = ["M1_FR_prop", "M4_RR_prop", "M2_RL_prop", "M3_FL_prop"];
const VIEWS = [
  { id: "orbit", label: "Orbit", caption: "Orbit · world-fixed", yaw: -0.68, pitch: 0.56, follow: false },
  { id: "chase", label: "Chase", caption: "Chase · behind and above · follows heading", yaw: Math.PI, pitch: 0.3, follow: true },
  { id: "top", label: "Top", caption: "Top · nose up · follows heading", yaw: Math.PI, pitch: Math.PI / 2, follow: true },
  { id: "side", label: "Side", caption: "Side · from the right · follows heading", yaw: Math.PI / 2, pitch: 0, follow: true },
  { id: "front", label: "Front", caption: "Front · facing the nose · follows heading", yaw: 0, pitch: 0, follow: true },
  { id: "rear", label: "Rear", caption: "Rear · from behind · follows heading", yaw: Math.PI, pitch: 0, follow: true },
];
const MOTION_TEXT = {
  0: "Static preview · no flight data",
  1: "Live · FDM truth",
  2: "Held · aircraft held for startup",
  3: "Frozen · data stale",
  4: "Recorded · last sample",
};
const WAITING_TEXT = "Live · no new data · holding last sample";
const STORAGE_KEY = "spearhead.fly.3d";
// Approved framing (Spearhead-Fly.html): the aircraft fills the stage at the initial zoom.
const DEFAULT_ZOOM = 1.18;
const clamp = (v, lo, hi) => Math.min(hi, Math.max(lo, v));
const finite = (v) => typeof v === "number" && Number.isFinite(v);

// ---------------------------------------------------------------- model loading

function parseGlb(buffer) {
  if (!(buffer instanceof ArrayBuffer) || buffer.byteLength < 28) throw new Error("model file is empty");
  const view = new DataView(buffer);
  if (view.getUint32(0, true) !== 0x46546c67 || view.getUint32(4, true) !== 2) throw new Error("not a glTF 2 binary");
  if (view.getUint32(8, true) !== buffer.byteLength) throw new Error("model file is truncated");
  const jsonLength = view.getUint32(12, true);
  if (view.getUint32(16, true) !== 0x4e4f534a || 20 + jsonLength + 8 > buffer.byteLength) throw new Error("model JSON chunk is invalid");
  const json = JSON.parse(new TextDecoder().decode(new Uint8Array(buffer, 20, jsonLength)));
  const binStart = 28 + jsonLength;
  const binLength = view.getUint32(20 + jsonLength, true);
  if (view.getUint32(24 + jsonLength, true) !== 0x004e4942 || binStart + binLength > buffer.byteLength) throw new Error("model binary chunk is invalid");
  const vec3 = (v) => Array.isArray(v) && v.length === 3 && v.every(finite);
  const region = (accessorIndex, componentType, type) => {
    const accessor = json.accessors?.[accessorIndex];
    const bufferView = accessor && json.bufferViews?.[accessor.bufferView];
    if (!accessor || !bufferView || accessor.componentType !== componentType || accessor.type !== type) throw new Error("model accessor is invalid");
    const offset = binStart + (bufferView.byteOffset || 0) + (accessor.byteOffset || 0);
    const size = accessor.count * (type === "VEC3" ? 12 : 4);
    if (offset + size > binStart + binLength) throw new Error("model accessor is out of range");
    return { offset, size, count: accessor.count };
  };
  const nodes = (json.nodes || []).map((node) => {
    const mesh = json.meshes?.[node.mesh];
    if (!mesh) throw new Error("model node has no mesh");
    const origin = node.translation || [0, 0, 0];
    const axis = node.extras?.axis || [0, 0, 0];
    if (!vec3(origin) || !vec3(axis)) throw new Error("model node transform is invalid");
    return {
      name: String(node.name || ""), origin, axis,
      radius: finite(node.extras?.radius_m) ? node.extras.radius_m : 0,
      prims: mesh.primitives.map((p) => {
        const material = json.materials?.[p.material]?.pbrMetallicRoughness?.baseColorFactor;
        return {
          position: region(p.attributes.POSITION, 5126, "VEC3"),
          normal: region(p.attributes.NORMAL, 5126, "VEC3"),
          index: region(p.indices, 5125, "SCALAR"),
          color: Array.isArray(material) && material.slice(0, 3).every(finite) ? material.slice(0, 3) : [0.6, 0.65, 0.7],
        };
      }),
    };
  });
  const names = new Set(nodes.map((n) => n.name));
  const missing = PIVOTS.filter((name) => !names.has(name));
  if (missing.length) throw new Error("model is missing pivots");
  return { buffer, nodes };
}

function loadModel(url) {
  if (!MODEL_CACHE.has(url)) {
    const promise = (async () => {
      const controller = new AbortController();
      const timer = setTimeout(() => controller.abort(), LOAD_TIMEOUT_MS);
      try {
        const response = await fetch(url, { signal: controller.signal, credentials: "same-origin" });
        if (!response.ok) throw new Error(`model request failed (${response.status})`);
        const declared = Number(response.headers.get("content-length"));
        if (declared > MAX_MODEL_BYTES) throw new Error("model file is too large");
        const buffer = await response.arrayBuffer();
        if (buffer.byteLength > MAX_MODEL_BYTES) throw new Error("model file is too large");
        return parseGlb(buffer);
      } catch (error) {
        throw new Error(error?.name === "AbortError" ? "model download timed out" : error?.message || "model failed to load");
      } finally {
        clearTimeout(timer);
      }
    })();
    promise.catch(() => MODEL_CACHE.delete(url));
    MODEL_CACHE.set(url, promise);
  }
  return MODEL_CACHE.get(url);
}

// ---------------------------------------------------------------- math

function slerp(a, b, u) {
  let [bw, bx, by, bz] = b;
  let dot = a[0] * bw + a[1] * bx + a[2] * by + a[3] * bz;
  if (dot < 0) { dot = -dot; bw = -bw; bx = -bx; by = -by; bz = -bz; }
  let s0 = 1 - u, s1 = u;
  if (dot < 0.9995) {
    const theta = Math.acos(clamp(dot, -1, 1)), sin = Math.sin(theta);
    s0 = Math.sin((1 - u) * theta) / sin;
    s1 = Math.sin(u * theta) / sin;
  }
  const q = [s0 * a[0] + s1 * bw, s0 * a[1] + s1 * bx, s0 * a[2] + s1 * by, s0 * a[3] + s1 * bz];
  const n = Math.hypot(...q) || 1;
  return q.map((c) => c / n);
}

function quatMatrix([w, x, y, z]) {
  // Column-major 3x3 rotation matrix for uniformMatrix3fv.
  return new Float32Array([
    1 - 2 * (y * y + z * z), 2 * (x * y + w * z), 2 * (x * z - w * y),
    2 * (x * y - w * z), 1 - 2 * (x * x + z * z), 2 * (y * z + w * x),
    2 * (x * z + w * y), 2 * (y * z - w * x), 1 - 2 * (x * x + y * y),
  ]);
}

function headingOf(q, previous) {
  // Nose (viewer -Z) in the world; heading 0 is north (-Z), 90 deg is east (+X).
  const m = quatMatrix(q);
  const nx = -m[6], nz = -m[8];
  return Math.hypot(nx, nz) > 0.17 ? Math.atan2(nx, -nz) : previous;
}

const lerp = (a, b, u) => (finite(a) && finite(b) ? a + (b - a) * u : finite(b) ? b : a);
const IDENTITY = [1, 0, 0, 0];
const LEVEL = quatMatrix(IDENTITY);


// ---------------------------------------------------------------- motion clock

// Surface deflections (rad) drawn for one sample. Ailerons: left +da, right -da. Ruddervators are
// reconstructed from the virtual elevator and rudder with the Aero team's surface mapping
// (information note 0002, AQ-09): left = de + dr, right = de - dr, trailing edge down positive.
// The GLB hinge axes make a positive angle move each trailing edge down. Drawing stops at the
// proposed geometric travel; the strip shows the full reconstructed value.
const SURFACE_TRAVEL_RAD = (30 * Math.PI) / 180;
function surfaceAngles(state) {
  const da = finite(state?.da) ? state.da : 0;
  const known = finite(state?.de) && finite(state?.dr);
  const left = known ? state.de + state.dr : 0, right = known ? state.de - state.dr : 0;
  const limit = (v) => clamp(v, -SURFACE_TRAVEL_RAD, SURFACE_TRAVEL_RAD);
  return {
    AileronL: limit(da), AileronR: limit(-da),
    RuddervatorL: limit(left), RuddervatorR: limit(right),
    ruddervatorsKnown: known,
    limited: Math.abs(da) > SURFACE_TRAVEL_RAD || Math.abs(left) > SURFACE_TRAVEL_RAD || Math.abs(right) > SURFACE_TRAVEL_RAD,
  };
}

// Display clock for received samples. Freshness (wall time since the newest sample) is tracked
// separately from interpolation: a live stream that stops sending settles on its newest sample
// once it is overdue, whatever the interpolation state, and never runs past that sample.
//   phase "empty"   no sample (static preview)
//   phase "frozen"  held, stale, recorded: the newest sample, still
//   phase "waiting" live, but no sample for staleAfterMs(): the newest sample, still
//   phase "live"    live and fresh; animate is false when motion is reduced or only one sample exists
class MotionClock {
  constructor() {
    this.reset();
  }

  reset() {
    this.buffer = [];
    this.key = null;
    this.motion = 0;
    this.clock = 0;
    this.overdue = false;
    this.look = null;
  }

  // Returns {render, newRun}: whether the view needs a new frame for this sample.
  push(sample, now) {
    if (!sample || sample.v !== 1) {
      const had = this.buffer.length > 0 || this.key !== null;
      this.reset();
      return { render: had, newRun: had };
    }
    const last = this.buffer.at(-1);
    const newRun = sample.k !== this.key;
    // After an outage, restart from the new sample rather than replaying the gap.
    const reset = newRun || this.overdue || !last || !finite(sample.t) || !finite(last.t)
      || sample.t < last.t - 1e-6 || sample.t - last.t > GAP_RESET_S || sample.m !== this.motion;
    const entry = { ...sample, wall: now };
    if (reset) {
      this.buffer = [entry];
      this.clock = finite(sample.t) ? sample.t : 0;
    } else if (Math.abs(sample.t - last.t) < 1e-6) {
      this.buffer[this.buffer.length - 1] = { ...entry, wall: last.wall };  // same instant: not newer data
    } else {
      this.buffer.push(entry);
      while (this.buffer.length > 48 || (this.buffer.length > 2 && sample.t - this.buffer[1].t > 3)) this.buffer.shift();
    }
    this.key = sample.k;
    this.motion = sample.m;
    this.overdue = false;
    // Frozen frames show pose and surfaces only; an unchanged one needs no new render.
    const look = JSON.stringify([sample.k, sample.m, sample.q, sample.da, sample.de, sample.dr]);
    const render = sample.m === LIVE || look !== this.look;
    this.look = look;
    return { render, newRun };
  }

  // Wall interval (ms), simulation interval (s) and simulation pace from recent samples.
  timing() {
    const b = this.buffer;
    if (b.length < 2) return { wallMs: null, interval: 0.1, pace: 1 };
    const walls = [], steps = [];
    for (let i = Math.max(1, b.length - 8); i < b.length; i++) {
      walls.push(b[i].wall - b[i - 1].wall);
      steps.push(b[i].t - b[i - 1].t);
    }
    const median = (v) => v.sort((x, y) => x - y)[Math.floor(v.length / 2)];
    const first = b[Math.max(0, b.length - 12)], last = b.at(-1);
    const wall = (last.wall - first.wall) / 1000;
    return { wallMs: median(walls), interval: clamp(median(steps), 0.02, 1),
             pace: wall > 0.2 ? clamp((last.t - first.t) / wall, 0.05, 4) : 1 };
  }

  // A live sample is overdue after three expected intervals, and never sooner than 1.5 s.
  staleAfterMs() {
    const { wallMs } = this.timing();
    return clamp(3 * (wallMs ?? 500), 1500, 10000);
  }

  step(now, dt, reduced) {
    const b = this.buffer, newest = b.at(-1);
    if (!newest) return { phase: "empty", animate: false };
    if (this.motion !== LIVE) {
      this.clock = newest.t;
      return { phase: "frozen", animate: false };
    }
    if (now - newest.wall > this.staleAfterMs()) {
      this.overdue = true;
      this.clock = newest.t;
      return { phase: "waiting", animate: false };
    }
    if (reduced || b.length < 2) {
      this.clock = newest.t;
      return { phase: "live", animate: false };
    }
    // Play back a short, bounded delay behind the newest sample at the measured pace; the
    // target is clamped to the newest sample, so nothing is extrapolated.
    const { interval, pace } = this.timing();
    const delay = clamp(1.5 * interval, 0.1, 0.8);
    const target = clamp(newest.t - delay + (pace * (now - newest.wall)) / 1000, b[0].t, newest.t);
    // Only ever move forward: an early or irregular sample slows playback instead of reversing it.
    this.clock = clamp(this.clock + Math.max(0, target - this.clock) * Math.min(1, dt * 8), b[0].t, newest.t);
    return { phase: "live", animate: true };
  }

  // Pose and outputs at the display clock.
  sampleAt() {
    const b = this.buffer;
    if (!b.length) return null;
    let i = b.length - 1;
    while (i > 0 && b[i - 1].t > this.clock) i--;
    const hi = b[i], lo = i > 0 ? b[i - 1] : hi;
    const span = hi.t - lo.t, u = span > 0 ? clamp((this.clock - lo.t) / span, 0, 1) : 1;
    return {
      q: lo.q && hi.q ? slerp(lo.q, hi.q, u) : hi.q || lo.q,
      da: lerp(lo.da, hi.da, u), de: lerp(lo.de, hi.de, u), dr: lerp(lo.dr, hi.dr, u),
      push: lerp(lo.push, hi.push, u),
      lift: hi.lift ? hi.lift.map((v, k) => lerp(lo.lift?.[k], v, u)) : null,
    };
  }
}

// ---------------------------------------------------------------- renderer

const VERTEX = `
layout(location=0) in vec3 p; layout(location=1) in vec3 n;
uniform vec3 origin, axis, cam, right, up, cg, target;
uniform float angle, scale, aspect, shift;
uniform mat3 att;
out vec3 N;
vec3 rot(vec3 v){return v*cos(angle)+cross(axis,v)*sin(angle)+axis*dot(axis,v)*(1.-cos(angle));}
void main(){
  N=att*rot(n);
  vec3 P=att*(rot(p)+origin-cg);
  vec3 d=P-target;
  gl_Position=vec4(dot(d,right)*scale,dot(d,up)*scale*aspect+shift,-dot(d,cam)*.28,1.);
}`;
const FRAGMENT = `
precision highp float; in vec3 N; out vec4 color;
uniform vec3 base, cam, sun; uniform float flat_, alpha;
void main(){
  if(flat_>.5){color=vec4(base*alpha,alpha);return;}
  vec3 n=normalize(N); if(dot(n,cam)<0.) n=-n;
  float key=max(dot(n,sun),0.);
  float edge=pow(max(0.,1.-abs(dot(n,cam))),3.);
  vec3 light=vec3(.31,.36,.44)+vec3(.72,.69,.65)*key+.13*n.y;
  float gloss=pow(max(0.,dot(n,normalize(cam+sun))),36.);
  // Extra rim light on dark parts (motors, booms, skids) so they separate from the stage.
  float dark=1.-clamp(dot(base,vec3(.299,.587,.114))*3.,0.,1.);
  color=vec4(pow(base*light+vec3(.085,.14,.18)*edge+vec3(.10,.16,.21)*edge*dark*1.6+.15*gloss,vec3(.4545)),1.);
}`;

class Renderer {
  constructor(canvas, model) {
    const gl = canvas.getContext("webgl2", { antialias: true, alpha: true, premultipliedAlpha: true, powerPreference: "low-power" });
    if (!gl) throw new Error("WebGL 2 is unavailable in this browser");
    this.gl = gl;
    // Without a GPU, browsers rasterize WebGL on the CPU; the viewer then draws fewer, smaller frames.
    const info = gl.getExtension("WEBGL_debug_renderer_info");
    const name = String(gl.getParameter(info ? info.UNMASKED_RENDERER_WEBGL : gl.RENDERER) || "");
    this.software = /swiftshader|llvmpipe|softpipe|software|basic render/i.test(name);
    this.buffers = [];
    this.vaos = [];
    const shader = (type, source) => {
      const s = gl.createShader(type);
      gl.shaderSource(s, "#version 300 es\n" + source);
      gl.compileShader(s);
      if (!gl.getShaderParameter(s, gl.COMPILE_STATUS) && !gl.isContextLost()) throw new Error("3D shader failed to compile");
      return s;
    };
    const program = gl.createProgram();
    const vs = shader(gl.VERTEX_SHADER, VERTEX), fs = shader(gl.FRAGMENT_SHADER, FRAGMENT);
    gl.attachShader(program, vs);
    gl.attachShader(program, fs);
    gl.linkProgram(program);
    gl.deleteShader(vs);
    gl.deleteShader(fs);
    if (!gl.getProgramParameter(program, gl.LINK_STATUS) && !gl.isContextLost()) throw new Error("3D shader failed to link");
    this.program = program;
    gl.useProgram(program);
    this.u = Object.fromEntries("origin axis cam right up cg target angle scale aspect shift att base sun flat_ alpha"
      .split(" ").map((k) => [k, gl.getUniformLocation(program, k)]));
    gl.enable(gl.DEPTH_TEST);
    gl.blendFunc(gl.ONE, gl.ONE_MINUS_SRC_ALPHA);
    const upload = (target, region) => {
      const b = gl.createBuffer();
      this.buffers.push(b);
      gl.bindBuffer(target, b);
      gl.bufferData(target, new Uint8Array(model.buffer, region.offset, region.size), gl.STATIC_DRAW);
    };
    this.nodes = model.nodes.map((node) => ({
      ...node,
      items: node.prims.map((p) => {
        const vao = gl.createVertexArray();
        this.vaos.push(vao);
        gl.bindVertexArray(vao);
        upload(gl.ARRAY_BUFFER, p.position);
        gl.enableVertexAttribArray(0);
        gl.vertexAttribPointer(0, 3, gl.FLOAT, false, 0, 0);
        upload(gl.ARRAY_BUFFER, p.normal);
        gl.enableVertexAttribArray(1);
        gl.vertexAttribPointer(1, 3, gl.FLOAT, false, 0, 0);
        upload(gl.ELEMENT_ARRAY_BUFFER, p.index);
        return { vao, count: p.index.count, color: p.color };
      }),
    }));
    this.byName = Object.fromEntries(this.nodes.map((n) => [n.name, n]));
    // Propeller discs: triangle fans in each rotor plane, centred on the hub.
    this.discs = Object.fromEntries([...LIFT_NODES, "Pusher_prop"].map((name) => {
      const node = this.byName[name], r = node.radius || 0.3, pts = [0, 0, 0];
      for (let i = 0; i <= 64; i++) {
        const t = (i / 64) * 2 * Math.PI;
        pts.push(...(name === "Pusher_prop" ? [r * Math.cos(t), r * Math.sin(t), 0] : [r * Math.cos(t), 0, r * Math.sin(t)]));
      }
      return [name, { vao: this.lineVao(pts), count: 66, node }];
    }));
    // Level reference ring around the CG with 30 deg ticks and a longer north tick.
    const ring = [], R = 2.05;
    for (let i = 0; i < 120; i++) {
      const a = (i / 120) * 2 * Math.PI, b = ((i + 1) / 120) * 2 * Math.PI;
      ring.push(R * Math.sin(a), 0, -R * Math.cos(a), R * Math.sin(b), 0, -R * Math.cos(b));
    }
    for (let i = 1; i < 12; i++) {
      const a = (i / 12) * 2 * Math.PI;
      ring.push(R * Math.sin(a), 0, -R * Math.cos(a), (R + 0.08) * Math.sin(a), 0, -(R + 0.08) * Math.cos(a));
    }
    this.ring = { vao: this.lineVao(ring), count: ring.length / 3 };
    const north = [0, 0, -R, 0, 0, -(R + 0.26), -0.07, 0, -(R + 0.16), 0, 0, -(R + 0.26), 0.07, 0, -(R + 0.16), 0, 0, -(R + 0.26)];
    this.north = { vao: this.lineVao(north), count: north.length / 3 };
  }

  lineVao(points) {
    const gl = this.gl, vao = gl.createVertexArray();
    this.vaos.push(vao);
    gl.bindVertexArray(vao);
    for (const [slot, data] of [[0, points], [1, points.map(() => 0)]]) {
      const b = gl.createBuffer();
      this.buffers.push(b);
      gl.bindBuffer(gl.ARRAY_BUFFER, b);
      gl.bufferData(gl.ARRAY_BUFFER, new Float32Array(data), gl.STATIC_DRAW);
      gl.enableVertexAttribArray(slot);
      gl.vertexAttribPointer(slot, 3, gl.FLOAT, false, 0, 0);
    }
    return vao;
  }

  draw(frame) {
    const gl = this.gl, u = this.u, { width, height } = frame;
    gl.viewport(0, 0, width, height);
    gl.clearColor(0, 0, 0, 0);
    gl.clear(gl.COLOR_BUFFER_BIT | gl.DEPTH_BUFFER_BIT);
    gl.useProgram(this.program);
    const a = Math.cos(frame.yaw), b = Math.sin(frame.yaw), c = Math.cos(frame.pitch), d = Math.sin(frame.pitch);
    gl.uniform3f(u.cam, b * c, d, -a * c);
    gl.uniform3f(u.right, -a, 0, -b);
    gl.uniform3f(u.up, -b * d, c, a * d);
    gl.uniform1f(u.aspect, width / height);
    const scale = frame.zoom * Math.min(0.42, (0.72 * height * (frame.usable ?? 1)) / width);
    gl.uniform1f(u.scale, scale);
    gl.uniform1f(u.shift, frame.shift ?? 0);
    // The prototype's key light, carried with the aircraft heading.
    const sh = Math.cos(frame.heading), ss = Math.sin(frame.heading), sx = -0.6, sz = -0.45, sl = Math.hypot(sx, 1, sz);
    gl.uniform3f(u.sun, (sx * sh - sz * ss) / sl, 1 / sl, (sx * ss + sz * sh) / sl);
    gl.uniform3fv(u.target, frame.target);
    const airframe = quatMatrix(frame.q), level = LEVEL;
    gl.uniformMatrix3fv(u.att, false, airframe);
    gl.uniform3fv(u.cg, frame.cg);
    gl.uniform1f(u.flat_, 0);
    gl.uniform1f(u.alpha, 1);
    gl.disable(gl.BLEND);
    gl.depthMask(true);
    for (const node of this.nodes) {
      gl.uniform3fv(u.axis, node.axis);
      gl.uniform3fv(u.origin, node.origin);
      gl.uniform1f(u.angle, frame.angles[node.name] || 0);
      for (const item of node.items) {
        gl.bindVertexArray(item.vao);
        gl.uniform3fv(u.base, item.color);
        gl.drawElements(gl.TRIANGLES, item.count, gl.UNSIGNED_INT, 0);
      }
    }
    gl.uniform1f(u.flat_, 1);
    gl.uniform1f(u.angle, 0);
    if (frame.ring > 0) {
      gl.enable(gl.BLEND);
      gl.depthMask(false);
      gl.uniformMatrix3fv(u.att, false, level);
      gl.uniform3f(u.cg, 0, 0, 0);
      gl.uniform3f(u.origin, 0, 0, 0);
      gl.uniform1f(u.alpha, frame.ring);
      gl.uniform3f(u.base, 0.55, 0.7, 0.82);
      gl.bindVertexArray(this.ring.vao);
      gl.drawArrays(gl.LINES, 0, this.ring.count);
      gl.uniform3f(u.base, 1.0, 0.77, 0.45);
      gl.uniform1f(u.alpha, Math.min(1, frame.ring * 1.6));
      gl.bindVertexArray(this.north.vao);
      gl.drawArrays(gl.LINES, 0, this.north.count);
    }
    const discs = Object.entries(frame.discs).filter(([, alpha]) => alpha > 0);
    if (discs.length) {
      gl.enable(gl.BLEND);
      gl.depthMask(false);
      gl.uniformMatrix3fv(u.att, false, airframe);
      gl.uniform3fv(u.cg, frame.cg);
      gl.uniform3f(u.base, 0.43, 0.86, 0.82);
      for (const [name, alpha] of discs) {
        const disc = this.discs[name];
        gl.uniform3fv(u.origin, disc.node.origin);
        gl.uniform1f(u.alpha, alpha);
        gl.bindVertexArray(disc.vao);
        gl.drawArrays(gl.TRIANGLE_FAN, 0, disc.count);
      }
    }
    gl.depthMask(true);
    gl.disable(gl.BLEND);
    gl.bindVertexArray(null);
    return { right: [-a, 0, -b], up: [-b * d, c, a * d], cam: [b * c, d, -a * c], scale, aspect: width / height };
  }

  dispose() {
    const gl = this.gl;
    if (!gl || gl.isContextLost()) return;
    this.vaos.forEach((v) => gl.deleteVertexArray(v));
    this.buffers.forEach((b) => gl.deleteBuffer(b));
    gl.deleteProgram(this.program);
    this.vaos = [];
    this.buffers = [];
  }
}

// ---------------------------------------------------------------- component

function element(tag, className, text) {
  const node = document.createElement(tag);
  if (className) node.className = className;
  if (text !== undefined) node.textContent = text;
  return node;
}

function iconButton(icon, label) {
  const button = element("button", "fd-fly-button fd-fly-icon");
  button.type = "button";
  button.setAttribute("aria-label", label);
  button.title = label;
  button.appendChild(element("i", "q-icon notranslate material-icons", icon)).setAttribute("aria-hidden", "true");
  return button;
}

export default {
  template: "<div class='fd-fly-viewer'></div>",
  props: ["model", "config", "sample"],
  mounted() {
    this.alive = true;
    this.motionClock = new MotionClock();
    this.phase = "empty";
    this.viewIndex = 0;
    this.orbit = { yaw: VIEWS[0].yaw, pitch: VIEWS[0].pitch };
    this.zoom = DEFAULT_ZOOM;
    this.heading = 0;
    this.anchor = 0;
    this.spin = Object.fromEntries(LIFT_NODES.map((n) => [n, 0]));
    this.pointers = new Map();
    this.visible = true;
    this.frame = null;
    this.lastFrame = null;
    this.enabled = true;
    try { this.enabled = window.localStorage.getItem(STORAGE_KEY) !== "off"; } catch { /* storage may be unavailable */ }
    this.reduced = window.matchMedia?.("(prefers-reduced-motion: reduce)");
    this.build();
    this.listen();
    this.onSample(this.sample);
    if (this.enabled) this.start();
    else this.showOff();
  },
  unmounted() {
    this.alive = false;
    clearTimeout(this.watchdog);
    this.stop();
    this.cleanup?.forEach((fn) => fn());
    this.renderer?.dispose();
    this.renderer = null;
  },
  watch: {
    sample(value) { this.onSample(value); },
    config() { this.request(); },
  },
  methods: {
    build() {
      const root = this.$el;
      root.replaceChildren();
      this.stage = element("div", "fd-fly-canvas-wrap");
      this.canvas = element("canvas", "fd-fly-canvas");
      this.canvas.tabIndex = 0;
      this.canvas.setAttribute("role", "img");
      this.canvas.setAttribute("aria-label", "Spearhead PT1.5 3D view. Arrow keys rotate, plus and minus zoom, 0 resets.");
      const top = element("div", "fd-fly-overlay");
      this.chip = element("span", "fd-fly-chip");
      this.caption = element("span", "fd-fly-caption");
      top.append(this.chip, this.caption);
      this.message = element("div", "fd-fly-message");
      this.messageText = element("p", "");
      this.retry = element("button", "fd-fly-button", "Retry 3D");
      this.retry.type = "button";
      this.message.append(this.messageText, this.retry);
      this.message.hidden = true;
      this.hint = element("div", "fd-fly-hint", (navigator.platform || "").startsWith("Mac") ? "⌘ + scroll or pinch to zoom" : "Ctrl + scroll or pinch to zoom");
      this.hint.hidden = true;
      const bar = element("div", "fd-fly-toolbar");
      bar.setAttribute("role", "toolbar");
      bar.setAttribute("aria-label", "3D camera");
      const views = element("div", "fd-fly-views");
      this.viewButtons = VIEWS.map((v, i) => {
        const b = element("button", "fd-fly-button", v.label);
        b.type = "button";
        b.addEventListener("click", () => this.setView(i));
        views.appendChild(b);
        return b;
      });
      const tools = element("div", "fd-fly-tools");
      this.zoomOut = iconButton("remove", "Zoom out");
      this.zoomOut.classList.add("fd-fly-zoom");
      this.zoomIn = iconButton("add", "Zoom in");
      this.zoomIn.classList.add("fd-fly-zoom");
      this.resetButton = iconButton("restart_alt", "Reset camera");
      this.expand = iconButton("fullscreen", "Full screen");
      this.toggle = element("button", "fd-fly-button fd-fly-toggle", "2D");
      this.toggle.type = "button";
      this.toggle.title = "Hide the 3D view; instruments stay live";
      tools.append(this.zoomOut, this.zoomIn, this.resetButton, this.expand, this.toggle);
      bar.append(views, tools);
      // World-referenced heading labels around the level ring (hidden without flight data).
      this.compass = ["N", "E", "S", "W"].map((label) => {
        const span = element("span", "fd-fly-compass" + (label === "N" ? " fd-fly-compass-north" : ""), label);
        span.setAttribute("aria-hidden", "true");
        return span;
      });
      this.overlay = top;
      this.toolbar = bar;
      this.stage.append(this.canvas, ...this.compass, top, this.message, this.hint, bar);
      this.off = element("div", "fd-fly-off");
      this.offText = element("span", "", "3D view hidden · attitude and values remain live");
      this.showButton = element("button", "fd-fly-button", "Show 3D");
      this.showButton.type = "button";
      this.off.append(this.offText, this.showButton);
      this.off.hidden = true;
      root.append(this.stage, this.off);
      this.updateButtons();
    },
    listen() {
      const add = (target, type, fn, options) => {
        target.addEventListener(type, fn, options);
        (this.cleanup ||= []).push(() => target.removeEventListener(type, fn, options));
      };
      const c = this.canvas;
      add(this.zoomIn, "click", () => this.setZoom(this.zoom * 1.2));
      add(this.zoomOut, "click", () => this.setZoom(this.zoom / 1.2));
      add(this.resetButton, "click", () => this.resetCamera());
      add(this.toggle, "click", () => this.setEnabled(false));
      add(this.showButton, "click", () => this.setEnabled(true));
      add(this.retry, "click", () => { this.message.hidden = true; this.start(); });
      add(this.expand, "click", () => this.toggleExpand());
      add(document, "fullscreenchange", () => this.afterExpand());
      add(document, "keydown", (e) => { if (e.key === "Escape" && this.$el.classList.contains("fd-fly-expanded")) this.toggleExpand(); });
      add(c, "pointerdown", (e) => {
        if (e.pointerType === "mouse" && e.button !== 0) return;
        c.setPointerCapture?.(e.pointerId);
        this.pointers.set(e.pointerId, [e.clientX, e.clientY]);
      });
      const release = (e) => this.pointers.delete(e.pointerId);
      add(c, "pointerup", release);
      add(c, "pointercancel", release);
      add(c, "lostpointercapture", release);
      add(c, "pointermove", (e) => {
        const old = this.pointers.get(e.pointerId);
        if (!old) return;
        const distance = () => { const [p, q] = this.pointers.values(); return Math.hypot(p[0] - q[0], p[1] - q[1]); };
        const before = this.pointers.size === 2 ? distance() : 0;
        this.pointers.set(e.pointerId, [e.clientX, e.clientY]);
        if (before) this.setZoom(this.zoom * distance() / before);
        else if (this.pointers.size === 1) this.rotate((e.clientX - old[0]) * 0.009, (e.clientY - old[1]) * 0.009);
      });
      add(c, "wheel", (e) => {
        if (!(e.ctrlKey || e.metaKey)) { this.flashHint(); return; }  // Leave plain scrolling to the page.
        e.preventDefault();
        this.setZoom(this.zoom * Math.exp(-e.deltaY * 0.0015));
      }, { passive: false });
      add(c, "keydown", (e) => {
        const step = 0.12, keys = { ArrowLeft: [-step, 0], ArrowRight: [step, 0], ArrowUp: [0, -step], ArrowDown: [0, step] };
        if (keys[e.key]) this.rotate(...keys[e.key]);
        else if (e.key === "+" || e.key === "=") this.setZoom(this.zoom * 1.2);
        else if (e.key === "-") this.setZoom(this.zoom / 1.2);
        else if (e.key === "0" || e.key === "Home") this.resetCamera();
        else return;
        e.preventDefault();
      });
      add(c, "webglcontextlost", (e) => { e.preventDefault(); this.stop(); this.renderer = null; this.fail("The 3D view lost its graphics context."); });
      add(c, "webglcontextrestored", () => this.start());
      add(document, "visibilitychange", () => this.request());
      if ("ResizeObserver" in window) {
        const resize = new ResizeObserver(() => this.request());
        resize.observe(this.stage);
        this.cleanup.push(() => resize.disconnect());
      }
      if ("IntersectionObserver" in window) {
        const seen = new IntersectionObserver((entries) => {
          this.visible = entries.some((entry) => entry.isIntersecting);
          this.request();
        });
        seen.observe(this.stage);
        this.cleanup.push(() => seen.disconnect());
      }
      if (this.reduced?.addEventListener) add(this.reduced, "change", () => this.request());
      this.updateExpand();
    },
    async start() {
      if (!this.enabled || this.renderer || this.loading) return;
      this.loading = true;
      this.chip.textContent = "Loading 3D model…";
      try {
        const model = await loadModel(this.model);
        if (!this.alive || !this.enabled) return;
        this.renderer = new Renderer(this.canvas, model);
        this.updateButtons();
        this.message.hidden = true;
        this.$el.classList.remove("fd-fly-failed");
        this.updateChip();
        this.request();
      } catch (error) {
        this.loading = false;
        if (this.alive) this.fail(`3D view unavailable: ${error?.message || "unknown error"}.`);
      } finally {
        this.loading = false;
      }
    },
    fail(text) {
      this.renderer?.dispose();
      this.renderer = null;
      this.messageText.textContent = `${text} Attitude, values and flight actions remain available.`;
      this.message.hidden = false;
      this.$el.classList.add("fd-fly-failed");
      this.updateChip();
    },
    setEnabled(on) {
      this.enabled = on;
      try { window.localStorage.setItem(STORAGE_KEY, on ? "on" : "off"); } catch { /* optional */ }
      if (on) {
        this.stage.hidden = false;
        this.off.hidden = true;
        this.$el.classList.remove("fd-fly-disabled");
        this.start();
      } else {
        this.showOff();
      }
    },
    showOff() {
      this.stop();
      this.renderer?.dispose();
      this.renderer = null;
      this.stage.hidden = true;
      this.off.hidden = false;
      this.$el.classList.add("fd-fly-disabled");
    },
    // ------------------------------------------------------------ samples
    onSample(sample, now = performance.now()) {
      const { render, newRun } = this.motionClock.push(sample, now);
      if (newRun) {
        const q = this.motionClock.buffer[0]?.q;
        this.heading = q ? headingOf(q, 0) : 0;
        this.anchor = this.heading;
      }
      this.evaluate(now);
      // Watch for an outage even when no frames are being drawn (reduced motion, hidden tab).
      clearTimeout(this.watchdog);
      if (this.motionClock.motion === LIVE && this.motionClock.buffer.length) {
        this.watchdog = setTimeout(() => { if (this.alive) { this.evaluate(performance.now()); this.request(); } },
                                   this.motionClock.staleAfterMs() + 50);
      }
      if (render) this.request();
    },
    evaluate(now, dt = 0) {
      const result = this.motionClock.step(now, dt, Boolean(this.reduced?.matches));
      // Held, stale and recorded frames share the "frozen" phase, so the label also follows the
      // server's motion state (a run that went stale and then finished reads "Recorded").
      const label = `${result.phase}:${this.motionClock.motion}`;
      if (result.phase !== this.phase || label !== this.chipLabel) {
        this.phase = result.phase;
        this.chipLabel = label;
        this.updateChip();
      }
      return result;
    },
    // ------------------------------------------------------------ camera
    setView(index) {
      this.viewIndex = index;
      if (!VIEWS[index].follow) this.orbit = { yaw: VIEWS[index].yaw, pitch: VIEWS[index].pitch };
      this.custom = false;
      this.updateButtons();
      this.request();
    },
    cameraAngles() {
      const view = VIEWS[this.viewIndex];
      if (view.follow) return { yaw: view.yaw + this.heading, pitch: view.pitch };
      return { yaw: this.orbit.yaw + this.anchor, pitch: this.orbit.pitch };
    },
    rotate(dx, dy) {
      const { yaw, pitch } = this.cameraAngles();
      this.viewIndex = 0;
      this.custom = true;
      this.orbit = { yaw: yaw - this.anchor + dx, pitch: clamp(pitch + dy, -1.45, Math.PI / 2) };
      this.updateButtons();
      this.request();
    },
    setZoom(value) {
      this.zoom = clamp(value, 0.55, 5);
      this.request();
    },
    resetCamera() {
      this.zoom = DEFAULT_ZOOM;
      this.anchor = this.heading;
      this.setView(0);
    },
    flashHint() {
      this.hint.hidden = false;
      clearTimeout(this.hintTimer);
      this.hintTimer = setTimeout(() => { if (this.alive) this.hint.hidden = true; }, 1400);
    },
    updateButtons() {
      this.viewButtons.forEach((b, i) => b.setAttribute("aria-pressed", String(i === this.viewIndex && !this.custom)));
      const view = VIEWS[this.viewIndex];
      this.caption.textContent = (this.custom ? "Orbit · world-fixed · custom" : view.caption)
        + (this.renderer?.software ? " · software graphics" : "");
    },
    updateChip() {
      if (!this.chip) return;
      if (this.loading && !this.renderer) return;
      const motion = this.phase === "empty" ? 0 : this.motionClock.motion;
      this.chip.textContent = this.phase === "waiting" ? WAITING_TEXT : MOTION_TEXT[motion] || MOTION_TEXT[0];
      this.chip.dataset.motion = this.phase === "waiting" ? "waiting" : String(motion);
    },
    overlayBottom() {
      return this.overlay ? this.overlay.offsetTop + this.overlay.offsetHeight + 6 : 0;
    },
    toolbarTop() {
      return this.toolbar && !this.toolbar.hidden ? this.stage.clientHeight - this.toolbar.offsetTop + 6 : 0;
    },
    placeCompass(frame, camera, width, height) {
      const R = 2.05 + 0.34;
      ["N", "E", "S", "W"].forEach((_, i) => {
        const span = this.compass[i], a = (i * Math.PI) / 2;
        const dir = [Math.sin(a), 0, -Math.cos(a)];
        const d = dir.map((v, k) => R * v - frame.target[k]);
        const x = d[0] * camera.right[0] + d[1] * camera.right[1] + d[2] * camera.right[2];
        const y = d[0] * camera.up[0] + d[1] * camera.up[1] + d[2] * camera.up[2];
        const along = Math.abs(dir[0] * camera.cam[0] + dir[2] * camera.cam[2]);
        const opacity = frame.ring > 0 ? clamp(1.25 - 1.5 * along, 0, 1) * Math.min(1, frame.ring * 2.4) : 0;
        span.style.opacity = opacity.toFixed(2);
        span.style.transform = `translate(${((x * camera.scale + 1) / 2 * width).toFixed(1)}px, `
          + `${((1 - (y * camera.scale * camera.aspect + frame.shift)) / 2 * height).toFixed(1)}px) translate(-50%, -50%)`;
      });
    },
    // ------------------------------------------------------------ fullscreen
    canFullscreen() {
      return Boolean(document.fullscreenEnabled && this.$el.requestFullscreen);
    },
    updateExpand() {
      const topLevel = window.top === window;
      this.expand.hidden = !(this.canFullscreen() || topLevel);
    },
    toggleExpand() {
      if (document.fullscreenElement === this.$el) document.exitFullscreen?.();
      else if (this.canFullscreen()) this.$el.requestFullscreen().catch(() => this.$el.classList.toggle("fd-fly-expanded"));
      else this.$el.classList.toggle("fd-fly-expanded");
      this.afterExpand();
    },
    afterExpand() {
      const full = document.fullscreenElement === this.$el || this.$el.classList.contains("fd-fly-expanded");
      this.expand.querySelector("i").textContent = full ? "fullscreen_exit" : "fullscreen";
      this.expand.setAttribute("aria-label", full ? "Exit full screen" : "Full screen");
      this.request();
    },
    // ------------------------------------------------------------ frame loop
    request() {
      if (!this.alive || this.frame !== null) return;
      if (!this.renderer || !this.visible || document.hidden || this.stage.hidden) return;
      this.frame = requestAnimationFrame((now) => this.tick(now));
    },
    stop() {
      if (this.frame !== null) cancelAnimationFrame(this.frame);
      this.frame = null;
      this.lastFrame = null;
    },
    tick(now) {
      this.frame = null;
      if (!this.renderer || !this.alive) return;
      // Telemetry motion needs no more than about 30 frames a second (12 with software graphics);
      // dragging gets every frame.
      const gap = this.pointers.size ? (this.renderer.software ? 30 : 0) : (this.renderer.software ? 80 : 30);
      if (this.lastFrame !== null && now - this.lastFrame < gap) {
        this.frame = requestAnimationFrame((t) => this.tick(t));
        return;
      }
      const dt = this.lastFrame === null ? 0 : Math.min(0.1, (now - this.lastFrame) / 1000);
      const { phase, animate } = this.evaluate(now, dt);
      const state = this.motionClock.sampleAt();
      const q = state?.q || IDENTITY;
      if (state?.q) this.heading = headingOf(q, this.heading);
      if (phase === "empty") { this.heading = 0; this.anchor = 0; }
      // Rotors turn and discs show only while fresh live data keeps arriving.
      const running = phase === "live";
      const spinning = animate && running;
      const angles = surfaceAngles(state);
      const discs = {};
      LIFT_NODES.forEach((name, i) => {
        const command = state?.lift?.[i];
        const on = running && finite(command) && command > 0.02;
        if (on && spinning) {
          // Illustrative rotation in the modelled direction; not an RPM scale.
          const rate = (0.8 + 2.2 * command) * 2 * Math.PI * (this.config?.liftSpin?.[i] || 1);
          this.spin[name] = (this.spin[name] + rate * dt) % (2 * Math.PI);
        }
        angles[name] = this.spin[name];
        discs[name] = on && spinning ? 0.05 + 0.12 * command : 0;
      });
      // Pusher rotation direction is not modelled: show its swept disc only.
      discs.Pusher_prop = spinning && finite(state?.push) && state.push > 0.02 ? 0.05 + 0.12 * state.push : 0;
      const { yaw, pitch } = this.cameraAngles();
      const cg = this.config?.cg || [0, 0, 0], t = this.config?.target || [0, -0.02, 0.28];
      const ch = Math.cos(this.heading), sh = Math.sin(this.heading);
      const ox = t[0] - cg[0], oy = t[1] - cg[1], oz = t[2] - cg[2];
      const target = [ox * ch - oz * sh, oy, ox * sh + oz * ch];
      const scale = this.renderer.software ? 0.8 * Math.min(window.devicePixelRatio || 1, 1) : Math.min(window.devicePixelRatio || 1, 2);
      const cssWidth = this.canvas.clientWidth, cssHeight = this.canvas.clientHeight;
      let width = Math.round(cssWidth * scale), height = Math.round(cssHeight * scale);
      if (width * height > MAX_PIXELS) {
        const f = Math.sqrt(MAX_PIXELS / (width * height));
        width = Math.round(width * f);
        height = Math.round(height * f);
      }
      if (width < 2 || height < 2) return;
      if (this.canvas.width !== width || this.canvas.height !== height) {
        this.canvas.width = width;
        this.canvas.height = height;
      }
      // Keep the aircraft clear of the status overlay above and the camera toolbar below.
      const top = this.overlayBottom?.() ?? 0, bottom = this.toolbarTop?.() ?? 0;
      const frame = { width, height, yaw, pitch, zoom: this.zoom, heading: this.heading, q, cg, target, angles, discs,
                      ring: phase === "empty" ? 0 : VIEWS[this.viewIndex].follow && !this.custom ? 0.5 : 0.22,
                      shift: cssHeight > 0 ? (bottom - top) / cssHeight : 0,
                      usable: cssHeight > 0 ? Math.max(0.5, (cssHeight - top - bottom) / cssHeight) : 1 };
      const camera = this.renderer.draw(frame);
      this.placeCompass(frame, camera, cssWidth, cssHeight);
      this.lastFrame = now;
      if (animate || this.pointers.size) this.request();
      else this.lastFrame = null;
    },
  },
};

// Pure helpers, exported for tests (tests/test_fly_view.py runs them with Node when available).
export { parseGlb, slerp, quatMatrix, headingOf, surfaceAngles, MotionClock };
