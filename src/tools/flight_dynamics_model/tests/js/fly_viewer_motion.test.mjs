// Deterministic tests of the Fly viewer's motion clock and frame scheduling.
// Run by tests/test_fly_view.py with Node (skipped when Node is not installed):
//   node tests/js/fly_viewer_motion.test.mjs <path to fly_viewer.mjs copy>
import assert from "node:assert/strict";

const modulePath = process.argv[2];
let fakeNow = 0;
const timers = [];
globalThis.performance = { now: () => fakeNow };
globalThis.setTimeout = (fn, ms) => { timers.push({ at: fakeNow + ms, fn }); return timers.length; };
globalThis.clearTimeout = (id) => { if (id && timers[id - 1]) timers[id - 1].fn = null; };
const frames = [];
globalThis.requestAnimationFrame = (fn) => { frames.push(fn); return frames.length; };
globalThis.cancelAnimationFrame = (id) => { frames[id - 1] = null; };
globalThis.window = { devicePixelRatio: 1 };
globalThis.document = { hidden: false };

const viewer = await import(modulePath);
const { MotionClock, surfaceAngles } = viewer;
const LIVE = 1;
const q0 = [1, 0, 0, 0];
const sample = (t, extra = {}) => ({ v: 1, k: 1, t, m: LIVE, q: q0, lift: [0.5, 0.5, 0.5, 0.5], push: 0, da: 0, de: 0, dr: 0, ...extra });
const results = {};

// Feed samples at given wall times, render frames at 30 Hz, then stop sending.
function stream({ wall, simStep, reduced = false, stopAfterMs = 12000 }) {
  const clock = new MotionClock();
  let now = 0, t = 0, next = 0, sent = 0, previous = -Infinity;
  const record = { maxLag: 0, monotonic: true, neverAhead: true, animatedWhileFresh: true, settledMs: null };
  const end = wall.reduce((a, b) => a + b, 0) + stopAfterMs;
  let lastSampleWall = 0;
  for (now = 0; now <= end; now += 1000 / 30) {
    while (sent < wall.length + 1 && now >= next) {
      clock.push(sample(t), next);
      lastSampleWall = next;
      t += typeof simStep === "function" ? simStep(sent) : simStep;
      next += wall[sent] ?? Infinity;
      sent += 1;
    }
    const newest = clock.buffer.at(-1);
    const { phase, animate } = clock.step(now, 1 / 30, reduced);
    if (clock.clock > newest.t + 1e-9) record.neverAhead = false;
    if (clock.clock < previous - 1e-9 && clock.buffer.length > 1 && phase === "live") record.monotonic = false;
    previous = clock.clock;
    const fresh = now - lastSampleWall < 1400;
    if (fresh && sent > 2 && !reduced && !animate) record.animatedWhileFresh = false;
    if (phase === "live" && sent > 3) record.maxLag = Math.max(record.maxLag, newest.t - clock.clock);
    if (phase === "waiting" && record.settledMs === null) {
      record.settledMs = now - lastSampleWall;
      assert.equal(clock.clock, newest.t, "waiting settles on the newest sample");
      assert.equal(animate, false);
    }
  }
  record.finalPhase = clock.step(end + 30000, 1 / 30, reduced).phase;
  record.finalClockIsNewest = clock.clock === clock.buffer.at(-1).t;
  return record;
}

const repeat = (n, ms) => Array(n).fill(ms);
for (const [name, options] of Object.entries({
  hz10: { wall: repeat(40, 100), simStep: 0.1 },
  hz2: { wall: repeat(12, 500), simStep: 0.5 },
  hz1: { wall: repeat(8, 1000), simStep: 1.0 },
  irregular: { wall: [80, 140, 90, 300, 60, 220, 100, 100, 450, 70, 130, 95, 260, 110], simStep: (i) => [0.08, 0.14, 0.09, 0.3, 0.06, 0.22, 0.1, 0.1, 0.45, 0.07, 0.13, 0.095, 0.26, 0.11][i] ?? 0.1 },
  slowPace: { wall: repeat(30, 100), simStep: 0.05 },  // simulation at 0.5x real time
})) {
  const r = stream(options);
  results[name] = r;
  assert.ok(r.neverAhead, `${name}: never past the newest sample`);
  assert.ok(r.monotonic, `${name}: display clock does not run backwards`);
  assert.ok(r.animatedWhileFresh, `${name}: animates while fresh`);
  assert.ok(r.maxLag <= 0.8 + (options.simStep instanceof Function ? 0.45 : options.simStep) + 1e-6, `${name}: lag bounded (${r.maxLag})`);
  assert.equal(r.finalPhase, "waiting", `${name}: an interrupted stream ends waiting`);
  assert.ok(r.finalClockIsNewest, `${name}: settles on the newest sample`);
  assert.ok(r.settledMs !== null && r.settledMs <= 3 * Math.max(...options.wall.slice(-8)) + 1600, `${name}: settles within the timeout (${r.settledMs})`);
}

// The reviewer's case: t=0 and t=0.5 at 2 Hz, then nothing for 30 s.
{
  const clock = new MotionClock();
  clock.push(sample(0), 0);
  clock.push(sample(0.5), 500);
  let animate = true, phase;
  for (let now = 500; now <= 30500; now += 1000 / 30) ({ animate, phase } = clock.step(now, 1 / 30, false));
  assert.equal(phase, "waiting");
  assert.equal(animate, false);
  assert.equal(clock.clock, 0.5);
  results.reviewerCase = { phase, clock: clock.clock };
}

// One sample only: shown still, live, then waiting; recovery restarts cleanly.
{
  const clock = new MotionClock();
  clock.push(sample(10), 0);
  let r = clock.step(100, 0.1, false);
  assert.deepEqual(r, { phase: "live", animate: false });
  assert.equal(clock.step(1600, 0.1, false).phase, "waiting");
  const { render } = clock.push(sample(25), 20000);  // after an outage
  assert.ok(render);
  assert.equal(clock.buffer.length, 1, "recovery restarts the buffer");
  assert.equal(clock.step(20050, 0.03, false).phase, "live");
  clock.push(sample(25.1), 20100);
  r = clock.step(20120, 0.03, false);
  assert.deepEqual(r, { phase: "live", animate: true });
  assert.ok(clock.clock >= 25 && clock.clock <= 25.1);
  results.oneSampleAndRecovery = true;
}

// Reduced motion: a healthy stream stays live and shows the newest pose without animating.
{
  const clock = new MotionClock();
  for (let i = 0; i < 20; i++) {
    clock.push(sample(i * 0.1), i * 100);
    const r = clock.step(i * 100 + 30, 0.03, true);
    assert.deepEqual(r, { phase: "live", animate: false });
    assert.equal(clock.clock, i * 0.1);
  }
  results.reducedMotion = "live, still";
}

// Frozen states, new runs, reversals and unchanged frozen frames.
{
  const clock = new MotionClock();
  clock.push(sample(5), 0);
  clock.push(sample(5.1), 100);
  assert.equal(clock.push(sample(5.2, { m: 4 }), 200).render, true);
  assert.deepEqual(clock.step(300, 0.1, false), { phase: "frozen", animate: false });
  assert.equal(clock.push(sample(5.2, { m: 4 }), 400).render, false, "an unchanged frozen frame is not re-rendered");
  assert.equal(clock.push(sample(1, { k: 2 }), 500).newRun, true);
  clock.push(sample(1.1, { k: 2 }), 600);
  clock.push(sample(0.5, { k: 2 }), 700);  // timestamp reversal (seek): restart
  assert.equal(clock.buffer.length, 1);
  assert.equal(clock.push(null, 800).render, true);
  assert.equal(clock.step(900, 0.1, false).phase, "empty");
  results.statesAndResets = true;
}

// Surfaces: ailerons antisymmetric; ruddervators left = de + dr, right = de - dr, drawn within +/-30 deg.
{
  const deg = Math.PI / 180;
  let a = surfaceAngles({ da: 10 * deg, de: -15 * deg, dr: 5 * deg });
  assert.ok(Math.abs(a.AileronL - 10 * deg) < 1e-12 && Math.abs(a.AileronR + 10 * deg) < 1e-12);
  assert.ok(Math.abs(a.RuddervatorL + 10 * deg) < 1e-12 && Math.abs(a.RuddervatorR + 20 * deg) < 1e-12);
  a = surfaceAngles({ de: -25 * deg, dr: 10 * deg });
  assert.ok(Math.abs(a.RuddervatorR + 30 * deg) < 1e-12 && a.limited, "beyond the proposed travel is drawn at the limit");
  a = surfaceAngles({ da: 0 });
  assert.equal(a.ruddervatorsKnown, false);
  assert.equal(a.RuddervatorL, 0);
  results.surfaces = true;
}

// Frame scheduling of the real component methods with stub DOM, renderer and timers.
{
  const component = viewer.default;
  const span = () => ({ style: {}, textContent: "", dataset: {} });
  let draws = 0;
  const vm = {
    ...component.methods, alive: true, frame: null, lastFrame: null, pointers: new Map(), visible: true,
    renderer: { software: false, draw: () => { draws += 1; return { right: [1, 0, 0], up: [0, 1, 0], cam: [0, 0, 1], scale: 0.3, aspect: 2 }; } },
    canvas: { clientWidth: 800, clientHeight: 400, width: 0, height: 0 }, stage: { hidden: false, clientHeight: 400 },
    chip: span(), compass: [span(), span(), span(), span()], overlay: null, toolbar: null,
    motionClock: new MotionClock(), phase: "empty", viewIndex: 0, orbit: { yaw: -0.68, pitch: 0.56 }, zoom: 1,
    heading: 0, anchor: 0, spin: { M1_FR_prop: 0, M4_RR_prop: 0, M2_RL_prop: 0, M3_FL_prop: 0 },
    config: { cg: [0, 0, 0], target: [0, -0.02, 0.28], liftSpin: [1, -1, 1, -1] }, reduced: { matches: false },
    custom: false,
  };
  const runFrames = (untilMs) => {
    let count = 0;
    while (fakeNow < untilMs) {
      fakeNow += 16;
      for (const timer of timers) if (timer.fn && timer.at <= fakeNow) { const fn = timer.fn; timer.fn = null; fn(); }
      const pending = frames.splice(0).filter(Boolean);
      for (const fn of pending) { fn(fakeNow); count += 1; }
    }
    return count;
  };
  for (let i = 0; i < 6; i++) { vm.onSample(sample(i * 0.5), fakeNow); runFrames(fakeNow + 500); }
  assert.equal(vm.chip.textContent, "Live · FDM truth");
  const drawsBefore = draws;
  runFrames(fakeNow + 10000);  // complete interruption
  assert.equal(vm.phase, "waiting");
  assert.equal(vm.chip.textContent, "Live · no new data · holding last sample");
  assert.equal(frames.filter(Boolean).length, 0, "no animation frame pending while waiting");
  const drawsWhileWaiting = draws - drawsBefore;
  const drawsLater = draws;
  runFrames(fakeNow + 5000);
  assert.equal(draws, drawsLater, "nothing drawn after settling");
  for (let i = 0; i < 3; i++) { vm.onSample(sample(20 + i * 0.5), fakeNow); runFrames(fakeNow + 500); }
  assert.equal(vm.phase, "live", "recovers when samples return");
  assert.ok(draws > drawsLater);
  // Reduced motion: live label, one draw per sample, no continuing loop.
  vm.reduced.matches = true;
  const d0 = draws;
  for (let i = 0; i < 5; i++) { vm.onSample(sample(30 + i * 0.1), fakeNow); runFrames(fakeNow + 100); }
  assert.equal(vm.chip.textContent, "Live · FDM truth");
  assert.ok(draws - d0 <= 5, `reduced motion draws per sample only (${draws - d0})`);
  // Hidden tab: no frames requested, but the outage is still detected for the label.
  vm.reduced.matches = false;
  document.hidden = true;
  vm.onSample(sample(40), fakeNow);
  runFrames(fakeNow + 4000);
  assert.equal(frames.filter(Boolean).length, 0);
  assert.equal(vm.phase, "waiting");
  document.hidden = false;
  // Frozen states share a phase; the label still follows held -> stale -> recorded.
  vm.onSample(sample(41, { m: 2 }), fakeNow); runFrames(fakeNow + 200);
  assert.equal(vm.chip.textContent, "Held · aircraft held for startup");
  vm.onSample(sample(41, { m: 3 }), fakeNow); runFrames(fakeNow + 200);
  assert.equal(vm.chip.textContent, "Frozen · data stale");
  vm.onSample(sample(41, { m: 4 }), fakeNow); runFrames(fakeNow + 200);
  assert.equal(vm.chip.textContent, "Recorded · last sample");
  assert.equal(frames.filter(Boolean).length, 0, "no frame loop for frozen states");
  results.scheduling = { drawsWhileWaitingTransition: drawsWhileWaiting };
}

console.log(JSON.stringify(results));
