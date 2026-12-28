// Pure helpers of the Fly instrument column and tables. Usage: node fly_panels.test.mjs DIR
// (DIR holds fly_instruments.mjs and fly_tables.mjs, copies of the .js components).
import assert from "node:assert/strict";
import { pathToFileURL } from "node:url";
import { join } from "node:path";

const dir = process.argv[2];
const { formatValue, TrendBuffer } = await import(pathToFileURL(join(dir, "fly_instruments.mjs")));
const { motorCells, surfacePosition, fixed, expandPayload } = await import(pathToFileURL(join(dir, "fly_tables.mjs")));
import { readFileSync, existsSync } from "node:fs";

// Formatting: dashes for missing values, never "-0.00".
assert.equal(formatValue(null, 2), "—");
assert.equal(formatValue(NaN, 1), "—");
assert.equal(formatValue(-0.001, 2), "0.00");
assert.equal(formatValue(12.345, 1), "12.3");
assert.equal(fixed(undefined, 1), "—");

// Trend buffer: bounded to the last 10 s, strictly increasing, gaps and missing values break the line.
const trend = new TrendBuffer();
for (let i = 0; i <= 200; i++) trend.push([i * 0.1, 20 + i * 0.01, 80, 359 + i * 0.05, 0]);
assert.ok(trend.rows[0][0] >= trend.rows.at(-1)[0] - 10 - 1e-9, "older than 10 s dropped");
assert.ok(trend.rows.length <= 101);
trend.push([trend.rows.at(-1)[0], 99, 99, 99, 99]);   // same instant: ignored
assert.notEqual(trend.rows.at(-1)[1], 99);
const tas = trend.path(1);
assert.ok(tas.startsWith("M") && !tas.includes("NaN"));
// Heading across 360° stays one continuous line (no jump of ~360° in y).
const hdgYs = trend.path(3).match(/[ML][\d.]+ (-?[\d.]+)/g).map((s) => Number(s.split(" ")[1]));
assert.ok(Math.max(...hdgYs.slice(1).map((y, i) => Math.abs(y - hdgYs[i]))) < 10, "heading unwrapped");
const gappy = new TrendBuffer();
[[0, 1], [0.1, 2], [0.2, null], [0.3, 4], [3.5, 5], [3.6, 6]].forEach(([t, v]) => gappy.push([t, v, 0, 0, 0]));
assert.equal((gappy.path(1).match(/M/g) || []).length, 3, "missing value and 3 s gap each start a new segment");
const one = new TrendBuffer();
one.push([0, 1, 1, 1, 1]);
assert.equal(one.path(1), null, "one point draws nothing");
const back = new TrendBuffer();
back.push([5, 1, 1, 1, 1]); back.push([6, 1, 1, 1, 1]); back.push([2, 1, 1, 1, 1]);
assert.equal(back.rows.length, 1, "time going backwards restarts the buffer");

// Motor rows: requested vs delivered, no signal, absent and unavailable values are distinct.
assert.deepEqual(motorCells({ state: "output", cmd: 64.4, out: 64.4, pwm: 1640, thrust: 53.71, rpm: 3797.6 }),
  { command: "64%", bar: 64.4, requested: null, pwm: "1640", thrust: "53.7 N", rpm: "3798", state: "output" });
const failed = motorCells({ state: "failed", cmd: 60, out: 0, pwm: 0, thrust: null, rpm: null });
assert.equal(failed.command, "60% → 0%"); assert.equal(failed.bar, 0); assert.equal(failed.requested, 60);
assert.equal(failed.pwm, "No signal"); assert.equal(failed.thrust, "—");
assert.equal(motorCells({ state: "absent" }).command, "Not installed");
const unknown = motorCells({ state: "unavailable", cmd: null, out: null, pwm: null });
assert.equal(unknown.command, "—"); assert.equal(unknown.bar, null); assert.equal(unknown.pwm, "—");

// Signed surface scale: neutral at 50 %, clamped at the ends, beyond the travel marked.
assert.equal(surfacePosition(0, 30).left, 50);
assert.equal(surfacePosition(-15, 30).left, 25);
assert.deepEqual(surfacePosition(35, 30), { left: 100, beyond: true });
assert.equal(surfacePosition(null, 30), null);

// The compact payload decodes to the adapter's rows.
if (existsSync(join(dir, "payload.json"))) {
  const { payload, expected } = JSON.parse(readFileSync(join(dir, "payload.json"), "utf8"));
  const decoded = expandPayload(payload);
  assert.deepEqual(decoded.lift.map((m) => [m.label, m.state, m.cmd, m.out, m.pwm]),
    expected.lift.map((m) => [m.label, m.state, m.cmd, m.out, m.pwm]));
  assert.deepEqual([decoded.pusher.state, decoded.pusher.cmd, decoded.pusher.pwm],
    [expected.pusher.state, expected.pusher.cmd, expected.pusher.pwm]);
  assert.deepEqual(decoded.surfaces.map((s) => [s.label, s.deg, s.beyond, s.measured, s.flag, s.reconstructed]),
    expected.surfaces.map((s) => [s.label, s.deg, s.beyond, s.measured, s.flag, s.reconstructed]));
  assert.equal(decoded.liftAbsent, expected.liftAbsent);
}
assert.equal(expandPayload(null).lift.length, 0);

console.log(JSON.stringify({ ok: true }));
