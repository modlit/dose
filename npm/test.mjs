// Run with `npm test` after `npm run build`. Checks the wrapper against the same references as the
// Rust tests: drc's ryegrass fit, and its S.alba fits with and without shared plateaus.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { load } from './index.js';

const src = readFileSync(new URL('../src/testdata.rs', import.meta.url), 'utf8');
const data = (name) => JSON.parse(src.match(new RegExp(`${name}: \\[\\w+; \\d+\\] = (\\[[^\\]]*\\])`))[1]);
const close = (a, b, rel, msg) => assert.ok(Math.abs(a - b) <= rel * Math.max(Math.abs(b), 1e-12), `${msg}: ${a} vs ${b}`);
const dose = await load(process.env.DOSE_WASM && new URL(process.env.DOSE_WASM, `file://${process.cwd()}/`));

test('ryegrass matches drc', () => {
  const f = dose.fit({ x: data('RYEGRASS_CONC'), y: data('RYEGRASS_ROOTL') });
  const want = { bottom: 0.48140994, top: 7.79296233, logEC50: 0.48543111, hill: -2.98222865 };
  const se = { bottom: 0.20950605, top: 0.18973326, logEC50: 0.02639165, hill: 0.45842883 };
  for (const k in want) {
    close(f.curves[0].params[k].value, want[k], 1e-6, k);
    close(f.curves[0].params[k].se, se[k], 1e-4, `se ${k}`);
  }
  close(f.rss, 5.400214627771515, 1e-8, 'rss');
  assert.equal(f.df, 20);
  assert.ok(f.converged);
  assert.equal(f.curves[0].band.length, 100);
  const p = f.curves[0].params, mid = dose.curve(10 ** p.logEC50.value, Object.fromEntries(Object.entries(p).map(([k, v]) => [k, v.value])));
  close(mid, (p.bottom.value + p.top.value) / 2, 1e-9, 'curve at EC50');
});

test('S.alba: separate curves, shared plateaus, and the F test between them', () => {
  const d = { x: data('SALBA_DOSE'), y: data('SALBA_DRY'), group: data('SALBA_GROUP') };
  const sep = dose.fit(d);
  close(sep.curves[0].params.logEC50.value, 1.4663458017032096, 1e-5, 'bentazone logEC50');
  close(sep.curves[1].params.logEC50.value, 1.7927281, 1e-5, 'glyphosate logEC50');
  close(sep.rss, 3.810498238119365 + 4.537435672669468, 1e-8, 'rss');
  const sh = dose.fit(d, { shared: ['bottom', 'top'] });
  assert.equal(sh.df, 62);
  close(sh.curves[1].params.hill.value, -2.3854461359165366, 1e-5, 'glyphosate hill');
  const t = dose.compare(sep, sh);
  close(t.F, 0.5874449420236413, 1e-5, 'F');
  close(t.p, 0.5589096690666342, 1e-5, 'p');
});

test('fixing, the 5-parameter model and bad input', () => {
  const d = { x: data('RYEGRASS_CONC'), y: data('RYEGRASS_ROOTL') };
  assert.equal(dose.fit(d, { fixed: { bottom: 0 } }).curves[0].params.bottom.value, 0);
  assert.equal(dose.fit(d).curves[0].params.s.value, 1);
  assert.ok(dose.fit(d, { model: 5 }).freeParameters === 5);
  assert.equal(dose.fit({ x: [1, 2, 3], y: [1, 2, 3] }), null);
  assert.throws(() => dose.fit({ x: [1, 2], y: [1] }), RangeError);
  assert.throws(() => dose.fit(d, { shared: ['slope'] }), RangeError);
});
