import test from 'node:test';
import assert from 'node:assert/strict';
import { riemannZeta, eulerMaclaurinZeta, zetaTerms } from '../src/index.js';

const EPS = 1e-12;

function approx(got, want, eps = EPS) {
  assert.ok(Math.abs(got - want) < eps, `expected ${got} to be within ${eps} of ${want}`);
}

test('zeta(2) is pi^2/6', () => {
  approx(riemannZeta(2), Math.PI * Math.PI / 6, 1e-10);
});

test('zeta(3) is Apery constant', () => {
  approx(riemannZeta(3), 1.2020569031595942, 1e-10);
});

test('zeta(4) is pi^4/90', () => {
  approx(riemannZeta(4), Math.pow(Math.PI, 4) / 90, 1e-10);
});

test('zeta(10) is close to 1', () => {
  approx(riemannZeta(10), 1.000994575127818, 1e-10);
});

test('large s approaches 1', () => {
  approx(riemannZeta(50), 1.0000000000000009, 1e-10);
});

test('s just above 1 is large', () => {
  const v = riemannZeta(1.1);
  assert.ok(v > 10, `expected large value, got ${v}`);
  approx(v, 10.584448464950809, 1e-6);
});

test('terms and n options are respected', () => {
  const a = riemannZeta(2, { terms: 4, n: 8 });
  const b = riemannZeta(2, { terms: 8, n: 16 });
  assert.ok(Math.abs(a - b) < 1e-6);
});

test('eulerMaclaurinZeta matches riemannZeta defaults', () => {
  approx(eulerMaclaurinZeta(2, 12, 16), riemannZeta(2), 1e-14);
});

test('zetaTerms returns consistent total', () => {
  const t = zetaTerms(3, 12, 16);
  const sum = t.partial + t.tail + t.correction.reduce((a, b) => a + b, 0);
  approx(t.total, sum, 1e-14);
  approx(t.total, riemannZeta(3), 1e-12);
});

test('rejects s <= 1', () => {
  assert.throws(() => riemannZeta(1), RangeError);
  assert.throws(() => riemannZeta(0.5), RangeError);
  assert.throws(() => riemannZeta(-1), RangeError);
});

test('rejects non-finite s', () => {
  assert.throws(() => riemannZeta(NaN), TypeError);
  assert.throws(() => riemannZeta(Infinity), TypeError);
});

test('rejects bad terms and n', () => {
  assert.throws(() => riemannZeta(2, { terms: -1 }), RangeError);
  assert.throws(() => riemannZeta(2, { terms: 1.5 }), RangeError);
  assert.throws(() => riemannZeta(2, { n: 0 }), RangeError);
  assert.throws(() => riemannZeta(2, { n: 2.5 }), RangeError);
});

test('zero correction terms still gives a usable estimate', () => {
  const v = riemannZeta(2, { terms: 0, n: 32 });
  approx(v, Math.PI * Math.PI / 6, 1e-4);
});
