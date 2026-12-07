const DEFAULT_TERMS = 12;
const DEFAULT_EPS = 1e-15;

/**
 * Compute the Riemann zeta function for real s > 1 using Euler-Maclaurin summation.
 *
 * The Euler-Maclaurin formula rewrites the infinite sum as a finite sum plus
 * an integral and a correction series. For s > 1 the correction series converges
 * quickly, so truncating after a modest number of terms gives near double precision.
 *
 * We use the standard form:
 *
 *   zeta(s) = sum_{k=1}^{N-1} k^-s + N^(1-s)/(s-1) + 0.5 * N^-s
 *             + sum_{m=1}^{M} B_{2m}/(2m)! * (s)_{2m-1} * N^(-s-2m+1)
 *
 * where (s)_{2m-1} is the rising factorial s(s+1)...(s+2m-2).
 *
 * @param {number} s real argument, must be > 1
 * @param {object} [opts]
 * @param {number} [opts.terms] number of Bernoulli correction terms (default 12)
 * @param {number} [opts.n] cutoff N (default 16)
 * @returns {number} approximation of zeta(s)
 */
export function riemannZeta(s, opts = {}) {
  const terms = opts.terms === undefined ? DEFAULT_TERMS : opts.terms;
  const n = opts.n === undefined ? 16 : opts.n;
  return eulerMaclaurinZeta(s, terms, n);
}

/**
 * Low-level Euler-Maclaurin implementation.
 *
 * @param {number} s real argument, must be > 1
 * @param {number} terms number of Bernoulli correction terms
 * @param {number} n cutoff N
 * @returns {number}
 */
export function eulerMaclaurinZeta(s, terms, n) {
  if (typeof s !== 'number' || Number.isNaN(s) || !Number.isFinite(s)) {
    throw new TypeError('s must be a finite number');
  }
  if (s <= 1) {
    throw new RangeError('s must be greater than 1');
  }
  if (!Number.isInteger(terms) || terms < 0) {
    throw new RangeError('terms must be a non-negative integer');
  }
  if (!Number.isInteger(n) || n < 1) {
    throw new RangeError('n must be a positive integer');
  }

  let sum = 0;
  for (let k = 1; k < n; k++) {
    sum += Math.pow(k, -s);
  }

  const nPow = Math.pow(n, -s);
  sum += Math.pow(n, 1 - s) / (s - 1);
  sum += 0.5 * nPow;

  // Bernoulli numbers B_2, B_4, ... B_{2*terms}
  const bernoulli = bernoulliNumbers(terms);
  let rising = s;
  let nFactor = nPow / n;
  for (let m = 1; m <= terms; m++) {
    const b = bernoulli[m - 1];
    const coeff = b / factorial(2 * m);
    // (s)_{2m-1} = s (s+1) ... (s+2m-2)
    if (m > 1) {
      rising *= (s + 2 * m - 3) * (s + 2 * m - 2);
    }
    sum += coeff * rising * nFactor;
    nFactor /= n * n;
  }

  return sum;
}

/**
 * Return the first `count` Bernoulli numbers B_2, B_4, ..., B_{2*count}.
 * Values are computed with the Akiyama-Tanigawa algorithm, which is
 * straightforward and accurate enough for the small count we need here.
 *
 * @param {number} count
 * @returns {number[]}
 */
function bernoulliNumbers(count) {
  if (count <= 0) return [];
  const a = [];
  const out = [];
  for (let m = 0; m <= 2 * count; m++) {
    a[m] = 1 / (m + 1);
    for (let j = m; j >= 1; j--) {
      a[j - 1] = j * (a[j - 1] - a[j]);
    }
    if (m >= 1 && m % 2 === 0) {
      out.push(a[0]);
    }
  }
  return out;
}

function factorial(n) {
  let r = 1;
  for (let i = 2; i <= n; i++) r *= i;
  return r;
}

/**
 * Compute the individual terms of the Euler-Maclaurin expansion.
 * Useful for diagnostics and for verifying convergence behaviour.
 *
 * @param {number} s real argument, must be > 1
 * @param {number} terms number of correction terms
 * @param {number} n cutoff
 * @returns {{partial: number, tail: number, correction: number[], total: number}}
 */
export function zetaTerms(s, terms, n) {
  if (typeof s !== 'number' || Number.isNaN(s) || !Number.isFinite(s)) {
    throw new TypeError('s must be a finite number');
  }
  if (s <= 1) {
    throw new RangeError('s must be greater than 1');
  }
  if (!Number.isInteger(terms) || terms < 0) {
    throw new RangeError('terms must be a non-negative integer');
  }
  if (!Number.isInteger(n) || n < 1) {
    throw new RangeError('n must be a positive integer');
  }

  let partial = 0;
  for (let k = 1; k < n; k++) {
    partial += Math.pow(k, -s);
  }

  const nPow = Math.pow(n, -s);
  const tail = Math.pow(n, 1 - s) / (s - 1) + 0.5 * nPow;

  const bernoulli = bernoulliNumbers(terms);
  const correction = [];
  let rising = s;
  let nFactor = nPow / n;
  for (let m = 1; m <= terms; m++) {
    const b = bernoulli[m - 1];
    const coeff = b / factorial(2 * m);
    if (m > 1) {
      rising *= (s + 2 * m - 3) * (s + 2 * m - 2);
    }
    const c = coeff * rising * nFactor;
    correction.push(c);
    nFactor /= n * n;
  }

  const total = partial + tail + correction.reduce((a, b) => a + b, 0);
  return { partial, tail, correction, total };
}
