# simple-riemann-zeta-function-approximation

Approximates the Riemann zeta function for real arguments greater than one using the Euler-Maclaurin summation formula.

```js
import { riemannZeta } from './src/index.js';

const value = riemannZeta(2);
console.log(value); // ~1.6449340668482264
```

## Why this library exists

The zeta function is defined by an infinite sum that converges painfully slowly near `s = 1`. Direct summation needs millions of terms to reach double precision there. Euler-Maclaurin summation replaces the tail of the sum with a closed-form integral plus a rapidly decreasing correction series, so a handful of terms suffices. The trade-off is that the correction series is asymptotic: adding more terms eventually makes the estimate worse, not better. The default of 12 correction terms and a cutoff of 16 is tuned for the range `1 < s < 100` and keeps the relative error near machine precision without needing a table of Bernoulli numbers large enough to overflow a double.

The exported names are:

- `riemannZeta(s, opts?)` — the main entry point.
- `eulerMaclaurinZeta(s, terms, n)` — the underlying summation, exposed for callers who want to control the truncation directly.
- `zetaTerms(s, terms, n)` — returns the partial sum, tail, correction terms, and total, which is useful when tuning the truncation for a particular `s`.

## The awkward edge

For `s` very close to 1 the integral term `n^(1-s)/(s-1)` dominates and the result is large but finite. The function throws a `RangeError` for `s <= 1` rather than returning `NaN` or `Infinity`, because the Euler-Maclaurin formula as written does not converge there and silently returning a wrong finite number would be worse than an explicit error. Floating-point cancellation in the correction terms also means the accuracy degrades for `s` below about `1.01`; that region is outside the intended domain.
