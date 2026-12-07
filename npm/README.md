# @modlit/dose

Dose-response curve fitting in WebAssembly: four- and five-parameter logistic models fitted by least squares, with standard errors, 95% confidence intervals and bands, parameters shared across curves, and the F test for whether curves differ. It reproduces the R package [drc](https://github.com/DoseResponse/drc)'s published ryegrass fit to every printed digit.

It is the engine behind [modlit.io/dose](https://modlit.io/dose/). No dependencies; the engine is about 70 KB.

```js
import { load } from '@modlit/dose';

const dose = await load();
// ryegrass root length (cm) against ferulic acid (mM): the means of drc's ryegrass data
const fit = dose.fit({ x: [0, 0.94, 1.88, 3.75, 7.5, 15, 30], y: [7.75, 7.67, 6.41, 3.01, 1.03, 0.68, 0.30] });
const ec50 = 10 ** fit.curves[0].params.logEC50.value;
```

The model is the one GraphPad Prism uses, with dose x:

    y = bottom + (top - bottom) / (1 + 10^((logXb - log10 x) * hill))^s
    logXb = logEC50 + log10(2^(1/s) - 1) / hill

With `model: 4` (the default) s is 1 and this is drc's LL.4. Pass `group` to fit several curves at once, `shared: ['bottom', 'top']` to give them common plateaus, and `dose.compare(separate, shared)` for the F test.

`load()` fetches `dose.wasm` from next to `index.js`. If your bundler moves it, pass its URL or bytes: `load(new URL('@modlit/dose/dose.wasm', import.meta.url))`.

MIT licence. Source: [github.com/modlit/dose](https://github.com/modlit/dose).
