# Reference values for the dose engine's tests

- `load.py` extracts the ryegrass, S.alba and spinach datasets from the drc package source (`drc_4.0-0.tar.gz` from CRAN, unpacked into `data/`) into `datasets.json`.
- `ref.py` fits them with SciPy's least squares, using the same model as the engine, and writes `reference.json`. The numbers in `src/lib.rs`'s tests come from that file. They match drc's published fits (ryegrass LL.4: b 2.982, c 0.481, d 7.793, e 3.058).

Run with: `uv run --with scipy --with numpy python ref.py` (and `--with pyreadr --with pandas` for `load.py`).

The page is assembled from `../page/page.html` by substituting `/*EXAMPLES*/` with the contents of `../page/examples.json`.
