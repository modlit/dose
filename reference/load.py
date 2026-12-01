import pyreadr, sys, json
out = {}
for n in ['ryegrass','S.alba','spinach']:
    r = pyreadr.read_r(f'data/drc/data/{n}.rda'); df = list(r.values())[0]
    print(n, df.shape, list(df.columns)); print(df.head(3).to_string())
    out[n] = {c: (df[c].astype(str).tolist() if df[c].dtype == object or str(df[c].dtype)=='category' else df[c].tolist()) for c in df.columns}
json.dump(out, open('datasets.json','w'))
