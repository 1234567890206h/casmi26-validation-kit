# Plan 13 valkit: make the 0.514 pipeline run on the 250 enveda-np-examples molecules.
# Usage (first notebook cell):  %run /kaggle/input/<valkit>/patch_m2.py   (or patch_m0.py)
import os, sys, json, time
_t0 = time.time()
COMPDIR = '/kaggle/input/competitions/enveda-CASMI26-molecule-id-mass-spectra'
TRAIN = COMPDIR + '/train.parquet'
TEST = COMPDIR + '/test.parquet'
W = '/kaggle/working/valkit'
os.makedirs(W, exist_ok=True)
import pyarrow as pa, pyarrow.parquet as pq, pandas as pd

def _build(mask):
    tr = pq.read_table(TRAIN, filters=[('ingest_lib', '==', 'enveda-np-examples')]).to_pandas()
    keys = sorted(tr.inchikey14.unique())
    km = {k: f'v_{i:04d}' for i, k in enumerate(keys)}
    tr['molecule_id'] = tr.inchikey14.map(km)
    tr['spectrum_id'] = [f's_{i:06d}' for i in range(len(tr))]
    tschema = pq.ParquetFile(TEST).schema_arrow
    cols = [c for c in tschema.names if c in tr.columns]
    t = pa.Table.from_pandas(tr[cols], preserve_index=False)
    try:
        t = t.cast(pa.schema([tschema.field(c) for c in cols]))
    except Exception as e:
        print('[valkit] schema cast skipped:', repr(e)[:200])
    pq.write_table(t, W + '/test.parquet')
    tr[['molecule_id', 'inchikey14', 'normalized_smiles']].drop_duplicates('molecule_id').to_csv(W + '/truth.csv', index=False)
    json.dump(keys, open(W + '/keys.json', 'w'))
    SS = COMPDIR + '/sample_submission.csv'
    ss = pd.read_csv(SS, dtype=str, keep_default_na=False)
    fake = pd.DataFrame({c: [ss[c].iloc[0]] * len(keys) for c in ss.columns})
    fake['molecule_id'] = [km[k] for k in keys]
    fake.to_csv(W + '/sample_submission.csv', index=False)
    print('[valkit] sample_submission cols', list(ss.columns), 'fake rows', len(fake))
    redirect = {TEST: W + '/test.parquet', SS: W + '/sample_submission.csv'}
    if mask >= 2:
        # class-2-like: hide every training spectrum of the 250 structures (structures stay in pools)
        ks = pa.array(keys)
        pf = pq.ParquetFile(TRAIN)
        writer = None
        kept = dropped = 0
        for i in range(pf.num_row_groups):
            rg = pf.read_row_group(i)
            m = pa.compute.invert(pa.compute.is_in(rg.column('inchikey14'), value_set=ks))
            rg2 = rg.filter(m)
            kept += rg2.num_rows; dropped += rg.num_rows - rg2.num_rows
            if writer is None:
                writer = pq.ParquetWriter('/tmp/valkit_train.parquet', rg.schema)
            writer.write_table(rg2)
        writer.close()
        redirect[TRAIN] = '/tmp/valkit_train.parquet'
        print(f'[valkit] masked train: kept {kept} dropped {dropped}')
    json.dump(redirect, open(W + '/redirect.json', 'w'))
    print(f'[valkit] val molecules {len(keys)} spectra {len(tr)} mask {mask} built in {time.time()-_t0:.0f}s')

SITE = r'''
import os, json
if not os.environ.get('VALKIT_SITE_DONE'):
    try:
        _R = json.load(open('/kaggle/working/valkit/redirect.json'))
    except Exception:
        _R = {}
    def _map(p):
        try:
            s = os.fspath(p)
        except TypeError:
            return p
        return _R.get(s) or _R.get(os.path.realpath(s)) or p
    def _wrap(mod, name):
        f = getattr(mod, name, None)
        if f is None or getattr(f, '_valkit', False):
            return
        def g(path, *a, **k):
            return f(_map(path), *a, **k)
        g._valkit = True
        setattr(mod, name, g)
    if _R:
        try:
            import pyarrow.parquet as _pq
            for _n in ('read_table', 'read_schema', 'read_metadata'):
                _wrap(_pq, _n)
            _PF = _pq.ParquetFile
            if not getattr(_PF, '_valkit', False):
                class _VPF(_PF):
                    _valkit = True
                    def __init__(self, source, *a, **k):
                        super().__init__(_map(source), *a, **k)
                _pq.ParquetFile = _VPF
        except Exception as e:
            print('[valkit-site] pyarrow patch failed', repr(e))
        try:
            import pandas as _pd
            _wrap(_pd, 'read_parquet'); _wrap(_pd, 'read_csv')
        except Exception as e:
            print('[valkit-site] pandas patch failed', repr(e))
        try:
            import builtins as _b, io as _io
            _o = _io.open
            if not getattr(_o, '_valkit', False):
                def _open(file, *a, **k):
                    return _o(_map(file) if isinstance(file, (str, bytes, os.PathLike)) else file, *a, **k)
                _open._valkit = True
                _b.open = _open; _io.open = _open
        except Exception as e:
            print('[valkit-site] open patch failed', repr(e))
        try:
            import importlib.util as _iu
            if _iu.find_spec('polars') is not None:
                import polars as _pl
                _wrap(_pl, 'read_parquet'); _wrap(_pl, 'scan_parquet')
        except Exception as e:
            print('[valkit-site] polars patch failed', repr(e))
'''

def install(mask):
    if not os.path.exists(W + '/redirect.json'):
        _build(mask)
    sd = W + '/site'
    os.makedirs(sd, exist_ok=True)
    open(sd + '/sitecustomize.py', 'w').write(SITE)
    os.environ['PYTHONPATH'] = sd + (':' + os.environ['PYTHONPATH'] if os.environ.get('PYTHONPATH') else '')
    if sd not in sys.path:
        sys.path.insert(0, sd)
    exec(compile(SITE, 'valkit_site', 'exec'), {})
    try:
        import glob as _g
        for _f in _g.glob('/kaggle/input/**/*', recursive=True):
            if os.path.isfile(_f) and os.path.getsize(_f) < 8e6 and _f.endswith(('.ipynb', '.py', '.json', '.txt')):
                try:
                    _txt = open(_f, encoding='utf-8', errors='ignore').read()
                except Exception:
                    continue
                if 'def _e004_preflight' in _txt:
                    _k = _txt.index('def _e004_preflight')
                    print('[valkit-debug] e004 in', _f)
                    print(_txt[max(0, _k - 1500):_k + 2500].replace('\\n', '\n'))
                    break
    except Exception as _e:
        print('[valkit-debug] search failed', repr(_e))
    os.environ['KAGGLE_IS_COMPETITION_RERUN'] = '1'
    os.environ['VALKIT_MASK'] = str(mask)
    # self-test: the competition test path must now read the val file
    n = pd.read_parquet(TEST).molecule_id.nunique()
    print(f'[valkit] installed, mask {mask}, test molecules seen via redirect: {n}')
    assert n == 250, 'redirect failed'
    m = pd.read_csv(COMPDIR + '/sample_submission.csv').molecule_id.nunique()
    with open(TEST, 'rb') as fh:
        nb = len(fh.read())
    print(f'[valkit] sample_submission molecules via redirect: {m}; open(test) bytes {nb}')
