# Plan 13 valkit scorer: MRR@25 of /kaggle/working/submission.csv against the 250 np-example truths.
import pandas as pd, json, os
from rdkit import Chem, RDLogger
RDLogger.DisableLog('rdApp.*')
W = '/kaggle/working/valkit'
truth = pd.read_csv(W + '/truth.csv')
sub = pd.read_csv('/kaggle/working/submission.csv', dtype=str, keep_default_na=False)
sm = dict(zip(sub.molecule_id, sub.smiles))
def ik14(s):
    try:
        m = Chem.MolFromSmiles(s)
        return Chem.MolToInchiKey(m)[:14] if m is not None else None
    except Exception:
        return None
rr, rows = [], []
for mid, key in zip(truth.molecule_id, truth.inchikey14):
    cands = [c for c in sm.get(mid, '').split(';') if c][:25]
    rank = 0
    for i, c in enumerate(cands, 1):
        if ik14(c) == key:
            rank = i; break
    rr.append(1.0 / rank if rank else 0.0)
    rows.append((mid, key, rank, len(cands)))
mrr = sum(rr) / len(rr)
ranks = [r[2] for r in rows]
res = dict(mask=os.environ.get('VALKIT_MASK'), molecules=len(rr), mrr25=round(mrr, 4),
           top1=sum(r == 1 for r in ranks), top5=sum(0 < r <= 5 for r in ranks),
           top25=sum(r > 0 for r in ranks), missing=sum(1 for r in rows if r[3] == 0))
pd.DataFrame(rows, columns=['molecule_id', 'inchikey14', 'rank', 'n_cands']).to_csv('/kaggle/working/val_ranks.csv', index=False)
json.dump(res, open('/kaggle/working/val_score.json', 'w'))
print('VALKIT SCORE', json.dumps(res))
