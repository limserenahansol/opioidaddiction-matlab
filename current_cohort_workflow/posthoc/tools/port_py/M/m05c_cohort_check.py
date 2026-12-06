# PORT 2026-12-02 (agent M): NEW helper. How well do the day-level decoder features tell the two cohorts apart
# (rig / protocol differences)? Same stacking model, 22-fold LOMO, task = cohort; raw vs cohort-z; with / without During.
import sys, warnings
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np, pandas as pd
from sklearn.preprocessing import LabelEncoder
import m05_mv_lib as L
import m_common as C
warnings.filterwarnings("ignore")
prev, new, pool, _ = L.load_both()
rows = []
for prep in ("raw", "cohortz"):
    X, mk, g, per, days, fn = L.build_features(pool)
    coh = pool.cohort.values.astype(str)
    if prep == "cohortz":
        X = L.cohort_z(X, fn, coh)
    for v in ("all", "no_shortcuts"):
        cols = L.variant_cols(fn, v, "group")
        y = LabelEncoder().fit(["new", "prev"]).transform(coh)
        pma, acc, yp, pr = L.lomo_job(X[:, cols], y, np.asarray(mk).astype(str))
        rows.append(dict(prep=prep, variant=v, task="cohort (prev vs new)", per_mouse_acc=pma, accuracy=acc))
        print(prep, v, round(pma, 3), flush=True)
pd.DataFrame(rows).to_csv(C.OUT / "C02_multivariate" / "pooled_LOMO_cohort_decodability.csv", index=False)
