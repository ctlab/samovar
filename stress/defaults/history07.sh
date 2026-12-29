#!/bin/bash
set -eu
export PYTHONPATH=$p/src
python -u - <<'PY'
import os
from pathlib import Path
import pandas as pd
from samovar.reprofiling import train_models
from samovar.reprofilers import profile_tables_with_model
from samovar.feature_importance import extract_native_importance
w=Path(os.environ['w'])
rows=[]
for i in [0,5,39,71]:
 d=w/f'grid-{i}'
 train=pd.read_csv(d/'cat.csv.gz')
 test=pd.read_csv(d/'eval.csv.gz')
 y=test.pop('true')
 model,_,_,cols=train_models(train,methods='random_forest',random_state=42,n_jobs=1,gpu=False)
 assert 'true' not in cols
 pred=profile_tables_with_model({'panel':test.assign(seq=test.index.astype(str))},model)['panel_reprofiled']
 fi,kind=extract_native_importance(model,list(cols))
 rows.append(dict(cell=i,accuracy=(pred.taxid_SAMOVAR.astype(int)==y).mean(),trees=model.n_estimators,kind=kind))
print(rows)
pd.DataFrame(rows).to_csv(w/'legacy.csv',index=False)
PY
