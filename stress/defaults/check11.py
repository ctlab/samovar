"""Exercise interaction of the frozen callers with the follow-up rules."""
import sys
import os
from pathlib import Path
import numpy as np
import pandas as pd
from samovar.paths import python_path
import samovar
from calibrate11 import names, train, select
from rank11 import variants
from profile11 import genome, lengths

assert Path(sys.executable).samefile(python_path())
assert Path(samovar.__file__).is_relative_to(Path.cwd())
x = pd.DataFrame({'a':[0,7,7,7],'b':[0,0,7,8],'c':[0,0,0,7],
                  'vote':[0,7,7,7],'rfc2':[1,1,1,1]})
out,states = variants(x,['a','b','c'],int)
assert states.tolist()==['none','single','agree','conflict']
assert out['switch'].tolist()==out.rank_switch.tolist()==[0,7,7,1]
ix = list(lengths)[:2]
scaled = genome(pd.Series({k:lengths[k] for k in ix}),'X')
assert np.allclose(scaled.N_X,.5)
z = Path(os.environ['z'])
x = pd.read_csv(z/'full/predictions.csv.gz',index_col='seq')[names].iloc[:2000]
truth = pd.read_csv(z/'sealed/truth.csv',index_col='seq').iloc[:2000]
calls,p,_,_ = train(x.iloc[:1300],truth.true.iloc[:1300],x.iloc[1600:],x.iloc[1300:1600])
assert len(calls)==700 and np.all((0<=p)&(p<=1))
toy = pd.concat([x]*4,ignore_index=True)
y = pd.concat([truth.assign(level=n) for n in [100,99,97,94]],ignore_index=True)
level,_,estimates = select(x,toy,y)
assert level==100 and estimates['calibrated'].between(0,1).all()
print('checks passed')
