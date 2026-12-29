"""Check contract and pair identities using existing development data."""
import tempfile
from pathlib import Path
import pandas as pd
from calls09 import BASE, species_map
from fit09 import order, predict, lineage
from samovar.scores import resolve_consensus

assert order(pd.Series(dict(z=10,b=10,a=4)))==['b','z','a']
tree,_,_ = species_map()
assert lineage([0,561,562],tree)==562 and lineage([562,561,0],tree)==562
assert lineage([562,4932,0],tree)==lineage([0,0],tree)==0
calls = pd.DataFrame({'taxID_a_0':[0,562,561,562],'taxID_b_0':[0,0,562,562],'taxID_c_0':[0,0,0,4932]})
assert resolve_consensus(calls,list(calls)).taxID_consensus.astype(int).tolist()==[0,562,0,562]
keys = ['common-kraken2','common-metax','common-krakenuniq','common-bowtie2','common-blastn']
x = pd.concat({k:pd.read_csv(BASE/k/'decisions.csv.gz').set_index('seq').pred for k in keys},axis=1)
y = pd.read_csv(BASE/'dev-truth.csv').set_index('seq').true
with tempfile.TemporaryDirectory() as loc:
    y0 = y.iloc[:1500]
    z = predict(x.iloc[1500:2000],x.iloc[:1500],y0,tree,Path(loc)/'fit')
    assert z.index.equals(x.index[1500:2000]) and len(z)==500
print('Development contract check passed')
