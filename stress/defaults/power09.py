"""Operating characteristics for strictly positive margins on independent blocks."""
from math import comb
from fractions import Fraction
from pathlib import Path
import os

import numpy as np
import pandas as pd
from scipy.stats import binom


def tail(n,k):
    return Fraction(sum(comb(n,i) for i in range(k,n+1)),2**n)


def holm(counts,n):
    ordered = sorted(counts,key=lambda k:(-counts[k],k))
    accept = {}
    keep = True
    for i,k in enumerate(ordered):
        keep = keep and (len(counts)-i)*tail(n,counts[k])<=Fraction(1,20)
        accept[k] = keep
    return accept


def study(out):
    rows = []
    for m in (2,4):
        for n in (4,8,12,16,20,24,28,32,36,40,44,48,52,56,60,64,80,96,120):
            cutoff = next((k for k in range(n+1) if m*tail(n,k)<=Fraction(1,20)),n+1)
            for p in (.5,.6,.7,.75,.8,.85,.9):
                prob = float(binom.sf(cutoff-1,n,p))
                rows.append(dict(contrasts=m,n=n,p=p,cutoff=cutoff,pass_one=prob,
                                 pass_both_lower=max(0.,2*prob-1.),training_pairs=100000*n))
    plan = pd.DataFrame(rows)
    plan.to_csv(out/'power.csv',index=False)
    print(plan[(plan.p==.8)&(plan.n.isin([16,24,32,40,48,64]))].round(5).to_string(index=False))
    rng = np.random.default_rng(42)
    rows = []
    for n in (24,32,40,48):
        for m in (2,4):
            cutoff = next(k for k in range(n+1) if m*tail(n,k)<=Fraction(1,20))
            for relation in ['identical','independent','opposite']:
                x = rng.binomial(n,.5,(100000,m))
                if relation=='identical':
                    x[:,1:] = x[:,:1]
                if relation=='opposite':
                    x[:,1::2] = n-x[:,::2]
                fwer = (x.max(axis=1)>=cutoff).mean()
                bound = float(m*tail(n,cutoff))
                assert bound<=.05 and fwer<bound+.004
                rows.append(dict(n=n,m=m,dependence=relation,fwer=fwer,bound=bound))
    pd.DataFrame(rows).to_csv(out/'null.csv',index=False)
    # Rare losses distinguish two null hypotheses. This is not a mean test.
    for p,gain,loss in [(.5,.12,-.1),(.95,.02,-.25),(.8,.03,-.02)]:
        print(p,'population mean',p*gain+(1-p)*loss)
    assert not any(holm(dict(a=4,b=4),4).values())
    assert holm(dict(a=8,b=6),8)==dict(a=True,b=False)


if __name__=='__main__':
    study(Path(os.environ['v']))
