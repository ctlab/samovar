"""Control totals for all released runs."""
import os
from pathlib import Path
import pandas as pd
h = Path(os.environ["h"])
for group in ['cal','fresh']:
    if not (h/f'{group}-profiles.csv').exists():
        continue
    for name in ['confidence','profiles','fragments','ranks']:
        df = pd.read_csv(h/f'{group}-{name}.csv')
        if name=='confidence':
            print(df.groupby('model')[['brier','ece','accuracy','mean']].mean())
            print(df.groupby('model')[['n','changed']].sum())
        if name=='profiles':
            print(df[df.truth=='realized'].groupby('tool')[['f1','r2','fp','unassigned']].mean().round(5))
        if name=='fragments':
            print(df.groupby('tool')[['correct','wrong','unresolved']].sum())
        if name=='ranks':
            print(df.groupby('rule')[['agreement','tied','regret','delta','tau']].mean().round(5))
            t = df[df.rule=='calibrated']
            print(t.groupby(['selected','level']).size())
            print(t[~t.tied][['sample','level','selected','leader','regret','gap']])
for group in ['host','drop']:
    if not (h/f'{group}-scores.csv').exists():
        continue
    df = pd.read_csv(h/f'{group}-scores.csv')
    s = df[df['rank']=='species']
    print(s.groupby(['scope','tool'])[['tp','vp','fp','fn']].sum())
    if group=='drop':
        print(pd.read_csv(h/'allocation.csv').sum(numeric_only=True))
