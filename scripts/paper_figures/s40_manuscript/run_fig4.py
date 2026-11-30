"""Fig. 4 (manuscript s40). Usage: PAPER_FIG_REPO=<v1.0-manuscript checkout> PAPER_FIG_OUT=<dir> python3 run_fig4.py <screened_PT.csv from make_paper_figures.py>"""
import os,sys,json
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import unified as uf
from fig4_experiments_cr import draw_fig5_cr
import pandas as pd
t=pd.read_csv(sys.argv[1],encoding='utf-8-sig',low_memory=False); t=t.rename(columns={t.columns[0]:'SampleID'})
fig,px,st=draw_fig5_cr(t); fig.savefig(os.path.join(uf.OUTD,'Fig4_s40.pdf')); uf.save(fig,'Fig4_s40.png',px)
print(json.dumps(st['groups'],default=float)); print(st['experiments']['slope'],st['experiments']['se'])
