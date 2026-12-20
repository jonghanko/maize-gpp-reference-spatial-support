"""More description after the result: seed noise, window loss, neighbour-share groups."""
import pandas as pd, numpy as np
d=pd.read_parquet("run02_ground/scores.parquet"); t=pd.read_csv("run02_ground/summary.csv")
w=d[d.deleted=="none"].pivot_table(index=["config","ref","seed","season"],columns="arm",values="rmse")
m=(w.C-w.B).groupby(level=[0,1,2]).mean(); print("seed SD of mean C-B, median/max over configs",m.groupby(level=[0,1]).std().median(),m.groupby(level=[0,1]).std().max())
sg=m.groupby(level=[0,1]).agg(["min","max","mean"]); k=t[t.ref=="VUT_REF"].set_index("config").kind
for r in ("VUT_REF","CUT_REF"):
    q=sg.xs(r,level=1).join(k); q["all_neg"]=q["max"]<0; q["all_pos"]=q["min"]>0
    print(r,q.groupby("kind")[["all_neg","all_pos"]].sum().to_dict())
    print(t[t.ref==r].groupby("kind").mean_CB.agg(["min","max"]).round(3).to_dict("index"), t[t.ref==r].groupby("kind").ne3_CB.agg(["min","max"]).round(3).to_dict("index"))
lo=t[t.max_share_outside<=0.01].groupby(["kind","config"])[["claim1","claim2"]].all().groupby("kind").agg(["sum","size"]); print(lo)
o=pd.read_csv("run02_ground/ne3_2013_neighbour.csv")
o["g"]=pd.cut(o.neighbour_mean,[-1,.005,.012,.1,.5,1.01],right=False); g=o.groupby("g",observed=True); print(g.size()); print(g[["B","B10","C","CB"]].agg(["min","max"]).round(2).to_string())
near=o[o.kind.isin(["common_25","common_50"])]; print("<=50m",near[["B","B10","C","CB"]].agg(["min","max"]))
n=t[t.kind.isin(["common_25","common_50"])&(t.ref=="VUT_REF")]; print(n[["kind","dx_US-Ne3","dy_US-Ne3","mean_CB","mean_XB","mean_CX","mean_CB_without","ne3_CB"]].round(2).to_string())
a=pd.read_csv("run01/summary.csv");print(a.groupby(["kind","config"])[["claim1","claim2"]].all().groupby("kind").sum())
