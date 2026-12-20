"""Description written after both runs (not part of the frozen rules)."""
import numpy as np, pandas as pd
pd.set_option("display.width",220,"display.max_columns",30,"display.max_rows",200,"display.float_format","{:.3f}".format)
t=pd.read_csv("run02_ground/summary.csv"); s=pd.read_csv("run02_ground/season_means.csv")
v=t[t.ref=="VUT_REF"]
print(v.groupby("kind")[["mean_CB","mean_XB","mean_CX","mean_CB_without","ne3_B","ne3_CB"]].agg(["min","median","max"]).T.unstack().to_string())
print(t.assign(neg=t.mean_CB<0,cneg=t.mean_CX<0,xneg=t.mean_XB<0).groupby(["ref","kind"])[["neg","cneg","xneg","claim1","claim2"]].sum())
print("claims jointly both refs"); print(t.groupby(["kind","config"])[["claim1","claim2"]].all().groupby("kind").agg(["sum","size"]))
t["effect"]=t.mean_CB-t.mean_CB_without
print("mean |C-B| larger with than without Ne3-2013:", (t.mean_CB.abs()>t.mean_CB_without.abs()).groupby([t.ref,t.kind]).mean())
# neighbour share in peak months and C-B at Ne3-2013
sh=pd.read_csv("shares_ground.csv.gz"); q=sh[(sh.season=="US-Ne3-2013")&sh.month.between(6,9)]
home=q[q.config==0].groupby(["grow","gcol"]).share.mean().idxmax(); print("home",home)
p=q.assign(h=(q.grow==home[0])&(q.gcol==home[1]))
h=p[p.h].groupby(["config","month"]).share.sum().unstack().fillna(0); 
sm=s[(s.season=="US-Ne3-2013")&(s.ref=="VUT_REF")].set_index("config")
o=sm[["B","B10","C","CB","XB"]].join((1-h.mean(axis=1)).rename("neighbour_mean")).join((1-h).max(axis=1).rename("neighbour_max")).join(v.set_index("config")[["kind","dx_US-Ne3","dy_US-Ne3","mean_CB","mean_CB_without"]])
print(o.sort_values("neighbour_mean").to_string()); print("spearman C RMSE vs neighbour share",o.C.corr(o.neighbour_mean,method="spearman"), "CB",o.CB.corr(o.neighbour_mean,method="spearman"))
o.to_csv("run02_ground/ne3_2013_neighbour.csv")
print(s[s.ref=="VUT_REF"].groupby("season").CB.agg(["min","median","max"]))
for k in ("common_25","common_50","common_100","random"):
    c=v[v.kind==k].config; print(k); print(s[(s.ref=="VUT_REF")&s.config.isin(c)].groupby("season")[["CB"]].agg(["min","max"]).T.to_string())
