#!/usr/bin/env python3
from pathlib import Path
import csv
import matplotlib.pyplot as plt
D=Path(__file__).resolve().parent
r=list(csv.DictReader(open(D/'comparison.csv')))
fig,ax=plt.subplots(figsize=(8,5.2))
for label,column,marker in [('Leading', 'relative_error_leading','o'),('Leading + A p²ln p', 'relative_error_A','s'),('Leading + A + B', 'relative_error_AB','^')]:
    xs=[];ys=[]
    for a in r:
        x=float(a['p0']);y=float(a[column])
        if y>5e-14 and x<0.2:
            xs.append(x);ys.append(y)
    ax.loglog(xs,ys,linestyle='none',marker=marker,markersize=5,label=label,alpha=0.9)
ax.set_xlabel('Leading decay momentum p₀')
ax.set_ylabel('Relative error in p')
ax.grid(True,which='both',alpha=.23)
ax.legend()
fig.tight_layout()
fig.savefig(D/'error_comparison.png',dpi=170)
print(D/'error_comparison.png')
