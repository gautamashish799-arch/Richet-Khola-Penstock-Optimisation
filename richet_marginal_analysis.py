import csv
from pathlib import Path
from richet_revised_model import run,candidate
rows=[]
f=run(); f.sort(key=lambda x:x['D_mm'])
for a,b in zip(f,f[1:]):
 m=b['steel_t']-a['steel_t']; n=b['joints']-a['joints']; p=1000*9.81*2.25*.87*(a['lower_loss_m']-b['lower_loss_m'])/1000; e=p*5
 rows.append(dict(step=f"{a['D_mm']}–{b['D_mm']}",steel_t=m,seams=n,power_kW=p,energy_MWh_year=e,energy_MWh_year_per_t=e/m))
with Path(__file__).with_name('Richet_marginal_results.csv').open('w',newline='') as f:
 w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
for r in rows:print(r)
