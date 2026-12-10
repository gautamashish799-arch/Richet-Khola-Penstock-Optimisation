import math,csv,itertools
from pathlib import Path
Q=2.25; L=569; rho=7850; g=9.81

def mu(d,t): return rho*math.pi*t*(d+t)
def loss(d,l,e=.000045):
 v=4*Q/(math.pi*d*d); re=v*d/1e-6; return .25/math.log10(e/(3.7*d)+5.74/re**.9)**2*l/d*v*v/(2*g)
def wave(d,t): return math.sqrt(2.2e6/(1+2.2e9*d/(200e9*t)))
def candidate(mm,p,cap,ceiling,zoned,eff=1,ratio=math.inf,reserve=0,closure=0,tmax=45,rough=.000045,profile="proportional"):
 d=mm/1000; n=4 if zoned else 1; z=L/n; v=4*Q/(math.pi*d*d); h=loss(d,L,rough); upper=loss(1.2,604,rough)
 if h+upper+reserve>6.85:return
 ts=[]; ps=[]
 for i in range(1,n+1):
  for t in range(6,tmax+1):
   pressure=(p*i/n if profile=="proportional" else 2.59965*i/n+p-2.59965) if not closure else 2.59965*i/n+1000*v*min(wave(d,t/1000),2*1173/closure)/1e6
   if t+1e-9>=max(1+pressure*mm/(300*eff),mm/ratio):break
  else:return
  ts.append(t);ps.append(pressure)
 lengths=[min(ceiling,(cap-150)/mu(d,t/1000)) for t in ts]; mass=sum(mu(d,t/1000)*z for t in ts)/1000
 joints=sum(math.ceil(z/x-1e-10) for x in lengths)-1
 return dict(profile=profile,D_mm=mm,pressure_MPa=p,capacity_kg=cap,ceiling_m=ceiling,zoned=zoned,eff=eff,ratio=ratio,reserve_m=reserve,closure_s=closure,tmax_mm=tmax,roughness_m=rough,walls_mm=';'.join(map(str,ts)),zone_pressures_MPa=';'.join(f'{x:.5f}' for x in ps),lengths_m=';'.join(f'{x:.5f}' for x in lengths),lower_loss_m=h,total_loss_m=h+upper,steel_t=mass,joints=joints,power_loss_kW=19.203075*(h+upper))
def front(rows):
 k=['lower_loss_m','steel_t','joints'];return [a for a in rows if not any(all(b[x]<=a[x] for x in k) and any(b[x]<a[x] for x in k) for b in rows)]
def run(p=3.5,cap=4800,ceiling=16,zoned=False,**kw):return front([r for mm in range(800,1401,50) if (r:=candidate(mm,p,cap,ceiling,zoned,**kw))])
def main():
 rows=[]
 for p,cap,c,z,e,r in itertools.product([2.6,3.5,4.5,5.5,6.04,7],[3000,4800,7000,math.inf],[12,16,20],[False,True],[1,.85],[math.inf,120]):rows+=run(p,cap,c,z,eff=e,ratio=r)
 for p,c in itertools.product([2.6,3.5,4.5,5.5,6.04,7],[12,16,20]):rows+=run(p,4800,c,True,profile="uniform_surge")
 for cl,rsv,rough,z in itertools.product([2,5,10],[0,1,2,3],[.000045,.0005,.001],[False,True]):rows+=run(zoned=z,closure=cl,reserve=rsv,rough=rough,eff=.85,ratio=120)
 with (Path(__file__).parent/'Richet_revised_results.csv').open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
 assert abs(loss(1,569)+loss(1.2,604)-3.875574)<1e-5
 assert abs(mu(1,.018)*4.02+150-1966.6)<2
 assert all(a['joints']==35 for a in run(cap=math.inf))
 assert wave(1,.006)<wave(1,.024)
 assert run(6.04,tmax=45)==[dict(a,tmax_mm=45) for a in run(6.04,tmax=35)]
 print(len(rows),'rows; five tests passed')
if __name__=='__main__':main()
