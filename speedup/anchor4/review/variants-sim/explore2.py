import sys, statistics as st
from planner import *
from explore1 import load_results
for bits in (512,1024,2048,4096):
    recs=load_structure(bits); res=load_results(bits); plans=load_plans(os.path.join(HERE,f"plans_{bits}.txt"))
    cfg=Cfg()
    rows=[]
    for rec,r,ln in zip(recs,res,plans):
        P=make_plan(rec,cfg)
        mul=int(ln['mul']); sqr=int(ln['sqr']); redc=int(ln['redc']); dlp=int(ln['dlp'])
        rows.append((rec,r,P,mul,sqr,redc,dlp))
    # MR op counts: estimate from scalar rounds? use formula: w window
    w = 4 if bits<=128 else 5 if bits<=400 else 6 if bits<=1200 else 7 if bits<=3500 else 8
    mr_mul = bits/(w+1) + 2**(w-1); mr_sqr = bits
    print(f"== {bits}: MR ~ {mr_sqr} sqr + {mr_mul:.0f} mul")
    for rho in (0.70,0.77,0.85):
        mr = rho*mr_sqr + mr_mul
        res_by={}
        for rec,r,P,mul,sqr,redc,dlp in rows:
            u=(mul+rho*sqr)/mr
            cl = 'c=-1' if rec['c']==-1 else 'c=2' if rec['c']==2 else 'c>=3'
            key=("fb" if P.fallback else ["scalar","ring","s+t"][P.chain], cl)
            res_by.setdefault(key,[]).append((r['units'],u))
        print(f"  rho={rho}: MR={mr:.0f} M  ({mr/bits:.3f}*bits)")
        for key in sorted(res_by):
            g=res_by[key]
            print(f"     {key}: n={len(g):3d} measured {st.mean(x[0] for x in g):6.2f}  opcount-units {st.mean(x[1] for x in g):6.2f}  ratio {st.mean(x[0] for x in g)/st.mean(x[1] for x in g):.3f}")
