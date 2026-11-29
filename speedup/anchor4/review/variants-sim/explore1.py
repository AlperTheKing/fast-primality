import sys, statistics as st
from planner import *
def load_results(bits):
    rows=[]
    for l in open(os.path.join(HERE,"..","..","results",f"random_{bits}_k128.txt")):
        if l.startswith('#') or not l.strip(): continue
        f=l.split()
        rows.append(dict(bits=int(f[0]),a4=float(f[1]),mr1=float(f[2]),units=float(f[3]),mrk=float(f[4]),sq=float(f[5]),exp=int(f[8]),ring=int(f[9]),scalar=int(f[10]),ns=int(f[11]),nt=int(f[12]),dm=f[13],dp=f[14],verdict=f[15]))
    return rows
def main():
  for bits in (512,1024,2048,4096):
      recs=load_structure(bits); res=load_results(bits); plans=load_plans(os.path.join(HERE,f"plans_{bits}.txt"))
      assert len(res)==100
      cfg=Cfg()
      mism=0
      tot_m=tot_p=0
      groups={}
      for rec,r,ln in zip(recs,res,plans):
          P=make_plan(rec,cfg)
          if (r['ring'],r['scalar'])!=(P.R,P.r) or (not P.fallback and (int(r['dm'])!=P.dm or int(r['dp'])!=P.dp)) or r['exp']!=P.exponent: mism+=1; print("MISMATCH",rec['idx'],r,P.R,P.r,P.dm,P.dp)
          chain=[0.84,2.15,2.99][P.chain]
          if P.fallback:
              m0=(chain if P.fallback_stage=="after-chain" else 0)+sqft3_cost(bits,128)
          else:
              m0=chain+P.R*(3.0 if P.ta else 2.65)+P.r
          key=(P.chain,P.fallback,P.R,P.r,bool(P.ta))
          groups.setdefault(key,[]).append((r['units'],m0, r['a4']/r['mr1']))
          tot_m+=r['units']; tot_p+=m0
      print(f"== {bits}: mismatches {mism}; measured mean {tot_m/100:.3f}  planner-constant model mean {tot_p/100:.3f}  ratio {tot_p/tot_m:.3f}; mr1 mean {st.mean(r['mr1'] for r in res):.4f} ms; sqft3 mean units {st.mean(r['sq']/r['mr1'] for r in res):.2f}")
      for key in sorted(groups):
          g=groups[key]
          print(f"   chain={key[0]} fb={int(key[1])} R={key[2]} r={key[3]} joint={int(key[4])}: n={len(g):3d} measured {st.mean(x[0] for x in g):6.2f} (min {min(x[0] for x in g):.2f} max {max(x[0] for x in g):.2f})  model0 {st.mean(x[1] for x in g):6.2f}  diff {st.mean(x[0]-x[1] for x in g):+.2f}")

if __name__=='__main__':
    main()
