#!/usr/bin/env python3
"""V19 reproducible 5-fold orthogonal paired-kappa factorial stress test.

Full grid n x marginal prevalence p x FN loss share c with p,c=0.1,...,0.9.
This is an additional design, NOT a rerun of the V18 spline-based experiment.
Outputs contain genuine computed numerical Monte Carlo results, not projections.
Requires numpy, pandas. Fixed seed; no actual patient data used.
"""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd

NS=(100,250,500,1000)
PS=np.round(np.arange(.1,1,.1),1)
CS=PS.copy()
B=400
K=5
RHO=.25
SE=np.array([[.83,.79],[.89,.85]]) # columns x=0,1; tests 1,2
SP=np.array([[.84,.88],[.78,.82]])


def law(p):
    # X ~ Bern(.5); marginal prevalence exactly p.
    delta=.35*p*(1.-p)
    r=np.array([p-delta,p+delta])
    q = np.stack([r*SE[j]+(1-r)*(1-SP[j]) for j in range(2)])
    u = np.array([np.mean(r*(1-r)*(SE[j]+SP[j]-1)) for j in range(2)])
    v = np.array([np.mean(c*r*(1-q[j])+(1-c)*(1-r)*q[j]) for j in range(2) for c in CS]).reshape(2,9)
    return r,q,u,v,u[:,None]/v


def fold_estimates(D,T,X,c_values,perm):
    n=len(D); kfold=perm % K
    u_scores=np.empty((n,2)); v_scores=np.empty((n,2,len(c_values)))
    for fold in range(K):
        train=kfold!=fold; val=~train
        xtr=X[train]; xval=X[val]
        cnt=np.bincount(xtr,minlength=2).astype(float)
        # Jeffreys smoothing for small and extreme-prevalence strata
        rhat=(np.bincount(xtr,weights=D[train],minlength=2)+.5)/(cnt+1)
        qhat=np.stack([(np.bincount(xtr,weights=T[train,j],minlength=2)+.5)/(cnt+1) for j in range(2)])
        R=rhat[xval]; Dv=D[val]; Tv=T[val]; c=c_values[None,:]
        for j in range(2):
            Q=qhat[j,xval]; y=Tv[:,j]
            u_scores[val,j]=(Dv-R)*(y-Q)
            # One-step estimator for conditional-independence reference loss
            v_scores[val,j,:]=(c*R[:,None]*(1-Q[:,None])+(1-c)*(1-R[:,None])*Q[:,None]
                  +(c-Q[:,None])*(Dv-R)[:,None]
                  +(1-c-R[:,None])*(y-Q)[:,None])
    U=np.mean(u_scores,axis=0); V=np.mean(v_scores,axis=0)
    if np.any(V<=1e-10):
        return np.full(len(c_values),np.nan),np.full(len(c_values),np.nan),True
    kappa=U[:,None]/V
    delta=kappa[0]-kappa[1]
    term1=(u_scores[:,:,None]-U[None,:,None])/V[None,:,:]
    term2=U[None,:,None]*(v_scores-V[None,:,:])/(V[None,:,:]**2)
    phi=term1-term2
    paired=phi[:,0,:]-phi[:,1,:]
    se=np.std(paired,axis=0,ddof=1)/np.sqrt(n)
    return delta,se,False


def one_sample(r,rng,n):
    X=rng.integers(0,2,n,dtype=np.int8)
    D=(rng.random(n)<r[X]).astype(np.float64)
    yy=np.empty((n,2))
    Ushared=rng.random(n)
    for j in range(2):
        prob=np.where(D>0.5,SE[j,X],1-SP[j,X])
        Ui=np.where(rng.random(n)<RHO,Ushared,rng.random(n))
        yy[:,j]=(Ui<prob)
    return D,yy,X


def main(out,replicates,seed):
    out=Path(out);out.mkdir(parents=True,exist_ok=True)
    rng=np.random.default_rng(seed)
    rows=[]; details=[]
    for n in NS:
        for p in PS:
            r,q,u,v,kap=law(p)
            truth=kap[0]-kap[1]
            est=np.empty((replicates,9)); ses=np.empty((replicates,9))
            fail=0
            for b in range(replicates):
                d,t,x=one_sample(r,rng,n)
                perm=rng.permutation(n)
                est[b],ses[b],invalid=fold_estimates(d,t,x,CS,perm)
                fail+=int(invalid)
            for j,c in enumerate(CS):
                valid=np.isfinite(est[:,j]) & np.isfinite(ses[:,j]) & (ses[:,j]>0)
                e=est[valid,j]; s=ses[valid,j]; vnum=len(e)
                if vnum:
                    covered=np.abs(e-truth[j])<=1.959963984540054*s
                    rejected=np.abs(e/s)>1.959963984540054
                    bias=float(np.mean(e-truth[j])); rmse=float(np.sqrt(np.mean((e-truth[j])**2)))
                    cov=float(np.mean(covered)); rr=float(np.mean(rejected))
                    ess=float(np.mean(s)); emp=float(np.std(e,ddof=1)) if vnum>1 else np.nan
                    ratio=ess/emp if emp>0 else np.nan
                    mcse=float(np.sqrt(cov*(1-cov)/vnum))
                else:
                    bias=rmse=cov=rr=ess=emp=ratio=mcse=float('nan')
                rows.append(dict(n=n,p=p,c=c,truth_delta=float(truth[j]),estimate_mean=float(np.mean(e)) if vnum else np.nan,
                  bias=bias,rmse=rmse,mean_se=ess,empirical_sd=emp,se_sd_ratio=ratio,
                  coverage95=cov,coverage_mcse=mcse,rejection05=rr,valid_reps=vnum,total_reps=replicates,
                  invalid_reps=replicates-vnum))
            details.append(dict(n=n,p=p,replicates=replicates,invalid_samples=fail,min_reference_loss=float(np.min(v)),
                min_abs_true_delta=float(np.min(np.abs(truth)))))
        print(f'completed n={n}: {len(PS)*len(CS)} cells',flush=True)
    df=pd.DataFrame(rows);df.to_csv(out/'V19_Grid_324_Cells.csv',index=False,float_format='%.12g')
    pd.DataFrame(details).to_csv(out/'V19_Grid_Diagnostics.csv',index=False)
    byn=df.groupby('n',as_index=False).agg(
      cells=('c','size'),mean_coverage95=('coverage95','mean'),min_coverage95=('coverage95','min'),
      max_abs_bias=('bias',lambda z:float(np.max(np.abs(z)))),mean_rmse=('rmse','mean'),
      invalid_reps=('invalid_reps','sum'),min_se_sd_ratio=('se_sd_ratio','min'),max_se_sd_ratio=('se_sd_ratio','max'))
    byn.to_csv(out/'V19_Grid_By_n.csv',index=False,float_format='%.12g')
    # Nine analytically exact nulls for each n: p + c = 1 under the symmetric trade-off.
    nulls=df.loc[np.isclose(df.truth_delta,0,atol=1e-12)].copy()
    nulls.to_csv(out/'V19_Grid_Null_Cells.csv',index=False,float_format='%.12g')
    null_summary=nulls.groupby('n',as_index=False).agg(null_cells=('c','size'),mean_type1=('rejection05','mean'),max_type1=('rejection05','max'),min_type1=('rejection05','min'),mean_coverage=('coverage95','mean'))
    null_summary.to_csv(out/'V19_Grid_Null_Summary.csv',index=False,float_format='%.12g')
    extremes=df.loc[(df.p.isin([.1,.9]))&(df.c.isin([.1,.9]))]
    extremes.to_csv(out/'V19_Grid_Extremes.csv',index=False,float_format='%.12g')
    with open(out/'V19_Grid_Protocol.txt','w') as f:
        f.write(f'Seed: {seed}\nMonte Carlo replicates per cell: {replicates}\nSample sizes: {NS}\nPrevalence p: {PS}\nFalse-negative weight c: {CS}\nCross-fitting: {K} folds; nuisance probabilities empirical within binary covariate strata + Jeffreys 0.5 smoothing\n')
        f.write('Data law: X~Bernoulli(0.5), Pr(D=1|X=0/1)=p +/- 0.35*p*(1-p).\n')
        f.write(f'Tests: sensitivity T1 {SE[0].tolist()} T2 {SE[1].tolist()}, specificity T1 {SP[0].tolist()} T2 {SP[1].tolist()} by X=0/1.\n')
        f.write(f'Paired outcomes: shared uniform mixture probability rho={RHO}; same subject always contributes both tests.\n')
        f.write('One-step nuisance-orthogonal reference loss and residual-product numerator; Wald paired IF 95% CI.\n')
        f.write('c is a LOSS WEIGHT on false negatives, not the actual clinical misclassification probability.\n')
        f.write('True contrasts computed analytically by summing conditional covariance and chance loss over binary X.\n')
        f.write('True null generally absent, so rejection05 is not a type I error rate; it reflects power/sensitivity.\n')
        f.write('A complementary finite-sample design with binary covariate; V18 used a different continuous-covariate spline nuisance design.\n')
    print(byn.to_string(index=False));return df

if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--out',default='results/V19_GRID_RESULTS')
    parser.add_argument('--reps',type=int,default=B);parser.add_argument('--seed',type=int,default=20261019)
    a=parser.parse_args();main(a.out,a.reps,a.seed)
