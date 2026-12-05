"""Deterministic integration of original generating law; not empirical MC correlations.
Source: JBS_V13_3_ONE_CLICK_ALL_STAGES.R, mc_truth_functions_v11 and mc_generate_v11.
Dependencies: numpy, scipy, pandas. Run with python Reviewer49_R24_R26_Analytic_Correlation.py.
"""
import numpy as np
import pandas as pd
from scipy.special import expit
from scipy.stats import norm
from pathlib import Path
m=50001
z=norm.ppf(norm.cdf((13-30)/12)+(norm.cdf((84-30)/12)-norm.cdf((13-30)/12))*(np.arange(m)+.5)/m)
rows=[]
for shape in ['linear','nonlinear']:
    eta=0*z if shape=='linear' else .4*np.sin(1.4*z)
    p=expit(-1.7+.35*z+eta)
    se1=expit(.8+.2*z+.4*eta); sp1=expit(2.2-.13*z-.2*eta)
    for scenario,(i,j) in {'null':(.8,2.2),'t2_local':(.95,2.35),'t1_strong':(-.1,1.),'t2_strong':(2.2,4.),'tradeoff':(1.9,1.5)}.items():
        se2=expit(i+.2*z+.4*eta);sp2=expit(j-.13*z-.2*eta)
        for rho in [.25,.55,.85]:
            a0,b0=1-sp1,1-sp2; a1,b1=se1,se2
            j0=(1-rho)*a0*b0+rho*np.minimum(a0,b0);j1=(1-rho)*a1*b1+rho*np.minimum(a1,b1)
            def cor(a,b,j):return (j-a*b)/np.sqrt(a*(1-a)*b*(1-b))
            ma=np.mean(p*a1+(1-p)*a0);mb=np.mean(p*b1+(1-p)*b0);mj=np.mean(p*j1+(1-p)*j0)
            def avg(w,v):return np.sum(w*v)/np.sum(w)
            r0=cor(avg(1-p,a0),avg(1-p,b0),avg(1-p,j0));r1=cor(avg(p,a1),avg(p,b1),avg(p,j1))
            for n in [250,500,858,1500]:
                rows.append(dict(n=n,scenario=scenario,shape=shape,shared_uniform_mix=rho,population_prevalence=p.mean(),expected_diseased=n*p.mean(),population_marginal_binary_correlation=cor(ma,mb,mj),population_correlation_given_D0=r0,population_correlation_given_D1=r1,integration_nodes=m,source='Deterministic population law; not empirical per-replicate correlation'))
out=pd.DataFrame(rows).sort_values(['n','scenario','shape','shared_uniform_mix']);assert len(out)==120
out.to_csv(Path(__file__).with_name('Reviewer49_R24_R26_Analytic_Correlation.csv'),index=False)
print(out.groupby('shape').population_prevalence.first());print(out.groupby('shared_uniform_mix').population_marginal_binary_correlation.agg(['min','max']))
