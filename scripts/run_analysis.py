#!/usr/bin/env python3
"""Auditable replication of Numerai historical leaderboard study from version-locked processed CSVs.

Paper-ready statistics regenerate from 2 September 2026 CSVs plus an explicitly
reconstructed (not officially verified) model->account crosswalk. No live data.
"""
from __future__ import annotations
import argparse, hashlib, json, platform, sys
from pathlib import Path
from datetime import datetime, timezone
import numpy as np
import pandas as pd
import scipy
from scipy.stats import mannwhitneyu

ROOT=Path(__file__).resolve().parents[1]
DATA=ROOT/'data'/'locked'
OUT=ROOT/'outputs'

def sha256(path: Path)->str:
    h=hashlib.sha256()
    with path.open('rb') as f:
        for b in iter(lambda:f.read(1048576),b''):h.update(b)
    return h.hexdigest()

def verify_data_lock():
    m=json.loads((ROOT/'data'/'data_lock.json').read_text())
    for name,meta in m['files'].items():
        f=DATA/name
        if not f.exists() or f.stat().st_size!=meta['size_bytes'] or sha256(f)!=meta['sha256']:
            raise ValueError(f'DATA LOCK FAILED: {f} missing or changed; never silently update the lock')
    return m

def data_inputs():
    roster=pd.read_csv(DATA/'leaderboard_current.csv')
    panel=pd.read_csv(DATA/'corj60_mmc_panel.csv')
    mapping=pd.read_csv(DATA/'account_mapping_reconstructed.csv')
    assert len(roster)==50 and roster.username.is_unique
    assert set(panel.username)==set(mapping.username)
    assert len(panel)==11930 and panel.username.nunique()==29
    assert not panel.duplicated(['username','roundNumber']).any()
    assert np.isfinite(panel[['corj60','mmc']].to_numpy()).all()
    assert len(set(roster.username)&set(panel.username))==29
    assert mapping.username.is_unique
    assert mapping.groupby('account_id').username.nunique().sort_values(ascending=False).to_list()==[14,4,2,1,1,1,1,1,1,1,1,1]
    panel=panel.merge(mapping[['username','account_id']],on='username',validate='many_to_one')
    counts=panel.groupby('roundNumber').username.nunique()
    common=counts[counts==29].index.sort_values()
    balanced=panel[panel.roundNumber.isin(common)].copy().sort_values(['roundNumber','username'])
    assert len(common)==136 and len(balanced)==3944
    return roster,panel,balanced,common

def within_round_ols(panel):
    q=panel.copy()
    pieces=[]
    for round_id,g in q.groupby('roundNumber',sort=True):
        X=np.column_stack([np.ones(len(g)),g.corj60.to_numpy()])
        coeff=np.linalg.lstsq(X,g.mmc.to_numpy(),rcond=None)[0]
        pieces.append(pd.Series(g.mmc.to_numpy()-X@coeff,index=g.index))
    q['adjusted_mmc']=pd.concat(pieces).loc[q.index]
    return q

def two_way_corr(df):
    x=df.corj60-df.groupby('username').corj60.transform('mean')-df.groupby('roundNumber').corj60.transform('mean')+df.corj60.mean()
    y=df.mmc-df.groupby('username').mmc.transform('mean')-df.groupby('roundNumber').mmc.transform('mean')+df.mmc.mean()
    return float(np.corrcoef(x,y)[0,1])

def top3_retention(panel,rule):
    ag=(panel.groupby(['roundNumber','account_id'],as_index=False)
        .adjusted_mmc.agg(rule).sort_values(['roundNumber','adjusted_mmc','account_id'],ascending=[True,False,True]))
    leaders=ag.groupby('roundNumber',sort=True).head(3)
    sets=leaders.groupby('roundNumber',sort=True).account_id.apply(set).tolist()
    overlaps=np.array([len(a&b)/3 for a,b in zip(sets[:-1],sets[1:])],dtype=float)
    return float(overlaps.mean()),leaders,overlaps

def draw_null(panel, draws,seed,rule,batch_size=256,transition_mask=None):
    """Fixed-over-time random assignment of entire model trajectories to portfolios.

    Preserves actual account portfolio-size sequence; does not shuffle rows
    independently within rounds. Models are exchangeable under this null.
    """
    accounts=sorted(panel.account_id.unique())
    models=sorted(panel.username.unique())
    sizes=[int(panel.loc[panel.account_id.eq(a),'username'].nunique()) for a in accounts]
    mat=panel.pivot(index='roundNumber',columns='username',values='adjusted_mmc').loc[:,models].to_numpy().T
    if np.isnan(mat).any():raise ValueError('Unbalanced input')
    rng=np.random.default_rng(seed)
    result=np.empty(draws)
    k=0
    while k<draws:
        b=min(batch_size,draws-k)
        perm=np.argsort(rng.random((b,len(models))),axis=1)
        offset=0
        scores=[]
        for sz in sizes:
            selected=mat[perm[:,offset:offset+sz]]
            if rule=='max':res=np.max(selected,axis=1)
            elif rule=='mean':res=np.mean(selected,axis=1)
            elif rule=='median':res=np.median(selected,axis=1)
            else:raise ValueError(rule)
            scores.append(res)
            offset+=sz
        scores=np.stack(scores,axis=2)
        ranks=np.argsort(scores,axis=2)[...,-3:]
        overlap=(ranks[:,1:,:,None]==ranks[:,:-1,None,:]).sum(axis=(-2,-1))
        if transition_mask is not None:
            overlap=overlap[:,transition_mask]
        result[k:k+b]=overlap.mean(axis=1)/3
        k+=b
    return result

def pvalue(null,observed):
    c=float(null.mean()); d=abs(float(observed)-c)
    lower=int((null<=observed+1e-12).sum())
    two=int((np.abs(null-c)>=d-1e-12).sum())
    # +1 finite sampling correction avoids exact p=0
    return {'observed':float(observed),'null_mean':c,'null_sd':float(null.std(ddof=1)),
         'null_q025':float(np.quantile(null,.025)),'null_q975':float(np.quantile(null,.975)),
         'draws':len(null),'lower_tail_extremes':lower,'two_sided_extremes':two,
         'lower_tail_p_plus1':(lower+1)/(len(null)+1),
         'two_sided_p_plus1':(two+1)/(len(null)+1)}

def block_bootstrap_ci(overlaps,seed,rep=10000,block=8):
    rng=np.random.default_rng(seed); n=len(overlaps);starts=np.arange(n-block+1)
    result=np.empty(rep)
    for i in range(rep):
        picked=rng.choice(starts,size=(n+block-1)//block,replace=True)
        sample=np.concatenate([overlaps[j:j+block] for j in picked])[:n]
        result[i]=sample.mean()
    return list(map(float,np.quantile(result,[.025,.975])))

def benjamini_hochberg(p_values):
    p=np.asarray(p_values,dtype=float)
    ix=np.argsort(p); n=len(p); q=np.empty_like(p)
    q[ix]=np.minimum.accumulate((p[ix]*n/np.arange(1,n+1))[::-1])[::-1]
    return np.minimum(q,1)

def missingness(roster,panel):
    rr=roster.copy();rr['retrieved']=rr.username.isin(panel.username)
    counts=rr.retrieved.value_counts()
    assert int(counts[True])==29 and int(counts[False])==21
    fields=['rank','corj60Rep','mmcRep','bmcRep','corr20V2Rep','fncV3Rep',
      'nmrStaked','return_1_day','return_13_weeks','return_52_weeks']
    rows=[]
    for f in fields:
        x=rr.loc[rr.retrieved,f].dropna().to_numpy(dtype=float)
        y=rr.loc[~rr.retrieved,f].dropna().to_numpy(dtype=float)
        if len(x)<2 or len(y)<2: continue
        n1,n2=len(x),len(y)
        v=((n1-1)*x.var(ddof=1)+(n2-1)*y.var(ddof=1))/(n1+n2-2)
        u=mannwhitneyu(x,y,alternative='two-sided',method='asymptotic')
        rows.append(dict(metric=f,n_retrieved=n1,n_missing=n2,
              mean_retrieved=float(x.mean()),mean_missing=float(y.mean()),
              median_retrieved=float(np.median(x)),median_missing=float(np.median(y)),
              median_diff=float(np.median(x)-np.median(y)),
              mean_diff=float(x.mean()-y.mean()),
              standardized_mean_difference=float((x.mean()-y.mean())/np.sqrt(v)) if v>0 else None,
              mann_whitney_p=float(u.pvalue)))
    stats=pd.DataFrame(rows)
    stats['exploratory_BH_q']=benjamini_hochberg(stats.mann_whitney_p.values)
    rr['rank_quintile']=pd.cut(rr['rank'],bins=[0,10,20,30,40,50],labels=['1-10','11-20','21-30','31-40','41-50'])
    rank_table=rr.groupby('rank_quintile',observed=True).agg(retrieved=('retrieved','sum'),count=('retrieved','size')).reset_index()
    rank_table['retrieval_fraction']=rank_table.retrieved/rank_table['count']
    return rr,stats,rank_table

def main():
    parser=argparse.ArgumentParser();parser.add_argument('--draws',type=int,default=100000)
    parser.add_argument('--seed',type=int,default=20261024)
    args=parser.parse_args()
    if args.draws<100 or args.draws>1000000:raise ValueError('Use 100-1,000,000 draws')
    verify_data_lock()
    roster,unbalanced,balanced,rounds=data_inputs()
    OUT.mkdir(exist_ok=True)
    full=within_round_ols(balanced)
    rr,miss,rank_table=missingness(roster,unbalanced)
    rr.to_csv(OUT/'roster_with_retrieval_status.csv',index=False)
    miss.to_csv(OUT/'29_vs_21_leaderboard_comparison.csv',index=False)
    rank_table.to_csv(OUT/'retrieval_by_rank_decile.csv',index=False)
    meta={'input_panel_rows':len(unbalanced),'input_panel_rounds':unbalanced.roundNumber.nunique(),
          'n_models':29,'n_accounts':12,'balanced_rounds':136,'balanced_rows':3944,
          'balanced_round_range':[int(rounds.min()),int(rounds.max())],
          'nonconsecutive_adjacent_observed_round_pairs':int((np.diff(rounds)>1).sum()),
          'source_time_axis':'historical roundNumber; not validation era',
          'mapping_unverified':True,
          'full_pearson':float(balanced.corj60.corr(balanced.mmc)),
          'full_twodem_pearson':two_way_corr(balanced),
          'seed':args.seed,'draws':args.draws,
          'version':{'python':platform.python_version(),'numpy':np.__version__,'pandas':pd.__version__,'scipy':scipy.__version__},
          'data_lock_sha256':sha256(ROOT/'data'/'data_lock.json'),
          'generated_utc':datetime.now(timezone.utc).isoformat(),
          'raw_1gb_file_unread':True}
    summary={'metadata':meta,'missingness':{'n_retrieved':29,'n_missing':21,
        'mean_rank_retrieved':float(rr.loc[rr.retrieved,'rank'].mean()),
        'mean_rank_missing':float(rr.loc[~rr.retrieved,'rank'].mean())}}
    for name,base in [('all_29',balanced),('exclude_inferred_14_model_account',balanced[balanced.account_id!='thinkdevdo'])]:
        df=within_round_ols(base)
        df.to_csv(OUT/f'{name}_adjusted_panel.csv',index=False)
        block={'models':df.username.nunique(),'accounts':df.account_id.nunique(),
            'n_model_rounds':len(df),'rounds':df.roundNumber.nunique(),
            'corj60_mmc_pearson':float(df.corj60.corr(df.mmc)),
            'corj60_mmc_two_way_demeaned':two_way_corr(df),
            'adjustment':'refit within-round OLS per scenario',
            'balanced_rounds_fixed_across_scenarios':True,'aggregations':{}}
        for rule_ix,rule in enumerate(('max','mean','median')):
            obs,top,overlaps=top3_retention(df,rule)
            top.to_csv(OUT/f'{name}_{rule}_top3.csv',index=False)
            sd=args.seed+(0 if name=='all_29' else 104729)+rule_ix*1299709
            nul=draw_null(df,args.draws,sd,rule)
            np.save(OUT/f'{name}_{rule}_null_100k.npy',nul)
            bootstrap_ci=block_bootstrap_ci(overlaps,seed=sd+451,rep=10000,block=8)
            block['aggregations'][rule]={
              'retention':obs,'turnover':1-obs,'retention_block_bootstrap_95ci':bootstrap_ci,
              'permutation':pvalue(nul,obs),'permutation_seed':sd}
        obs,top,all_overlap=top3_retention(df,'max')
        ordered_rounds=np.sort(df.roundNumber.unique())
        mask=np.diff(ordered_rounds)==1
        consecutive_observed=float(all_overlap[mask].mean())
        consecutive_null=draw_null(df,args.draws,args.seed+(0 if name=='all_29' else 104729)+982451653,
                'max',transition_mask=mask)
        block['consecutive_round_max_sensitivity']={
                'n_transitions':int(mask.sum()),
                'retention':consecutive_observed,
                'turnover':1-consecutive_observed,
                'permutation':pvalue(consecutive_null,consecutive_observed),
                'design':'only pairs with round_number[t+1] == round_number[t]+1; sensitivity test'}
        np.save(OUT/f'{name}_max_consecutive_only_null_100k.npy',consecutive_null)
        summary[name]=block
    (OUT/'results.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(json.dumps({k:{'n':v['models'],'MAX retention':v['aggregations']['max']['retention'],
            'null mean':v['aggregations']['max']['permutation']['null_mean'],
            'p':v['aggregations']['max']['permutation']['two_sided_p_plus1']}
        for k,v in summary.items() if k in ['all_29','exclude_inferred_14_model_account']},indent=2))

if __name__=='__main__':main()
