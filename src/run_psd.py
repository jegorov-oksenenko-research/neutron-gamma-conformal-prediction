"""Exploratory PuBe split-conformal prototype. Labels: 0 neutron, 1 gamma.
Run: python run_psd.py --archive Datasets.zip --out results
No network or external service required. See README_RU.md before interpreting.
"""
import argparse, csv, hashlib, json, platform, time
from pathlib import Path
from zipfile import ZipFile
import numpy as np
import scipy
import sklearn
from sklearn.linear_model import LogisticRegression
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.model_selection import train_test_split
from sklearn.metrics import accuracy_score, balanced_accuracy_score, roc_auc_score
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT='PuBe/NE213A_PbBe_2.0MeV_21001/'
STEM='NE213A_PbBe_2.0MeV_21001'

def row_hash(r):
    return hashlib.sha256(np.round(r,5).astype('<f8').tobytes()).hexdigest()

def load_data(path):
    with ZipFile(path) as z:
        def read(name):
            with z.open(ROOT+name) as f: return np.loadtxt(f)
        x=read('Dataset/'+STEM+'_Dataset.txt.txt')
        y=read('Dataset/'+STEM+'_Dataset_Label.txt.txt').astype(int)
        if x.ndim!=2 or x.shape[0]!=len(y) or not np.isfinite(x).all():
            raise ValueError('Invalid matrix or labels')
        if set(np.unique(y))!={0,1}: raise ValueError('Unexpected labels')
        hashes=[row_hash(r) for r in x]
        if len(set(hashes))!=len(x):
            raise ValueError('Duplicate rows detected: implement grouped split first')
        lookup={h:i for i,h in enumerate(hashes)}
        groups={}; audit={'shape':list(x.shape),'finite':True,
            'counts':{'neutron_0':int(sum(y==0)),'gamma_1':int(sum(y==1))},
            'duplicate_rows_rounded_5dp':len(x)-len(set(hashes)),
            'archive_sha256':hashlib.sha256(Path(path).read_bytes()).hexdigest(),
            'source':'https://zenodo.org/records/16730902',
            'matching_note':'Waveforms matched after rounding to 5 decimals; release splits use fewer decimals.'}
        for part in ['Train','Test']:
            for label,cls in [(0,'neutron'),(1,'gamma')]:
                a=read(part+'/'+STEM+'_'+cls+'_'+part.lower()+'.txt')
                ids=np.array([lookup.get(row_hash(r),-1) for r in a])
                if np.any(ids<0) or not np.all(y[ids]==label):
                    raise ValueError('Label mapping or release split mismatch')
                groups[part+'_'+cls]=set(ids.tolist())
        a=read('Validation/'+STEM+'_Validation.txt')
        v=read('Validation/'+STEM+'_Validation_Label.txt').astype(int)
        ids=np.array([lookup.get(row_hash(r),-1) for r in a])
        if np.any(ids<0) or not np.array_equal(y[ids],v): raise ValueError('Validation mismatch')
        groups['Validation']=set(ids.tolist())
        names=list(groups)
        overlap={n+' / '+m:len(groups[n]&groups[m]) for i,n in enumerate(names) for m in names[i+1:]}
        audit['release_split_sizes']={n:len(s) for n,s in groups.items()}
        audit['release_split_intersections']=overlap
        audit['release_union']=len(set.union(*groups.values()))
        if any(overlap.values()) or audit['release_union']!=len(x): raise ValueError('Unexpected overlaps')
    return x,y,audit

def features(x,anchor):
    # Fixed gates referenced to the TRAINING median peak, not per-event realignment.
    # Units are sample indices: sampling interval is deliberately NOT guessed.
    b=np.median(x[:,:100],axis=1)
    v=x-b[:,None]
    start,stop=anchor-20,anchor+300
    total=v[:,start:stop].sum(1)
    safe=np.where(np.abs(total)<1e-12,1e-12,total)
    tails=np.column_stack([v[:,anchor+k:stop].sum(1)/safe for k in [20,40,80,120]])
    return tails

def conformal_q(scores,alpha):
    n=len(scores); k=int(np.ceil((n+1)*(1-alpha)))
    return float('inf') if k>n else float(np.partition(scores,k-1)[k-1])

def sets_from(p,q): return (1-p)<=q

def shift(x,k):
    # Baseline fill, no circular wrapping. k>0 means a later pulse.
    out=np.broadcast_to(np.median(x[:,:100],axis=1)[:,None],x.shape).copy()
    if k>0: out[:,k:]=x[:,:-k]
    elif k<0: out[:,:k]=x[:,-k:]
    else: out[:]=x
    return out

def metrics(p,y,q):
    pred=p.argmax(1); sets=sets_from(p,q); size=sets.sum(1)
    covered=sets[np.arange(len(y)),y]; single=size==1
    chosen=sets.argmax(1); wrong=single&(chosen!=y)
    accepted=int(single.sum()); errors=int(wrong.sum())
    r={'accuracy':accuracy_score(y,pred),'balanced_accuracy':balanced_accuracy_score(y,pred),
       'auc_gamma':roc_auc_score(y,p[:,1]),'coverage':covered.mean(),
       'singleton_rate':single.mean(),'empty_rate':(size==0).mean(),
       'doubleton_rate':(size==2).mean(),'mean_set_size':size.mean(),
       'accepted_n':accepted,'accepted_errors_n':errors,
       'accepted_error':errors/accepted if accepted else float('nan'),
       'accepted_errors_all_events':errors/len(y),'test_n':len(y)}
    for label,cls in [(0,'neutron'),(1,'gamma')]:
        m=y==label
        r['coverage_'+cls]=covered[m].mean()
        r['argmax_error_'+cls]=(pred[m]!=y[m]).mean()
        r['accepted_wrong_'+cls+'_n']=int(wrong[m].sum())
    return r

def write_csv(path,rows):
    with open(path,'w',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)

def self_check():
    assert conformal_q(np.array([.1,.2,.3,.4]),.2)==.4
    assert np.isinf(conformal_q(np.array([.1,.2]),.05))
    p=np.array([[.9,.1],[.5,.5]])
    assert np.array_equal(sets_from(p,.2).sum(1),[1,0])
    assert np.array_equal(sets_from(p,.6).sum(1),[1,2])
    a=np.zeros((1,120));a[0,110]=1
    assert shift(a,5)[0,115]==1 and shift(a,-5)[0,105]==1
    assert shift(a,15).sum()==0

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--archive',type=Path,required=True)
    ap.add_argument('--out',type=Path,default=Path('results'))
    ap.add_argument('--seeds',type=int,nargs='+',default=[17,29,43,71,101]);args=ap.parse_args()
    self_check();t0=time.time();args.out.mkdir(parents=True,exist_ok=True)
    x,y,audit=load_data(args.archive)
    (args.out/'audit.json').write_text(json.dumps(audit,indent=2),encoding='utf-8')
    print('Audit passed:',audit['shape'],audit['counts'],flush=True)
    conditions=[('clean',0)]+[('noise',v) for v in [40,30,20,10]]+[('shift',v) for v in [-20,-10,-5,5,10,20]]
    alpha=.05;rows=[];baselines=[];configs=[];splits={}
    for seed in args.seeds:
        # IID event split is exploratory: acquisition/run IDs are unavailable.
        tr,other=train_test_split(np.arange(len(y)),test_size=.4,random_state=seed)
        cal,te=train_test_split(other,test_size=.5,random_state=seed+1)
        assert not (set(tr)&set(cal) or set(tr)&set(te) or set(cal)&set(te))
        anchor=int(np.median(x[tr].argmax(1)))
        ftr=features(x[tr],anchor)
        # Classical charge comparison threshold: training midpoint of class medians.
        med=[float(np.median(ftr[y[tr]==c,0])) for c in [0,1]]
        threshold=sum(med)/2; high_class=int(np.argmax(med))
        clf=make_pipeline(StandardScaler(),LogisticRegression(C=1.,max_iter=2000,solver='lbfgs'))
        clf.fit(ftr,y[tr]);assert np.array_equal(clf.classes_,[0,1])
        pcal=clf.predict_proba(features(x[cal],anchor))
        q=conformal_q(1-pcal[np.arange(len(cal)),y[cal]],alpha)
        configs.append({'seed':seed,'anchor_sample':anchor,'q':q,'alpha':alpha,
            'train_n':len(tr),'cal_n':len(cal),'test_n':len(te),'cc_threshold':threshold,
            'cc_high_class':high_class,'logistic_coef':clf[-1].coef_.tolist(),
            'logistic_intercept':clf[-1].intercept_.tolist(),
            'scaler_mean':clf[0].mean_.tolist(),'scaler_scale':clf[0].scale_.tolist()})
        splits.update({f'{seed}_train':tr,f'{seed}_cal':cal,f'{seed}_test':te})
        xt=x[te];yt=y[te]
        # Common Gaussian realization across intensities, not extra independent events.
        eps=np.random.default_rng(seed+10000).normal(size=xt.shape)
        centered=xt-np.median(xt[:,:100],axis=1)[:,None]
        rms=np.sqrt(np.mean(centered[:,anchor-20:anchor+300]**2,axis=1))
        for kind,level in conditions:
            if kind=='clean': z=xt
            elif kind=='shift': z=shift(xt,int(level))
            else: z=xt+eps*(rms/10**(level/20))[:,None]
            f=features(z,anchor);p=clf.predict_proba(f)
            rows.append({'seed':seed,'condition':kind,'level':level,'q':q,**metrics(p,yt,q)})
            cc=np.where(f[:,0]>threshold,high_class,1-high_class)
            baselines.append({'seed':seed,'condition':kind,'level':level,
                'accuracy':accuracy_score(yt,cc),'balanced_accuracy':balanced_accuracy_score(yt,cc)})
        print('seed',seed,'q',round(q,6),'clean coverage',round(rows[-len(conditions)]['coverage'],4),flush=True)
    write_csv(args.out/'metrics_by_seed.csv',rows);write_csv(args.out/'cc_baseline.csv',baselines)
    np.savez_compressed(args.out/'split_indices.npz',**splits)
    (args.out/'config.json').write_text(json.dumps(configs,indent=2))
    summary=[]
    cols=['accuracy','balanced_accuracy','coverage','coverage_neutron','coverage_gamma','singleton_rate','empty_rate','doubleton_rate','accepted_error']
    for kind,level in conditions:
        sub=[r for r in rows if r['condition']==kind and r['level']==level]
        s={'condition':kind,'level':level}
        for col in cols:
            v=np.array([r[col] for r in sub]);s[col+'_mean']=float(np.nanmean(v));s[col+'_sd']=float(np.nanstd(v,ddof=1)) if len(v)>1 else 0.
        summary.append(s)
    write_csv(args.out/'summary.csv',summary)
    fig,axs=plt.subplots(2,2,figsize=(10,7),layout='constrained')
    for c,kind in enumerate(['noise','shift']):
        rr=[r for r in summary if r['condition']==kind or (kind=='shift' and r['condition']=='clean')];rr.sort(key=lambda r:r['level'])
        xx=[r['level'] for r in rr]
        for metric,label in [('coverage','All'),('coverage_neutron','Neutron'),('coverage_gamma','Gamma')]:
            axs[0,c].errorbar(xx,[r[metric+'_mean'] for r in rr],yerr=[r[metric+'_sd'] for r in rr],marker='o',label=label,capsize=3)
        axs[0,c].axhline(.95,color='black',ls='--',label='Nominal 0.95')
        axs[0,c].set_ylabel('Empirical coverage');axs[0,c].legend(fontsize=8)
        for metric,label in [('singleton_rate','Singleton fraction'),('accepted_error','Error among singletons')]:
            axs[1,c].plot(xx,[r[metric+'_mean'] for r in rr],'-o',label=label)
        axs[1,c].legend(fontsize=8);axs[1,c].set_ylabel('Fraction')
        for ax in axs[:,c]:
            ax.set_xlabel('Added-noise SNR (dB)' if kind=='noise' else 'Time shift (samples)');ax.grid(alpha=.25);ax.set_ylim(-.02,1.02)
        if kind=='noise':
            for ax in axs[:,c]:ax.invert_xaxis()
    fig.suptitle(f'Exploratory fixed-gate prototype; error bars: SD across {len(args.seeds)} event splits')
    fig.savefig(args.out/'pilot_results.png',dpi=180);fig.savefig(args.out/'pilot_results.pdf');plt.close(fig)
    fig,ax=plt.subplots(figsize=(8,4),layout='constrained')
    for cls,label in [(0,'Neutron'),(1,'Gamma')]:
        i=np.flatnonzero(y==cls)[0];v=x[i];ax.plot(np.arange(x.shape[1]),v/v.max(),label=label)
    ax.set(xlabel='Sample index (sampling interval not yet verified)',ylabel='Amplitude / peak',xlim=(100,600));ax.legend();ax.grid(alpha=.25)
    fig.savefig(args.out/'example_pulses.png',dpi=180);plt.close(fig)
    env={'python':platform.python_version(),'numpy':np.__version__,'scipy':scipy.__version__,
        'sklearn':sklearn.__version__,'matplotlib':matplotlib.__version__,'runtime_seconds':time.time()-t0,
        'status':'exploratory pilot; not a final publication experiment'}
    (args.out/'environment.json').write_text(json.dumps(env,indent=2));print(env,flush=True)
if __name__=='__main__':main()
