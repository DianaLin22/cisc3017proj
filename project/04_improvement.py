"""CISC3017 Step 4. Run from any directory; optionally pass the workbook folder."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from reportlab.graphics.shapes import Drawing, Line, String, Circle
from reportlab.graphics import renderPDF
from reportlab.lib.colors import HexColor

ROOT = Path(__file__).resolve().parent
TABLE = ROOT / 'outputs/tables'
FIG = ROOT / 'outputs/figures'
VIRUSES = ['CMV','EBV','InfluenzaA','SARS-CoV-2']
KEY = ['Gene','CDR3','Epitope']
MODELS = ['Additive','Adjusted interaction','Random intercept']

def load(path):
    data = pd.read_excel(path)
    assert data[KEY + ['Epitope species','MHC class','Score']].notna().all().all()
    data['CDR3'] = data.CDR3.str.strip().str.upper()
    return data

def cohort(data):
    return data[data['Epitope species'].isin(VIRUSES)].drop_duplicates(KEY).copy()

def exclude(data, source, keys):
    return data[~pd.MultiIndex.from_frame(data[keys]).isin(pd.MultiIndex.from_frame(source[keys]))]

def design(data, extended):
    species = np.column_stack([data['Epitope species']==v for v in VIRUSES[1:]])
    chain = (data.Gene=='TRB').to_numpy()
    x = np.column_stack([np.ones(len(data)),species,chain,data['MHC class']=='MHCII'])
    if extended:
        x = np.column_stack([x,species*chain[:,None],data.Score.gt(0)])
    return x

def fit(frame, model):
    x = design(frame,model!=MODELS[0])
    y = frame.CDR3.str.len().to_numpy()
    if model!=MODELS[2]:
        return np.linalg.lstsq(x,y,rcond=None)[0],{},0.
    # Profile restricted likelihood for V = sigma^2 (I + ratio Z Z').
    levels, codes = np.unique(frame.Epitope,return_inverse=True)
    counts = np.bincount(codes)
    z = np.column_stack([x,y])
    sums = np.zeros((len(levels),z.shape[1]))
    np.add.at(sums,codes,z)
    gram = z.T@z
    df = len(y)-x.shape[1]
    def profile(ratio):
        cross = gram - sums.T@((ratio/(1+ratio*counts))[:,None]*sums)
        fixed = np.linalg.solve(cross[:-1,:-1],cross[:-1,-1])
        rss = cross[-1,-1]-fixed@cross[:-1,-1]
        loss = df*np.log(rss/df)+np.log1p(ratio*counts).sum()+np.linalg.slogdet(cross[:-1,:-1])[1]
        return loss,fixed
    # Bracket the optimum on a log grid, with the zero-variance boundary included.
    grid = np.r_[0,np.logspace(-7,4,100)]
    idx = np.argmin([profile(r)[0] for r in grid])
    assert idx<len(grid)-1
    left,right = grid[max(0,idx-1)],grid[idx+1]
    for _ in range(48):
        a,b = (2*left+right)/3,(left+2*right)/3
        if profile(a)[0]<profile(b)[0]: right=b
        else: left=a
    ratio = min([0,(left+right)/2],key=lambda r:profile(r)[0])
    beta = profile(ratio)[1]
    offsets = ratio*(sums[:,-1]-sums[:,:-1]@beta)/(1+ratio*counts)
    return beta,dict(zip(levels,offsets)),ratio

def evaluate(train,tests,fold):
    rows=[]
    for model in MODELS:
        beta,offset,ratio = fit(train,model)
        for name,data in tests.items():
            pred = design(data,model!=MODELS[0])@beta + data.Epitope.map(offset).fillna(0).to_numpy()
            residual = data.CDR3.str.len().to_numpy()-pred
            rows.append([fold,name,model,len(data),residual@residual,np.sqrt(np.mean(residual**2)),ratio])
    return rows

def plot(name,labels,values,title,unit):
    d=Drawing(510,55+23*len(labels))
    d.add(String(0,d.height-14,title,fontName='Helvetica-Bold',fontSize=12))
    low,high=min(values),max(values)
    for i,(label,val) in enumerate(zip(labels,values)):
        y=d.height-39-23*i
        d.add(String(0,y,label,fontSize=9))
        d.add(Line(155,y+3,423,y+3,strokeColor=HexColor('#c6d5d6')))
        d.add(Circle(155+268*(val-low)/max(high-low,1e-10),y+3,4,fillColor=HexColor('#176765')))
        d.add(String(432,y,f'{val:.4f} {unit}',fontSize=9))
    renderPDF.drawToFile(d,str(FIG/(name+'.pdf')))

def main():
    data_dir=Path(sys.argv[1]) if len(sys.argv)>1 else ROOT.parent/'biostatistical pipeline'
    raw=load(data_dir/'inclass_dataset.xlsx')
    train=cohort(raw)
    full=cohort(load(data_dir/'out-of-class dataset.xlsx'))
    new=exclude(full,raw,KEY)
    strict=exclude(new,raw,KEY[:2])
    tests={'In-class':train,'Full':full,'Out-only':new,'TCR-disjoint':strict}
    assert [len(d) for d in tests.values()]==[20091,53970,33879,31593]
    rows=evaluate(train,tests,0)
    # Largest groups first; seeded tie-breaking, assign each whole epitope to the lightest fold.
    counts=train.Epitope.value_counts().sample(frac=1,random_state=42).sort_values(ascending=False,kind='stable')
    sizes=np.zeros(5,int); mapping={}
    for ep,n in counts.items():
        fold=int(sizes.argmin()); mapping[ep]=fold; sizes[fold]+=n
    folds=train.Epitope.map(mapping)
    for fold in range(5):
        tr,te=train[folds!=fold],train[folds==fold]
        assert set(tr.Epitope).isdisjoint(te.Epitope)
        rows.extend(evaluate(tr,{'Grouped CV':te},fold+1))
    scores=pd.DataFrame(rows,columns=['fold','sample','model','n','SSE','RMSE','variance_ratio'])
    scores.to_csv(TABLE/'table22_validation.csv',index=False)
    cv=scores[scores.fold>0].groupby('model')[['n','SSE']].sum().reindex(MODELS)
    assert cv.n.eq(len(train)).all()
    cv['RMSE']=np.sqrt(cv.SSE/cv.n);cv.to_csv(TABLE/'table23_cv.csv')
    data=new.assign(length=new.CDR3.str.len())
    strata=pd.concat([data.groupby(['Epitope species',col]).length.agg(['size','mean','std']).rename_axis(['virus','level']).reset_index().assign(stratum=col) for col in ['Gene','MHC class']])
    strata.to_csv(TABLE/'table24_strata.csv',index=False)
    x=design(train,True);beta=fit(train,MODELS[1])[0]
    residual=train.CDR3.str.len().to_numpy()-x@beta
    u=pd.DataFrame(x*residual[:,None]).groupby(train.Epitope.to_numpy()).sum().to_numpy()
    n,k=x.shape;g=len(u);bread=np.linalg.inv(x.T@x)
    cov=bread@u.T@u@bread*g/(g-1)*(n-1)/(n-k)
    contrasts=[]
    for i,v in enumerate(VIRUSES):
        w=np.zeros(k);w[4]=1
        if i:w[5+i]=1
        est=w@beta;se=np.sqrt(w@cov@w)
        contrasts.append([v,est,est-1.96*se,est+1.96*se])
    pd.DataFrame(contrasts,columns=['virus','TRB-TRA','low','high']).to_csv(TABLE/'table25_contrasts.csv',index=False)
    plot('fig10_grouped_cv',MODELS,cv.RMSE.tolist(),'Five-fold prediction error on withheld epitopes','aa')
    plot('fig11_transfer',MODELS,scores[scores['sample']=='Out-only'].RMSE.tolist(),'Prediction error on new TCR-epitope pairs','aa')
    plot('fig12_strata',VIRUSES,[v[1] for v in contrasts],'Adjusted TRB minus TRA by viral group','aa')
    print(scores[scores.fold==0].round(5).to_string(index=False));print(cv)
if __name__=='__main__':
    TABLE.mkdir(exist_ok=True,parents=True);FIG.mkdir(exist_ok=True,parents=True);main()
