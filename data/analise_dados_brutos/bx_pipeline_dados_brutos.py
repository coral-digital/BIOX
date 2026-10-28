

# ==================== scripts/parse_ir.py ====================

import glob, os, re, csv, numpy as np, pandas as pd, pickle
rows=[]; specs={}
for f in sorted(glob.glob('/mnt/user-data/uploads/BIOX/IV/*_spectrum.csv')):
    lines=open(f,encoding='utf-8-sig').read().splitlines()
    meta={}; i0=None
    for i,l in enumerate(lines):
        p=[x.strip('"') for x in l.split(';')]
        if p[0]=='Wavenumber': i0=i; break
        if p[0] and p[0] not in meta: meta[p[0]]=p[1]
        elif p[0]: meta[p[0]+'_bg']=p[1]
    if i0 is None: print('NO DATA',f); continue
    d=np.array([[float(x.strip('"')) for x in l.split(';')[:4]] for l in lines[i0+1:] if l.strip()])
    base=os.path.basename(f); m=re.match(r'(B\d+[A-E]?)_(H?ATR)_(\d{8})_(\d{8})(\d{6})',base)
    key=base.replace('_spectrum.csv','')
    rows.append(dict(key=key,blend=m.group(1),cell=m.group(2),date=pd.to_datetime(m.group(3)),time=m.group(5),
        res=float(meta.get('SpectralResolution','nan')),scans=meta.get('NumberOfScans'),mcell=meta.get('MeasuringCell'),
        sid=meta.get('SampleId'),sname=meta.get('SampleName'),dsample=meta.get('DateSample'),bgstate=meta.get('BackgroundValidityState'),
        status=meta.get('MeasurementStatus'),npts=len(d),wmin=d[0,0],wmax=d[-1,0],step=np.median(np.diff(d[:,0]))))
    specs[key]=d
M=pd.DataFrame(rows)
pd.set_option('display.width',250); pd.set_option('display.max_rows',300)
print(M.groupby(['cell','res','mcell','scans']).size())
print(M[['blend','cell','date']].assign(n=1).pivot_table(index='date',columns=['cell','blend'],values='n',aggfunc='sum').fillna(0).astype(int).to_string())
print(M.status.value_counts(), M.bgstate.value_counts())
print(M[M.sname.str.replace('_','')!=M.key.str.split('_').str[:3].str.join('')][['key','sname']])
M.to_pickle('/home/claude/biox/data/ir_meta.pkl'); pickle.dump(specs,open('/home/claude/biox/data/ir_specs.pkl','wb'))


# ==================== scripts/parse_visc.py ====================

import glob, os, re, subprocess, numpy as np, pandas as pd
from scipy import stats
rows=[]; pts=[]
num=lambda s: float(s.replace(',','.'))
for f in sorted(glob.glob('/mnt/user-data/uploads/BIOX/Visco/*/*.pdf')):
    if '202606' in f: continue
    t=subprocess.run(['pdftotext','-layout',f,'-'],capture_output=True,text=True).stdout
    name=os.path.basename(f).replace('.pdf','')
    m=re.match(r'(AGUA|B\d+(?:_[A-C])?)_VISC',name); blend=m.group(1).replace('_','') if m else name
    date=re.search(r'Test Date:\s+(\d\d/\d\d/\d{4})',t).group(1); ttime=re.search(r'Test Time:\s+([\d:]+)',t).group(1)
    mm_=re.search(r'Math Model:\s*(.+)',t); model=mm_.group(1).strip() if mm_ else ''; spindle=re.search(r'Spindle:\s*(\S+)',t).group(1)
    P=[]
    for l in t.splitlines():
        mm=re.match(r'\s*(\d+)\s+([\d,]+)\s+([\d,]+)\s+([\d,]+)\s+([\d,]+)\s+([\d,]+)\s+([\d,]+|EEEE)\s+(\S+)\s+([\d:,]+)\s*$',l)
        if mm: P.append([int(mm.group(1))]+[num(mm.group(i)) if mm.group(i)!='EEEE' else np.nan for i in range(2,8)]+[mm.group(8)])
    P=pd.DataFrame(P,columns=['i','visc','rpm','torque','stress','rate','T','bath'])
    if len(P)==0: print('NO PTS',name); continue
    # Newtonian fit: stress (dyn/cm2) = eta(P)*rate ; 1 P = 100 cP; eta_cP = slope*100
    ok=P.torque>=10
    lr=stats.linregress(P.rate[ok],P.stress[ok]); lr0=np.sum(P.rate[ok]*P.stress[ok])/np.sum(P.rate[ok]**2)
    rows.append(dict(file=name,blend=blend,date=pd.to_datetime(date,dayfirst=True),ttime=ttime,model=model,spindle=spindle,n=len(P),n_ok=ok.sum(),
        visc_mean=P.visc.mean(),visc_last=P.visc.iloc[-1],visc_mean_ok=P.visc[ok].mean(),eta_slope=lr.slope*100,eta_int=lr.intercept,eta_r2=lr.rvalue**2,eta_origin=lr0*100,
        T_mean=P['T'].mean(),T_ok=P['T'][ok].mean(),T_sd=P['T'].std(),T_min=P['T'].min(),T_max=P['T'].max(),T_first=P['T'].iloc[0],T_last=P['T'].iloc[-1],
        tq_min=P.torque.min(),tq_max=P.torque.max(),bath=P.bath.iloc[0],rate_min=P.rate.min(),rate_max=P.rate.max()))
    P['file']=name; P['blend']=blend; P['date']=pd.to_datetime(date,dayfirst=True); pts.append(P)
V=pd.DataFrame(rows); PT=pd.concat(pts)
V.to_csv('data/visc_runs.csv',index=False); PT.to_csv('data/visc_points.csv',index=False)
pd.set_option('display.width',250); pd.set_option('display.max_rows',200)
print(V[['file','date','ttime','n','n_ok','visc_mean','visc_last','eta_slope','eta_int','eta_r2','T_mean','T_sd','T_min','T_max','tq_min','tq_max','bath','rate_min']].round(3).to_string())


# ==================== scripts/parse_ts.py ====================

import glob, os, re, subprocess, numpy as np, pandas as pd
num=lambda s: float(s.replace(',','.'))
rows=[]; pts=[]
for f in sorted(glob.glob('/mnt/user-data/uploads/BIOX/Tensão Super/*/*.pdf')):
    t=subprocess.run(['pdftotext','-layout',f,'-'],capture_output=True,text=True).stdout
    name=os.path.basename(f).replace('.pdf','')
    dt=re.search(r'Date Time\s+(\d\d/\d\d/\d{4}) ([\d:]+)',t)
    liq=re.search(r'Liquid\s+(\S+)',t); dens=re.findall(r'Density:\s+([\d,]+)\s+g/cm',t)
    mean=re.search(r'Mean SFT = ([\d,]+) ± ([\d,]+)',t); mT=re.search(r'Mean Temperature = ([\d,]+)',t)
    # individual readings
    sec=None; P=[]
    for l in t.splitlines():
        if 'Ring push' in l: sec='push'
        if 'Ring pull' in l: sec='pull'
        mm=re.match(r'\s*(\d+)\s+([\d,]+)\s+([\d,]+)\s+([\d,]+)\s+([\d,]+)\s+([\d,]+)\s+([\d,]+)\s*$',l)
        if mm and sec: P.append([sec,int(mm.group(1)),num(mm.group(2)),num(mm.group(3)),num(mm.group(5)),num(mm.group(7))])
    P=pd.DataFrame(P,columns=['dir','i','t','w','sft','T'])
    secsft=re.findall(r'SFT = ([\d,]+) ± ([\d,]+) \[mN/m\] Weight',t)
    m=re.match(r'(B\d+[A-F]?)(_R|_RR|_2)?',name.replace('_R_','_R_'))
    blend=re.match(r'(B\d+[A-F]?)',name).group(1); rep='R' if '_R' in name else ('2' if '_2_' in name else '')
    d=pd.to_datetime(dt.group(1),dayfirst=True) if dt else None
    r=dict(file=name,folder=os.path.basename(os.path.dirname(f)),blend=blend,rep=rep,date=d,time=dt.group(2) if dt else None,liquid=liq.group(1) if liq else None,
           dens=num(dens[0]) if dens else np.nan,mean=num(mean.group(1)) if mean else np.nan,mean_sd=num(mean.group(2)) if mean else np.nan,
           T=num(mT.group(1)) if mT else np.nan,n=len(P),push=num(secsft[0][0]) if len(secsft)>0 else np.nan,pull=num(secsft[1][0]) if len(secsft)>1 else np.nan)
    if len(P):
        r['sft_first']=P.sft.iloc[0]; r['sft_last']=P.sft.iloc[-1]
        for dd in ['push','pull']:
            q=P[P.dir==dd]
            if len(q)>2: r['slope_'+dd]=np.polyfit(q.t,q.sft,1)[0]*60  # mN/m per min
        r['sd_all']=P.sft.std(); r['T_min']=P['T'].min(); r['T_max']=P['T'].max()
    rows.append(r); P['file']=name; pts.append(P)
TS=pd.DataFrame(rows); TS.to_csv('data/ts_runs.csv',index=False); pd.concat(pts).to_csv('data/ts_points.csv',index=False)
pd.set_option('display.width',250); pd.set_option('display.max_rows',200)
print(TS.drop(columns=['folder']).round(3).to_string())


# ==================== scripts/parse_uv.py ====================

import glob, os, re, numpy as np, pandas as pd, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
rows=[]; info=[]
for f in sorted(glob.glob('/mnt/user-data/uploads/BIOX/UV/*.xls*')):
    date=pd.to_datetime(re.search(r'(\d{8})',f).group(1))
    xl=pd.ExcelFile(f)
    gi=pd.read_excel(f,sheet_name='Informações_gerais',header=None)
    temps=[float(re.search(r'Temperatura: ([\d.]+)',str(v)).group(1)) for v in gi.values.ravel() if 'Temperatura:' in str(v)]
    sh=[s for s in xl.sheet_names if s.startswith('Espectro')][0]
    d=pd.read_excel(f,sheet_name=sh,header=None)
    hdr=d.iloc[7].tolist(); data=d.iloc[8:].dropna(how='all')
    for j,h in enumerate(hdr[1:],1):
        if pd.isna(h): continue
        wl=pd.to_numeric(data.iloc[:,0],errors='coerce'); a=pd.to_numeric(data.iloc[:,j],errors='coerce')
        for w,v in zip(wl,a):
            if pd.notna(w) and pd.notna(v): rows.append(dict(date=date,well=str(h),wl=w,A=v))
    info.append(dict(date=date,sheet=sh,T_min=min(temps) if temps else None,T_max=max(temps) if temps else None,n_cols=len([h for h in hdr[1:] if pd.notna(h)])))
U=pd.DataFrame(rows); U.to_csv('data/uv_long.csv',index=False)
print(pd.DataFrame(info).to_string())
print(U.groupby('date').wl.agg(['min','max']))


# ==================== scripts/parse_tad.py ====================

import numpy as np, struct, sys, re
def read_tad(path):
    b=open(path,'rb').read(); cols=[]
    for name in [b'CTimeData',b'CTempData',b'CDTAData',b'CTGAData']:
        j=b.find(name)
        if j<0: raise ValueError(f'{name} not found')
        j+=len(name); n=struct.unpack('<I',b[j+2:j+6])[0]
        cols.append(np.frombuffer(b[j+16:j+16+4*n],dtype='<f4').astype(float))
    m=min(len(c) for c in cols)
    meta={}
    for key,pat in [('w0',rb'(\d+\.\d+)\s*\[?mg'),]: pass
    return np.vstack([c[:m] for c in cols]).T
if __name__=='__main__':
    for f in sys.argv[1:]:
        D=read_tad(f); print(f.split('/')[-1],D.shape,D[0].round(3),D[-1].round(3))


# ==================== scripts/parse_tg_all.py ====================

import glob, os, re, sys, numpy as np, pandas as pd
sys.path.insert(0,'/home/claude/biox/scripts'); from parse_tad import read_tad
from scipy.signal import savgol_filter
base='/mnt/user-data/uploads/BIOX/TG'
files={}
for f in glob.glob(base+'/**/*.txt',recursive=True)+glob.glob(base+'/**/*.tad',recursive=True):
    k=os.path.basename(f).rsplit('.',1)[0]
    if k not in files or f.endswith('.txt'): files[k]=f
rows=[]; curves={}
for k,f in sorted(files.items()):
    if f.endswith('.txt'):
        t=open(f,encoding='latin-1').read()
        D=np.array([[float(x) for x in l.split()] for l in t.split('[Data]')[1].splitlines()[3:] if l.strip() and len(l.split())==4])
        w0h=float(re.search(r'Sample Weight:\s*([\d.]+)',t).group(1)); op=re.search(r'Operator:\s*(.*)',t).group(1).strip()
        flow=re.search(r'Flow Rate:\s*(\S+)',t).group(1); atm=re.search(r'Atmosphere:\s*(\S+)',t).group(1); cell=re.search(r'Cell:\s*(\S+)',t).group(1)
    else:
        D=read_tad(f); w0h=np.nan; op=''; flow=''; atm=''; cell=''
    m=re.match(r'(B\d+[A-F]?)_TG_ar_10gpm_(R_)?(\d{8})',k); blend,rep,date=m.group(1),bool(m.group(2)),pd.to_datetime(m.group(3))
    T=D[:,1]; w=D[:,3]; w0=w[:5].mean(); m_=w/w0*100
    ms=savgol_filter(m_,41,2); dtg=-np.gradient(ms,T); dta=savgol_filter(D[:,2],41,2)
    def Tat(p):
        i=np.where(m_<=100-p)[0]; return T[i[0]] if len(i) else np.nan
    ok=T>40
    r=dict(key=k,src=os.path.splitext(f)[1],blend=blend,rep=rep,date=date,folder=os.path.basename(os.path.dirname(f)),op=op,atm=atm,flow=flow,cell=cell,
           w0=w0,w0_hdr=w0h,T2=Tat(2),T5=Tat(5),T10=Tat(10),T20=Tat(20),T50=Tat(50),T80=Tat(80),T90=Tat(90),res400=m_[-1],
           Tpk=T[ok][np.argmax(dtg[ok])],dtg_max=dtg[ok].max(),
           loss_150=100-np.interp(150,T,m_),loss_200=100-np.interp(200,T,m_),loss_250=100-np.interp(250,T,m_),loss_300=100-np.interp(300,T,m_),
           n=len(D),Tmax=T.max())
    rows.append(r); curves[k]=(T,m_,dtg,dta,D[:,0])
R=pd.DataFrame(rows).sort_values(['date','blend']); R['pct']=R.blend.str.extract(r'B(\d+)')[0].astype(int)
R.to_csv('data/tg_all.csv',index=False); import pickle; pickle.dump(curves,open('data/tg_curves.pkl','wb'))
pd.set_option('display.width',250); pd.set_option('display.max_rows',200)
print(R[['key','src','op','atm','flow','cell','w0','w0_hdr','T5','T10','T50','T90','Tpk','res400','n']].round(2).to_string())


# ==================== scripts/tg_analysis.py ====================

import pickle, numpy as np, pandas as pd, statsmodels.formula.api as smf, statsmodels.api as sm
from scipy import stats
from scipy.signal import savgol_filter
R=pd.read_csv('data/tg_all.csv',parse_dates=['date']); CV=pickle.load(open('data/tg_curves.pkl','rb'))
order=['B0','B10','B20','B30','B40','B50','B100']
# derivative vs time & DTA features
f=[]
for _,r in R.iterrows():
    T,m,dtg,dta,t=CV[r.key]
    ms=savgol_filter(m,61,2); rate=-np.gradient(ms,t)*60  # %/min
    i=np.argmax(rate); 
    dta_s=savgol_filter(dta,61,2); base=np.interp(60,T,dta_s)
    w=(T>280)&(T<395); j=np.argmax(dta_s[w]); 
    f.append(dict(key=r.key,Tpk_dtg=T[i],rate_max=rate[i],dta60=base,Tpk_dta=T[w][j],dta_pk=dta_s[w][j]-base,T0=T[0]))
R=R.merge(pd.DataFrame(f),on='key')
main=R[R.blend.isin(order)&~R.rep].copy()
# classify shifted runs: T50 vs blend median (robust)
ref=main[main.date<='2026-08-07'].groupby('blend').T50.mean(); main['T50_ref']=main.blend.map(ref)
main['dT50']=main.T50-main.T50_ref; main['shift']=main.dT50<-25
print('referência (13/07–07/08):',ref.round(1).to_dict())
R['shift']=R.key.map(main.set_index('key')['shift'])
pd.set_option('display.width',250); pd.set_option('display.max_rows',200)
print(main.pivot_table(index='date',columns='blend',values='T50')[order].round(0).to_string())
print(main.pivot_table(index='date',columns='blend',values='shift',aggfunc='first')[order].to_string())
print('shifted runs:',int(main['shift'].sum()),'of',len(main),'; by blend',main.groupby('blend')['shift'].sum().to_dict())
print('dT50 of shifted: median %.0f range %.0f..%.0f'%(main[main['shift']].dT50.median(),main[main['shift']].dT50.min(),main[main['shift']].dT50.max()))
print('normal runs dT50 sd %.1f'%main[~main['shift']].dT50.std())
# what distinguishes shifted? mass, T0, dta baseline, operator
for v in ['w0','T0','dta60','res400','rate_max']:
    a=main[main['shift']][v]; b=main[~main['shift']][v]; print(f'{v}: shifted {a.median():.2f} vs normal {b.median():.2f}  MW p={stats.mannwhitneyu(a,b).pvalue:.3g}')
print(pd.crosstab(main.op.replace('', 'tad(sem cabeçalho)'),main['shift']))
# composition on normal runs
N=main[~main['shift']]
for v in ['T10','T50','T90']:
    g=N.groupby('pct')[v].mean(); l=stats.linregress(N.pct,N[v]); print(v,'slope/%%B %.3f R2(all normal runs) %.3f'%(l.slope,l.rvalue**2), g.round(1).to_dict())
# MDC on normal runs with blend + date (unbalanced) model, mass covariate
m=smf.ols('T50 ~ C(blend) + C(date) + w0',N.assign(date=N.date.dt.strftime('%m%d'))).fit(); s=np.sqrt(m.mse_resid); print('T50 additive model resid sd %.1f, MDC %.1f, w0 coef %.2f p=%.3f'%(s,1.96*np.sqrt(2)*s,m.params['w0'],m.pvalues['w0']))
a=sm.stats.anova_lm(m,typ=2); a['pct']=100*a.sum_sq/a.sum_sq.sum(); print(a.round(3))
m2=smf.ols('T50 ~ C(blend) + w0',N).fit(); s2=np.sqrt(m2.mse_resid); print('T50 blend+mass only: sd %.1f MDC %.1f'%(s2,1.96*np.sqrt(2)*s2))
m3=smf.ols('T50 ~ C(blend)',N).fit(); s3=np.sqrt(m3.mse_resid); print('T50 blend only: sd %.1f MDC %.1f'%(s3,1.96*np.sqrt(2)*s3))
# trends (normal runs) per blend
print('\nTrends on normal runs (Theil-Sen per week, MK p):')
t0=pd.Timestamp('2026-07-13')
for b in order:
    s_=N[N.blend==b].sort_values('date'); w=(s_.date-t0).dt.days/7
    for v in ['T10','T50','Tpk_dta']:
        sl,ic,lo,hi=stats.theilslopes(s_[v],w); kt=stats.kendalltau(w,s_[v])
        print(f'  {b:5s} {v:8s} n={len(s_):2d} sen={sl:+.2f}/wk [{lo:+.2f},{hi:+.2f}]  delta12wk={sl*12:+.1f}  MK p={kt.pvalue:.3f}')
# all runs (incl shifted) trend for B100, to show what naive analysis gives
s_=main[main.blend=='B100'].sort_values('date'); w=(s_.date-t0).dt.days/7; sl=stats.theilslopes(s_.T50,w); print('B100 all runs T50 sen %.2f/wk MK p=%.3f'%(sl[0],stats.kendalltau(w,s_.T50).pvalue))
# shifted fraction over time
print(main.groupby('date')['shift'].sum().to_dict())
R.to_csv('data/tg_all_feat.csv',index=False); main.to_csv('data/tg_main.csv',index=False)


# ==================== scripts/tg_final.py ====================

import numpy as np, pandas as pd, statsmodels.formula.api as smf, statsmodels.api as sm, pickle
from scipy import stats
M=pd.read_csv('data/tg_main.csv',parse_dates=['date']); N=M[~M['shift']].copy(); N['ds']=N.date.dt.strftime('%m%d')
m=smf.ols('T50 ~ C(blend) + C(ds)',N).fit(); s=np.sqrt(m.mse_resid); MDC=1.96*np.sqrt(2)*s
a=sm.stats.anova_lm(m,typ=2); tot=a.sum_sq.sum()
g=N.groupby('pct').T50.mean(); sens=np.polyfit(g.index,g.values,1)[0]
print('TG T50 normal runs: s=%.2f MDC=%.1f sens=%.3f minB=%.0f comp=%.1f date=%.1f resid=%.1f'%(s,MDC,sens,MDC/sens,100*a.sum_sq['C(blend)']/tot,100*a.sum_sq['C(ds)']/tot,100*a.sum_sq['Residual']/tot))
# naive (all runs) decomposition for contrast
Ma=M.assign(ds=M.date.dt.strftime('%m%d')); ma=smf.ols('T50 ~ C(blend) + C(ds)',Ma).fit(); aa=sm.stats.anova_lm(ma,typ=2); ta=aa.sum_sq.sum(); sa=np.sqrt(ma.mse_resid)
print('TG T50 ALL runs: comp=%.1f date=%.1f resid=%.1f MDC=%.1f'%(100*aa.sum_sq['C(blend)']/ta,100*aa.sum_sq['C(ds)']/ta,100*aa.sum_sq['Residual']/ta,1.96*np.sqrt(2)*sa))
# performance + trend rows
P=pd.read_csv('data/performance.csv'); P=P[P['var']!='T50_tg']
P=pd.concat([P,pd.DataFrame([dict(tecnica='TG T50 (°C), corridas normais',var='T50_tg',n_datas=N.ds.nunique(),s_rep=s,MDC=MDC,sens_por_pctB=sens,minB=MDC/sens,faixa_B0_B100=g.iloc[-1]-g.iloc[0])])]); P.to_csv('data/performance.csv',index=False)
T=pd.read_csv('data/trends_mdc.csv'); T=T[~T.tecnica.str.startswith('TG')]
t0=pd.Timestamp('2026-07-13'); rows=[]
for b in ['B0','B50','B100']:
    q=N[N.blend==b].sort_values('date'); w=(q.date-t0).dt.days/7; sl,ic,lo,hi=stats.theilslopes(q.T50,w,0.95); span=w.max()-w.min()
    rows.append(dict(tecnica='TG T50 (°C), corridas normais',blend=b,n=len(q),semanas=span,delta=sl*span,lo=lo*span,hi=hi*span,MDC=MDC,delta_MDC=sl*span/MDC,maxabsCI_MDC=max(abs(lo),abs(hi))*span/MDC,MK_p=stats.kendalltau(w,q.T50).pvalue))
T=pd.concat([T,pd.DataFrame(rows)]); T.to_csv('data/trends_mdc.csv',index=False); print(pd.DataFrame(rows).round(3).to_string())
D=pd.read_csv('data/variance_decomp.csv'); D=D[~D['var'].str.startswith('TG')]
D=pd.concat([D,pd.DataFrame([dict(var='TG T50, corridas normais',n=len(N),weeks=N.ds.nunique(),comp=100*a.sum_sq['C(blend)']/tot,date=100*a.sum_sq['C(ds)']/tot,resid=100*a.sum_sq['Residual']/tot,sd_resid=s,MDC=MDC,span_B0_B100=g.iloc[-1]-g.iloc[0],span_over_MDC=(g.iloc[-1]-g.iloc[0])/MDC)])])
D.to_csv('data/variance_decomp.csv',index=False); print(D[['var','comp','date','resid','span_over_MDC']].round(1).to_string())
# residual correlation of TG T50 with other techniques (weekly merge by nearest week)
W=pd.read_csv('data/weekly_merged.csv'); N['w']=((N.date-pd.Timestamp('2026-07-20')).dt.days//7)
X=W.merge(N[['blend','w','T50']],on=['blend','w'],how='inner'); X=X[(X.valid==True)].dropna(subset=['eta_slope','A_CO','T50'])
for c in ['eta_slope','A_CO','T50']: X[c+'_r']=smf.ols(f'{c} ~ C(blend)+C(w)',X).fit().resid
print('n=%d resid r(T50,visc)=%.2f r(T50,A_CO)=%.2f; pooled r(T50,visc)=%.2f'%(len(X),stats.pearsonr(X.T50_r,X.eta_slope_r)[0],stats.pearsonr(X.T50_r,X.A_CO_r)[0],stats.pearsonr(X.T50,X.eta_slope)[0]))


# ==================== scripts/ir_indices.py ====================

import pickle, numpy as np, pandas as pd
from scipy.ndimage import gaussian_filter1d
M=pd.read_pickle('data/ir_meta.pkl'); S=pickle.load(open('data/ir_specs.pkl','rb'))
grid=np.arange(650,4000.1,1.0)
def on_grid(k):
    d=S[k]; x,y=d[:,0],d[:,1]; dx=np.median(np.diff(x))
    if M.set_index('key').loc[k,'res']==2: y=gaussian_filter1d(y,2.0/dx)
    return np.interp(grid,x,y)
X=np.array([on_grid(k) for k in M.key]); np.save('data/ir_X.npy',X); np.save('data/ir_grid.npy',grid)
def area(y,a,b,base=None):
    m=(grid>=a)&(grid<=b); x=grid[m]; yy=y[m]
    bl=np.interp(x,[x[0],x[-1]],[yy[:3].mean(),yy[-3:].mean()]) if base is None else 0
    return np.trapezoid(yy-bl,x)
def height(y,c,a,b,w=3):
    m=(grid>=a)&(grid<=b); x=grid[m]; yy=y[m]; bl=np.interp(c,[a,b],[y[(grid>=a-w)&(grid<=a+w)].mean(),y[(grid>=b-w)&(grid<=b+w)].mean()])
    return y[(grid>=c-1)&(grid<=c+1)].max()-bl
R=[]
for i,(k,r) in enumerate(M.iterrows()):
    y=X[i]
    d=dict(key=r.key)
    d['A_CO']=area(y,1680,1800)            # ester C=O
    d['A_CH']=area(y,2780,3050)            # C-H stretch
    d['A_1460']=area(y,1415,1500)          # CH2/CH3 bend (+ O-CH3 1436)
    d['A_CO_1170']=area(y,1140,1215)       # C-O ester
    d['h3008']=height(y,3008,2995,3020)    # cis =C-H
    d['h2925']=height(y,2924,2780,3050)
    d['A_OH']=area(y,3150,3440)+area(y,3500,3650)  # exclude 3470 C=O overtone
    d['h_trans']=height(y,968,940,1000)    # isolated trans C=C
    d['h_tt987']=height(y,987,940,1000)
    # carbonyl shoulder: absorbance at 1715 relative to 1742 (after linear baseline 1680-1800)
    m=(grid>=1680)&(grid<=1800); bl=np.interp(grid,[1680,1800],[y[grid==1680][0],y[grid==1800][0]])
    yc=y-bl; d['r1715']=yc[grid==1715][0]/yc[(grid>=1735)&(grid<=1750)].max(); d['r1725']=yc[grid==1725][0]/yc[(grid>=1735)&(grid<=1750)].max()
    pk=yc[(grid>=1735)&(grid<=1750)].max(); mm=(grid>=1690)&(grid<=1790); above=grid[mm][yc[mm]>=pk/2]; d['fwhm_CO']=above.max()-above.min()
    d['nu_CO']=grid[(grid>=1730)&(grid<=1755)][np.argmax(yc[(grid>=1730)&(grid<=1755)])]
    R.append(d)
F=M.merge(pd.DataFrame(R),on='key')
F['pct']=F.blend.str.extract(r'B(\d+)')[0].astype(int)
F['CO_CH']=F.A_CO/F.A_CH; F['CO_1460']=F.A_CO/F.A_1460; F['u3008']=F.h3008/F.h2925; F['OH_CH']=F.A_OH/F.A_CH; F['trans_CO']=F.h_trans/F.A_CO
F.to_pickle('data/ir_feat.pkl')
pd.set_option('display.width',250); pd.set_option('display.max_rows',300)
cols=['A_CO','A_CH','CO_CH','u3008','r1715','r1725','fwhm_CO','nu_CO','OH_CH','h_trans']
for cell in ['ATR','HATR']:
    print('=====',cell)
    sub=F[(F.cell==cell)&(F.blend=='B100')].sort_values('date')
    print(sub[['date','res']+cols].round(4).to_string())


# ==================== scripts/ir_co.py ====================

import numpy as np, pandas as pd, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy import stats
import statsmodels.formula.api as smf
F=pd.read_pickle('data/ir_feat.pkl'); X=np.load('data/ir_X.npy'); grid=np.load('data/ir_grid.npy')
F['idx']=range(len(F)); F['week']=(F.date-pd.Timestamp('2026-07-22')).dt.days/7; F['res4']=(F.res==4).astype(int)
order=['B10','B20','B30','B40','B50','B100']
A=F[(F.cell=='ATR')&F.blend.isin(order)].copy()
print('ATR r1715 by blend/date'); print(A.pivot_table(index='date',columns='blend',values='r1715')[order].round(4).to_string())
print('ATR r1725'); print(A.pivot_table(index='date',columns='blend',values='r1725')[order].round(4).to_string())
for v in ['r1715','r1725']:
    print('\n',v)
    for b in order:
        s=A[A.blend==b].sort_values('date')
        m=smf.ols(f'{v} ~ week + res4',s).fit(); kt=stats.kendalltau(s.week,s[v])
        s2=s[s.res==2]; lr=stats.linregress(s2.week,s2[v])
        print(f'{b:5s} slope/wk {m.params.week*1e4:7.2f}e-4 p={m.pvalues.week:.4f} step(res4)={m.params.res4*1e4:6.1f}e-4 p={m.pvalues.res4:.3f} | MK tau={kt.statistic:.2f} p={kt.pvalue:.4f} | only 2cm-1: slope {lr.slope*1e4:.2f}e-4 p={lr.pvalue:.4f} n={len(s2)}')
# difference spectra B100 ATR: mean last 3 vs first 3, peak-normalized C=O region
fig,ax=plt.subplots(1,3,figsize=(18,5))
for b,c in zip(order,plt.cm.viridis(np.linspace(0,1,6))):
    s=A[A.blend==b].sort_values('date'); m=(grid>=1650)&(grid<=1820)
    Y=X[s.idx.values][:,m]; bl=np.linspace(0,1,m.sum())[None,:]*(Y[:,-1:]-Y[:,:1])+Y[:,:1]; Y=Y-bl; Y=Y/Y.max(1,keepdims=True)
    early=Y[:3].mean(0); late=Y[-3:].mean(0)
    ax[0].plot(grid[m],late-early,color=c,label=b)
    if b=='B100':
        for j,(i,r) in enumerate(s.iterrows()): ax[1].plot(grid[m],Y[j]-Y[0],color=plt.cm.turbo(j/len(s)),label=r.date.strftime('%d/%m'))
ax[0].axhline(0,color='k',lw=.5); ax[0].set_xlim(1820,1650); ax[0].legend(); ax[0].set_title('ATR: C=O peak-normalized, mean(last 3) - mean(first 3)')
ax[1].set_xlim(1820,1650); ax[1].legend(fontsize=6); ax[1].set_title('B100 ATR: each date - 22/07 (peak-normalized)')
for b,c in zip(order,plt.cm.viridis(np.linspace(0,1,6))):
    s=A[A.blend==b].sort_values('date'); ax[2].plot(s.date,s.r1715,'o-',color=c,label=b)
ax[2].axvline(pd.Timestamp('2026-09-21'),color='r',ls='--'); ax[2].set_title('r1715 (A1715/A1742) ATR'); ax[2].legend()
plt.tight_layout(); plt.savefig('fig/ir_co.png',dpi=70)


# ==================== scripts/ir_pca.py ====================

import numpy as np, pandas as pd, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy import stats
F=pd.read_pickle('data/ir_feat.pkl'); X=np.load('data/ir_X.npy'); grid=np.load('data/ir_grid.npy')
F['idx']=range(len(F)); F['week']=(F.date-pd.Timestamp('2026-07-22')).dt.days/7
# ---- composition calibration (ATR, area C=O)
A=F[(F.cell=='ATR')].copy()
main=A[~A.blend.isin(['B10A','B10B','B10C'])]
lr=stats.linregress(main.pct,main.A_CO); print('ATR A_CO vs %%B: slope %.4f int %.4f R2 %.4f'%(lr.slope,lr.intercept,lr.rvalue**2))
A['pct_hat']=(A.A_CO-lr.intercept)/lr.slope
print(A.groupby('blend').pct_hat.agg(['mean','std','min','max','count']).round(2))
# quadratic?
c=np.polyfit(main.pct,main.A_CO,2); print('quad coefs',c.round(5))
H=F[(F.cell=='HATR')]; lrh=stats.linregress(H.pct,H.A_CO); print('HATR A_CO R2 %.4f'%lrh.rvalue**2)
# ---- PCA ATR
m=((grid>=700)&(grid<=1800))|((grid>=2800)&(grid<=3050))
def pca(Y,k=5):
    Yc=Y-Y.mean(0); U,s,Vt=np.linalg.svd(Yc,full_matrices=False); ev=s**2/np.sum(s**2); return U[:,:k]*s[:k],Vt[:k],ev[:k]
sub=A[~A.blend.isin(['B10A','B10B','B10C'])].copy()
Y=X[sub.idx.values][:,m]
# baseline offset removal: subtract min in 1800-2000? use per-spectrum offset at 1850-1900 & 2000 region
off=np.array([X[i][(grid>=1850)&(grid<=1950)].mean() for i in sub.idx]); Y=Y-off[:,None]
T,P,ev=pca(Y); print('Global PCA ATR EV%',(ev*100).round(2))
for j in range(4):
    print(f'PC{j+1}: r(score,%B)={stats.pearsonr(T[:,j],sub.pct)[0]:.3f}  r(score,week)={stats.pearsonr(T[:,j],sub.week)[0]:.3f}')
# within-blend centred PCA
Yw=Y.copy()
for b in sub.blend.unique():
    ii=(sub.blend==b).values; Yw[ii]-=Yw[ii].mean(0)
Tw,Pw,evw=pca(Yw); print('Within-blend PCA EV%',(evw*100).round(2))
sub['w1'],sub['w2'],sub['w3']=Tw[:,0],Tw[:,1],Tw[:,2]
for j in ['w1','w2','w3']:
    print(j,'r(week)=%.2f'%stats.pearsonr(sub[j],sub.week)[0],' by blend r(week):',{b:round(stats.pearsonr(g[j],g.week)[0],2) for b,g in sub.groupby('blend')}, ' res r=%.2f'%stats.pearsonr(sub[j],sub.res)[0])
fig,ax=plt.subplots(2,3,figsize=(20,10)); ax=ax.ravel()
sc=ax[0].scatter(T[:,0],T[:,1],c=sub.pct,cmap='viridis'); ax[0].set_title(f'Global PCA ATR: PC1 {ev[0]*100:.1f}% vs PC2 {ev[1]*100:.1f}%'); plt.colorbar(sc,ax=ax[0],label='%B')
ax[1].plot(grid[m],P[0],'.',ms=1,label='PC1'); ax[1].plot(grid[m],P[1],'.',ms=1,label='PC2'); ax[1].legend(); ax[1].set_title('loadings'); ax[1].invert_xaxis()
for b,c in zip(['B0','B10','B20','B30','B40','B50','B100'],plt.cm.viridis(np.linspace(0,1,7))):
    g=sub[sub.blend==b].sort_values('date'); ax[2].plot(g.date,g.w1,'o-',color=c,label=b); ax[3].plot(g.date,g.w2,'o-',color=c,label=b)
ax[2].set_title(f'within-blend PC1 ({evw[0]*100:.1f}%) vs date'); ax[3].set_title(f'within-blend PC2 ({evw[1]*100:.1f}%)'); ax[2].legend(fontsize=7)
ax[4].plot(grid[m],Pw[0],'.',ms=1,label='wPC1'); ax[4].plot(grid[m],Pw[1],'.',ms=1,label='wPC2'); ax[4].invert_xaxis(); ax[4].legend(); ax[4].set_title('within-blend loadings')
ax[5].scatter(A.pct,A.pct_hat,c=A.week,cmap='turbo'); ax[5].plot([0,100],[0,100],'k--'); ax[5].set_title('FTIR-predicted %B vs nominal'); 
plt.tight_layout(); plt.savefig('fig/ir_pca.png',dpi=70)
sub.to_pickle('data/ir_atr_pca.pkl')


# ==================== scripts/ir_copca.py ====================

import numpy as np, pandas as pd, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy import stats
from scipy.signal import savgol_filter
F=pd.read_pickle('data/ir_feat.pkl'); X=np.load('data/ir_X.npy'); grid=np.load('data/ir_grid.npy')
F['idx']=range(len(F)); F['week']=(F.date-pd.Timestamp('2026-07-22')).dt.days/7
m=(grid>=1680)&(grid<=1800)
def prep(i):
    y=X[i][m]; bl=np.linspace(y[:3].mean(),y[-3:].mean(),m.sum()); y=y-bl
    y=savgol_filter(y,9,2)  # damp water-vapour spikes
    return y/np.trapezoid(y,grid[m])
out={}
fig,ax=plt.subplots(1,3,figsize=(20,5))
for cell in ['ATR']:
    sub=F[(F.cell==cell)&F.blend.isin(['B10','B20','B30','B40','B50','B100'])].copy()
    Y=np.array([prep(i) for i in sub.idx])
    Yw=Y.copy()
    for b in sub.blend.unique():
        ii=(sub.blend==b).values; Yw[ii]-=Yw[ii].mean(0)
    U,s,Vt=np.linalg.svd(Yw,full_matrices=False); ev=s**2/np.sum(s**2); T=U*s
    print(cell,'C=O within-blend PCA EV%',(ev[:4]*100).round(1))
    sub['c1']=T[:,0]; sub['c2']=T[:,1]
    sgn=np.sign(stats.pearsonr(sub[sub.blend=='B100'].c1,sub[sub.blend=='B100'].week)[0]); sub['c1']*=sgn; Vt[0]*=sgn
    for b,g in sub.groupby('blend'):
        kt=stats.kendalltau(g.week,g.c1); lr=stats.linregress(g.week,g.c1)
        print(f'  {b:5s} c1 vs week: r={lr.rvalue:.2f} p={lr.pvalue:.4f} MK p={kt.pvalue:.4f} slope={lr.slope:.5f}')
    for b,c in zip(['B10','B20','B30','B40','B50','B100'],plt.cm.viridis(np.linspace(0,1,6))):
        g=sub[sub.blend==b].sort_values('date'); ax[0].plot(g.date,g.c1,'o-',color=c,label=b)
    ax[0].axvline(pd.Timestamp('2026-09-21'),color='r',ls='--'); ax[0].legend(); ax[0].set_title(f'C=O shape PC1 ({ev[0]*100:.0f}%), within-blend')
    ax[1].plot(grid[m],Vt[0],label='PC1 loading'); ax[1].plot(grid[m],Y[sub.blend.values=='B100'].mean(0)/Y.max()*Vt[0].max(),'k:',label='B100 C=O (scaled)'); ax[1].invert_xaxis(); ax[1].legend()
    sub.to_pickle('data/ir_co_pca.pkl')
# slope vs %B
sl=sub.groupby('pct').apply(lambda g: stats.linregress(g.week,g.c1).slope)
ax[2].plot(sl.index,sl.values,'o-'); ax[2].set_xlabel('%B'); ax[2].set_ylabel('slope of C=O PC1 per week'); ax[2].axhline(0,color='k',lw=.5)
print(sl)
plt.tight_layout(); plt.savefig('fig/ir_copca.png',dpi=70)


# ==================== scripts/integrate.py ====================

import numpy as np, pandas as pd, statsmodels.formula.api as smf, statsmodels.api as sm
from scipy import stats
pd.set_option('display.width',250); pd.set_option('display.max_columns',40)
order=['B0','B10','B20','B30','B40','B50','B100']
wk=lambda d: (pd.to_datetime(d)-pd.Timestamp('2026-07-20')).dt.days//7   # week index (Mon 20/07 = 0)
# --- viscosity
V=pd.read_csv('data/visc_runs.csv',parse_dates=['date']); V=V[V.blend.isin(order)&(V.date>='2026-07-20')].copy()
V['valid']=V.date<='2026-09-20'; V['w']=wk(V.date)
v=V[['blend','w','date','visc_last','eta_slope','eta_int','valid']].rename(columns={'date':'d_visc'})
# --- surface tension
T=pd.read_csv('data/ts_runs.csv',parse_dates=['date']); T=T[T.blend.isin(order)&(T.date>='2026-07-20')].copy()
T['ok']=T['mean'].between(20,32)
T=T.sort_values(['blend','date','ok','rep']).groupby(['blend','date'],as_index=False).last()
T['w']=wk(T.date); t=T[['blend','w','date','mean','ok','slope_push']].rename(columns={'date':'d_ts','mean':'ts','slope_push':'ts_decay'})
# --- FTIR ATR
F=pd.read_pickle('data/ir_feat.pkl'); F=F[(F.cell=='ATR')&F.blend.isin(order)].sort_values('time').groupby(['blend','date']).last().reset_index()
F['w']=wk(F.date); f=F[['blend','w','date','A_CO','r1715','r1725','u3008','CO_CH','res']].rename(columns={'date':'d_ir'})
# --- UV
U=pd.read_csv('data/uv_feat.csv',parse_dates=['date']); U=U[U.date>='2026-07-20'].copy(); U['w']=wk(U.date); U['r450_400']=U.A450/U.A400
u=U[['blend','w','date','A450','A400','r450_400']].rename(columns={'date':'d_uv'})
W=v.merge(t,on=['blend','w'],how='outer').merge(f,on=['blend','w'],how='outer').merge(u,on=['blend','w'],how='outer')
W['pct']=W.blend.str[1:].astype(int); W=W.sort_values(['pct','w'])
W.to_csv('data/weekly_merged.csv',index=False)
print(W.groupby('w')[['d_visc','d_ts','d_ir','d_uv']].first())
# --- variance decomposition (additive blend + week), per variable
def decomp(df,var,label):
    d=df.dropna(subset=[var]); nb=d.blend.nunique(); d=d[d.groupby('w').blend.transform('count')==nb]
    m=smf.ols(f'{var} ~ C(blend) + C(w)',d).fit(); a=sm.stats.anova_lm(m,typ=2); tot=a.sum_sq.sum()
    sd=np.sqrt(m.mse_resid)
    rng=d.groupby('blend')[var].mean(); span=rng.max()-rng.min()
    return dict(var=label,n=len(d),weeks=d.w.nunique(),comp=100*a.sum_sq['C(blend)']/tot,date=100*a.sum_sq['C(w)']/tot,resid=100*a.sum_sq['Residual']/tot,sd_resid=sd,MDC=1.96*np.sqrt(2)*sd,span_B0_B100=span,span_over_MDC=span/(1.96*np.sqrt(2)*sd))
rows=[decomp(W,'visc_last','Viscosidade (planilha: ponto 330 s-1), todas as datas'),
      decomp(W[W.valid==True],'visc_last','Viscosidade ponto 330 s-1, até 17/09'),
      decomp(W[W.valid==True],'eta_slope','Viscosidade newtoniana (inclinação), até 17/09'),
      decomp(W[W.ok==True],'ts','Tensão superficial (sem falhas grosseiras)'),
      decomp(W,'A_CO','FTIR área C=O (ATR)'),
      decomp(W[W.pct>0],'r1715','FTIR ombro C=O A1715/A1742'),
      decomp(W,'A450','UV-Vis A450 (carotenoides)'),
      decomp(W[W.pct>0],'r450_400','UV-Vis razão A450/A400')]
D=pd.DataFrame(rows); print(D.round(3).to_string())
D.to_csv('data/variance_decomp.csv',index=False)
# --- B100 trends per technique
print('\nB100 trends (Theil-Sen per week, Mann-Kendall p):')
for var,cond in [('eta_slope',W.valid==True),('visc_last',W.pct>=0),('ts',W.ok==True),('A_CO',W.pct>=0),('r1715',W.pct>=0),('A450',W.pct>=0),('r450_400',W.pct>=0)]:
    for b in ['B0','B50','B100']:
        s=W[(W.blend==b)&cond].dropna(subset=[var])
        if len(s)<5 or s[var].std()==0: continue
        sen=stats.theilslopes(s[var],s.w); kt=stats.kendalltau(s.w,s[var])
        print(f'  {var:10s} {b:5s} n={len(s):2d} sen={sen[0]:+.4f}/wk ({100*sen[0]/s[var].mean():+.2f}%/wk) MK p={kt.pvalue:.3f}')
# --- correlations: pooled vs within-blend (residual)
cols=['eta_slope','ts','A_CO','r1715','A450']
d=W[(W.valid==True)&(W.ok==True)].dropna(subset=cols)
print('\nN pooled =',len(d))
print('Pooled Pearson:\n',d[cols].corr().round(2))
R=d.copy()
for c in cols: R[c]=smf.ols(f'{c} ~ C(blend)+C(w)',d).fit().resid
print('Residual (blend+week removed) Pearson:\n',R[cols].corr().round(2))
n=len(d); print('|r| crit (p<.05) for residual ~',round(1.96/np.sqrt(n-7-d.w.nunique()),2))


# ==================== scripts/performance.py ====================

import numpy as np, pandas as pd, statsmodels.formula.api as smf
from scipy import stats
W=pd.read_csv('data/weekly_merged.csv')
order=['B0','B10','B20','B30','B40','B50','B100']
def mdc(d,var):
    nb=d.blend.nunique(); d=d[d.groupby('w').blend.transform('count')==nb]
    m=smf.ols(f'{var} ~ C(blend)+C(w)',d).fit(); s=np.sqrt(m.mse_resid); return 1.96*np.sqrt(2)*s, s
specs=[('Viscosidade newtoniana (cP), até 17/09','eta_slope',W.valid==True,True),
       ('Tensão superficial (mN/m)','ts',W.ok==True,True),
       ('FTIR área C=O (ATR)','A_CO',W.pct>=0,True),
       ('FTIR ombro C=O A1715/A1742','r1715',W.pct>0,False),
       ('UV-Vis A450','A450',W.pct>=0,True),
       ('UV-Vis A450/A400','r450_400',W.pct>0,False)]
rows=[]; trend=[]
for lab,var,cond,comp in specs:
    d=W[cond].dropna(subset=[var]); M,s=mdc(d,var)
    means=d.groupby('pct')[var].mean()
    sens=np.polyfit(means.index,means.values,1)[0] if comp else np.nan
    r=dict(tecnica=lab,var=var,n_datas=d.w.nunique(),s_rep=s,MDC=M,sens_por_pctB=sens,minB=M/abs(sens) if comp else np.nan,
           faixa_B0_B100=means.iloc[-1]-means.iloc[0] if 0 in means.index else means.iloc[-1]-means.iloc[0])
    for b in ['B0','B50','B100']:
        s_=d[d.blend==b].sort_values('w')
        if len(s_)<5 or s_[var].std()==0: continue
        sl,ic,lo,hi=stats.theilslopes(s_[var],s_.w,0.95); span=s_.w.max()-s_.w.min()
        mk=stats.kendalltau(s_.w,s_[var]).pvalue
        trend.append(dict(tecnica=lab,blend=b,n=len(s_),semanas=span,delta=sl*span,lo=lo*span,hi=hi*span,MDC=M,delta_MDC=sl*span/M,maxabsCI_MDC=max(abs(lo),abs(hi))*span/M,MK_p=mk))
    rows.append(r)
P=pd.DataFrame(rows); T=pd.DataFrame(trend)
pd.set_option('display.width',250); print(P.round(4).to_string()); print(T.round(3).to_string())
P.to_csv('data/performance.csv',index=False); T.to_csv('data/trends_mdc.csv',index=False)
# TG replicate-based
TG=pd.read_csv('data/tg_feat.csv'); r=TG[TG.blend.str.startswith('B10')]
print('TG B10 reps T50:',r[['blend','date','w0','T50']].to_string()); sd=r.T50.std(); print('TG T50 sd %.1f MDC %.1f'%(sd,1.96*np.sqrt(2)*sd))
s=TG[TG.date.astype(str).str.startswith('202607')&TG.blend.isin(order)&(TG.date.astype(str)>='20260730')]
s=s.assign(pct=s.blend.str[1:].astype(int)); print(s[['blend','T50','w0']]); print('T50 slope per %%B: %.3f'%np.polyfit(s.pct,s.T50,1)[0])
# B100-B0 TS differential
ts=W[(W.ok==True)].pivot_table(index='w',columns='blend',values='ts'); dlt=(ts['B100']-ts['B0']).dropna(); print('TS B100-B0 by week:',dlt.round(2).to_dict())
sl,ic,lo,hi=stats.theilslopes(dlt.values,dlt.index.values,0.95); print('diff slope %.3f/wk CI [%.3f,%.3f], MK p=%.3f'%(sl,lo,hi,stats.kendalltau(dlt.index,dlt.values).pvalue))


# ==================== scripts/figures.py ====================

import numpy as np, pandas as pd, pickle, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
import matplotlib.dates as mdates
from scipy import stats

from matplotlib.ticker import FuncFormatter
import matplotlib.dates as _md
def _cf(v,p): 
    s=f'{v:.6g}'; return s.replace('.',',').replace('-','−')
def commas(fig):
    for a in fig.axes:
        for axis in (a.xaxis,a.yaxis):
            if isinstance(axis.get_major_formatter(),_md.DateFormatter) or axis.get_major_formatter().__class__.__name__ in ('FixedFormatter','StrMethodFormatter'): continue
            if axis.get_major_formatter().__class__.__name__=='ScalarFormatter': axis.set_major_formatter(FuncFormatter(_cf))
_savefig=plt.savefig
def _sv(*a,**k):
    commas(plt.gcf()); return _savefig(*a,**k)
plt.savefig=_sv
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False,
    'axes.edgecolor':'#8a8984','axes.labelcolor':'#0b0b0b','xtick.color':'#52514e','ytick.color':'#52514e','axes.grid':True,'grid.color':'#e6e5e0','grid.linewidth':0.6,'axes.titleweight':'bold','axes.titlesize':11})
order=['B0','B10','B20','B30','B40','B50','B100']
ramp=['#86b6ef','#5598e7','#2a78d6','#256abf','#1c5cab','#184f95','#0d366b']; C=dict(zip(order,ramp))
CRIT='#d03b3b'; ORANGE='#eb6834'; GRAY='#8a8984'; TXT2='#52514e'
fmt=mdates.DateFormatter('%d/%m')
_q={}
def endlabel(ax,x,y,txt,c,gap=None):
    _q.setdefault(id(ax),(ax,[],[]))[1].append((x,y,txt)); 
    if gap: _q[id(ax)][2].append(gap)
def flush(ax):
    if id(ax) not in _q: return
    _,items,gaps=_q.pop(id(ax)); rng=ax.get_ylim(); g=gaps[0] if gaps else 0.035*(rng[1]-rng[0])
    items=sorted(items,key=lambda t:t[1]); ys=[t[1] for t in items]
    for _ in range(200):
        moved=False
        for i in range(1,len(ys)):
            if ys[i]-ys[i-1]<g:
                d=(g-(ys[i]-ys[i-1]))/2; ys[i]+=d; ys[i-1]-=d; moved=True
        if not moved: break
    for (x,y,t),yy in zip(items,ys): ax.text(x,yy,' '+t,color=TXT2,fontsize=8,va='center')
OUT='/mnt/user-data/outputs/'
# ---------------- Fig 1: variance decomposition
D=pd.read_csv('data/variance_decomp.csv')
labmap={'Viscosidade (planilha: ponto 330 s-1), todas as datas':'Viscosidade – valor da planilha\n(12 datas)',
 'Viscosidade ponto 330 s-1, até 17/09':'Viscosidade – mesmo ponto,\naté 17/09 (8 datas)',
 'Viscosidade newtoniana (inclinação), até 17/09':'Viscosidade newtoniana\n(inclinação τ×γ̇), até 17/09',
 'TG T50, todas as corridas':'TG – T50, todas as corridas\n(12 datas)',
 'TG T50, corridas normais':'TG – T50, sem corridas\ndeslocadas',
 'Tensão superficial (sem falhas grosseiras)':'Tensão superficial\n(sem falhas grosseiras)',
 'FTIR área C=O (ATR)':'FTIR – área C=O\n(ATR, 14 datas)','FTIR ombro C=O A1715/A1742':'FTIR – ombro C=O\nA1715/A1742',
 'UV-Vis A450 (carotenoides)':'UV-Vis – A450\n(carotenoides)','UV-Vis razão A450/A400':'UV-Vis – A450/A400'}
D=D.set_index('var').loc[list(labmap)].reset_index(); lab=[labmap[v] for v in D['var']]
fig,ax=plt.subplots(figsize=(10,6.2))
y=np.arange(len(D))[::-1]
ax.barh(y,D.comp,color='#2a78d6',edgecolor='white',linewidth=2,label='Composição (mistura)')
ax.barh(y,D.date,left=D.comp,color=ORANGE,edgecolor='white',linewidth=2,label='Dia de medição')
ax.barh(y,D.resid,left=D.comp+D.date,color='#c3c2b7',edgecolor='white',linewidth=2,label='Resíduo (ruído)')
ax.set_yticks(y); ax.set_yticklabels(lab,fontsize=9); ax.set_xlim(0,100); ax.set_xlabel('% da variância (ANOVA aditiva mistura + semana)')
for yi,(_,r) in zip(y,D.iterrows()):
    ax.text(101,yi,f'faixa/MDC = {r.span_over_MDC:.1f}'.replace('.',','),va='center',fontsize=8,color=TXT2)
ax.legend(loc='lower left',bbox_to_anchor=(-0.02,1.0),ncol=3,frameon=False)
ax.grid(axis='y',visible=False)
fig.suptitle('O que cada técnica mede: composição, dia ou ruído',x=0.02,ha='left',fontweight='bold',fontsize=12)
plt.tight_layout(); plt.savefig(OUT+'F7_decomposicao_variancia.png',dpi=160,bbox_inches='tight'); plt.close()
# ---------------- Fig 2: viscosity artifact
PT=pd.read_csv('data/visc_points.csv',parse_dates=['date']); V=pd.read_csv('data/visc_runs.csv',parse_dates=['date'])
V=V[V.blend.isin(order)&(V.date>='2026-07-20')]
fig,ax=plt.subplots(1,2,figsize=(13,4.8))
b0=PT[(PT.blend=='B0')&(PT.date>='2026-07-20')]
for d,g in b0.groupby('date'):
    bad=d>=pd.Timestamp('2026-09-20')
    ax[0].plot(g.rate,g.visc,'-o',ms=3.5,lw=1.6 if bad else 1.2,color=CRIT if bad else '#86b6ef',alpha=0.95 if bad else 0.8)
ax[0].plot([],[],'-o',color='#86b6ef',label='28/07 a 17/09 (newtoniano, plano)'); ax[0].plot([],[],'-o',color=CRIT,label='25/09 a 22/10 (artefato)')
ax[0].set_xlabel('Taxa de cisalhamento (s⁻¹)'); ax[0].set_ylabel('Viscosidade aparente (cP)'); ax[0].legend(frameon=False,fontsize=9)
ax[0].set_title('B0 (diesel puro): curva de fluxo por data',loc='left')
for b in order:
    s=V[V.blend==b].sort_values('date')
    ax[1].plot(s.date,s.visc_last,'-o',color=C[b],ms=4,lw=1.5)
ax[1].set_ylim(2.25,4.15)
for b in order:
    s=V[V.blend==b].sort_values('date'); endlabel(ax[1],s.date.iloc[-1],s.visc_last.iloc[-1],b,C[b],gap=0.06)
ax[1].axvspan(pd.Timestamp('2026-09-21'),pd.Timestamp('2026-10-25'),color='#fbe3e3',zorder=0)
ax[1].text(pd.Timestamp('2026-10-05'),2.32,'viscosímetro com\noffset de torque',color=CRIT,fontsize=8,va='bottom')
ax[1].xaxis.set_major_formatter(fmt); ax[1].set_ylabel('Viscosidade a 330 s⁻¹ (cP) – valor usado na planilha')
ax[1].set_title('Todas as misturas sobem juntas, inclusive o B0',loc='left')
[flush(a) for a in fig.axes]; plt.tight_layout(); plt.savefig(OUT+'F4_viscosidade_artefato.png',dpi=160,bbox_inches='tight'); plt.close()
# ---------------- Fig 3: surface tension
T=pd.read_csv('data/ts_runs.csv',parse_dates=['date'])
fig,ax=plt.subplots(1,2,figsize=(13,4.8),gridspec_kw={'width_ratios':[2.2,1]})
M=T[T.blend.isin(order)&(T.date>='2026-07-20')]
for b in order:
    s=M[(M.blend==b)].sort_values('date'); ok=s['mean'].between(20,32)
    so=s[ok].groupby('date')['mean'].last()
    ax[0].plot(so.index,so.values,'-o',color=C[b],ms=4,lw=1.4); ax[0].set_ylim(14,30); endlabel(ax[0],so.index[-1],so.values[-1],b,C[b],gap=0.32)
    bad=s[~s['mean'].between(20.5,32)]
    for _,r in bad.iterrows():
        yv=min(max(r['mean'],14.5),29.6)
        ax[0].plot(r.date,yv,'x',color=CRIT,ms=9,mew=2)
        ax[0].annotate(f"{b}: {r['mean']:.1f}".replace('.',','),(r.date,yv),xytext=(4,-10 if yv>20 else 6),textcoords='offset points',fontsize=7.5,color=CRIT)
ax[0].set_ylim(14,30); ax[0].xaxis.set_major_formatter(fmt); ax[0].set_ylabel('Tensão superficial (mN/m), anel, ~40 °C')
ax[0].set_title('Séries por mistura; × = leitura inválida ou suspeita',loc='left')
R=T[T.blend.str.match(r'B10[A-F]?$')&T['mean'].between(20,32)].copy(); R['lab']=R.blend+R.rep.fillna('').map(lambda x:' (rep.)' if x else '')+' '+R.date.dt.strftime('%d/%m')
R=R.sort_values('mean')
ax[1].barh(range(len(R)),R['mean'],color=['#2a78d6' if b=='B10' else '#86b6ef' for b in R.blend],edgecolor='white',linewidth=2)
ax[1].set_yticks(range(len(R))); ax[1].set_yticklabels(R.lab,fontsize=7); ax[1].set_xlim(20,28.5); ax[1].set_xlabel('mN/m'); ax[1].grid(axis='y',visible=False)
ax[1].set_title('Todas as medidas de B10:\nfrasco principal (escuro) × réplicas A–F (claro)',loc='left')
[flush(a) for a in fig.axes]; plt.tight_layout(); plt.savefig(OUT+'F5_tensao_superficial.png',dpi=160,bbox_inches='tight'); plt.close()
# ---------------- Fig 4: FTIR
F=pd.read_pickle('data/ir_feat.pkl'); X=np.load('data/ir_X.npy'); grid=np.load('data/ir_grid.npy'); F['idx']=range(len(F))
S=pickle.load(open('data/ir_specs.pkl','rb'))
fig,ax=plt.subplots(1,3,figsize=(17,4.8))
A=F[F.cell=='ATR']; main=A[A.blend.isin(order)]
c2=np.polyfit(main.pct,main.A_CO,2); xx=np.linspace(0,100,200)
for b in order:
    s=main[main.blend==b]; ax[0].plot(s.pct+np.random.uniform(-1,1,len(s)),s.A_CO,'o',color=C[b],ms=4,alpha=0.85)
rep=A[A.blend.isin(['B10A','B10B','B10C'])]
ax[0].plot(np.full(len(rep),10),rep.A_CO,'D',color=ORANGE,ms=7,mec='white',label='réplicas B10A/B/C (28/07)')
ax[0].plot(xx,np.polyval(c2,xx),color=GRAY,lw=1,zorder=0,label='ajuste quadrático')
ax[0].set_xlabel('Biodiesel nominal (% v/v)'); ax[0].set_ylabel('Área C=O 1680–1800 cm⁻¹ (ATR)'); ax[0].legend(frameon=False,fontsize=8)
ax[0].set_title('FTIR quantifica a composição',loc='left')
ins=ax[0].inset_axes([0.55,0.08,0.4,0.35]); 
for b in ['B10']: s=main[main.blend==b]; ins.plot(np.random.uniform(-.2,.2,len(s)),s.A_CO,'o',color=C[b],ms=3)
ins.plot(np.zeros(len(rep))+0.5,rep.A_CO,'D',color=ORANGE,ms=4); ins.set_xticks([0,0.5]); ins.set_xticklabels(['B10','A/B/C'],fontsize=7); ins.tick_params(labelsize=7); ins.set_xlim(-.5,1)
H=F[(F.cell=='HATR')&(F.blend=='B0')]
for _,r in H.iterrows():
    d=S[r.key]; m=(d[:,0]>1650)&(d[:,0]<1820)
    neg=d[m,1].min()<-0.01
    ax[1].plot(d[m,0],d[m,1],color=CRIT if neg else '#86b6ef',lw=1.4 if neg else 1)
ax[1].plot([],[],color='#86b6ef',label='datas normais'); ax[1].plot([],[],color=CRIT,label='banda de éster negativa')
ax[1].invert_xaxis(); ax[1].set_xlabel('cm⁻¹'); ax[1].set_ylabel('Absorbância'); ax[1].legend(frameon=False,fontsize=8)
ax[1].set_title('B0 no HATR: background com resíduo de éster',loc='left')
ax[2].set_ylim(0.96,1.08)
for b in ['B40','B50','B100']:
    s=A[A.blend==b].sort_values('date'); ax[2].plot(s.date,s.r1715/s.r1715.iloc[:3].mean(),'-o',color=C[b],ms=4); endlabel(ax[2],s.date.iloc[-1],(s.r1715/s.r1715.iloc[:3].mean()).iloc[-1],b,C[b])
ax[2].axvline(pd.Timestamp('2026-09-21'),color=CRIT,ls='--',lw=1); ax[2].text(pd.Timestamp('2026-09-22'),0.965,'resolução 2 → 4 cm⁻¹',color=CRIT,fontsize=8)
ax[2].xaxis.set_major_formatter(fmt); ax[2].set_ylabel('A1715/A1742 relativo às 3 primeiras datas')
ax[2].set_title('Ombro da carbonila: deriva comum',loc='left')
[flush(a) for a in fig.axes]; plt.tight_layout(); plt.savefig(OUT+'S1_ftir_artefatos.png',dpi=160,bbox_inches='tight'); plt.close()
# ---------------- Fig 5: UV
U=pd.read_csv('data/uv_long.csv',parse_dates=['date']); U=U[U.date>='2026-07-20']
E=pd.read_csv('data/uv_feat.csv',parse_dates=['date'])
fig,ax=plt.subplots(1,2,figsize=(13,4.6))
for w,ls in [('B0','-'),('B50','-'),('B100','-')]:
    s=U[(U.well==w)]
    for d,g in s.groupby('date'): ax[0].plot(g.wl,g.A,color=C[w],lw=0.9,alpha=0.7)

ax[0].axvspan(300,360,color='#fbe3e3',zorder=0); ax[0].text(302,0.15,'região inutilizável:\nsaturação (A > 2,5)\ne placa de poliestireno',color=CRIT,fontsize=8,va='bottom')
for w,yy in [('B100',1.9),('B50',1.08),('B0',0.3)]: ax[0].text(456,yy,w,color=TXT2,fontsize=9)
for p in [425,452,480]: ax[0].axvline(p,color=GRAY,lw=0.6,ls=':')
ax[0].set_xlim(300,600); ax[0].set_xlabel('nm'); ax[0].set_ylabel('Absorbância (amostra pura, microplaca)'); ax[0].set_title('B100 tem bandas de carotenoides (425/452/480 nm)',loc='left')
for b in ['B100','B50']:
    s=E[E.blend==b].sort_values('date')
    ax[1].plot(s.date,s.A450/s.A450.iloc[:3].mean(),'-o',color=C[b],ms=4); endlabel(ax[1],s.date.iloc[-1],(s.A450/s.A450.iloc[:3].mean()).iloc[-1],b+' A450',C[b])
    r=s.A450/s.A400; ax[1].plot(s.date,r/r.iloc[:3].mean(),'--s',color=C[b],ms=3.5,lw=1); endlabel(ax[1],s.date.iloc[-1],(r/r.iloc[:3].mean()).iloc[-1],b+' A450/A400',C[b])
ax[1].xaxis.set_major_formatter(fmt); ax[1].set_ylabel('Relativo às 3 primeiras datas'); ax[1].set_title('A450 cai, mas a forma (A450/A400) não muda',loc='left')
[flush(a) for a in fig.axes]; plt.tight_layout(); plt.savefig(OUT+'S2_uvvis.png',dpi=160,bbox_inches='tight'); plt.close()
print('ok')


# ==================== scripts/figures_final.py ====================

import numpy as np, pandas as pd, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
import matplotlib.dates as mdates, statsmodels.formula.api as smf
from scipy import stats

from matplotlib.ticker import FuncFormatter
import matplotlib.dates as _md
def _cf(v,p): 
    s=f'{v:.6g}'; return s.replace('.',',').replace('-','−')
def commas(fig):
    for a in fig.axes:
        for axis in (a.xaxis,a.yaxis):
            if isinstance(axis.get_major_formatter(),_md.DateFormatter) or axis.get_major_formatter().__class__.__name__ in ('FixedFormatter','StrMethodFormatter'): continue
            if axis.get_major_formatter().__class__.__name__=='ScalarFormatter': axis.set_major_formatter(FuncFormatter(_cf))
_savefig=plt.savefig
def _sv(*a,**k):
    commas(plt.gcf()); return _savefig(*a,**k)
plt.savefig=_sv
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False,
    'axes.edgecolor':'#8a8984','xtick.color':'#52514e','ytick.color':'#52514e','axes.grid':True,'grid.color':'#e6e5e0','grid.linewidth':0.6,'axes.titleweight':'bold','axes.titlesize':10.5})
order=['B0','B10','B20','B30','B40','B50','B100']
ramp=['#86b6ef','#5598e7','#2a78d6','#256abf','#1c5cab','#184f95','#0d366b']; CB=dict(zip(order,ramp))
CRIT='#d03b3b'; ORANGE='#eb6834'; GRAY='#8a8984'; TXT2='#52514e'; fmt=mdates.DateFormatter('%d/%m')
OUT='/mnt/user-data/outputs/'
W=pd.read_csv('data/weekly_merged.csv',parse_dates=['d_visc','d_ts','d_ir','d_uv'])
# ---------- F1 timeline
fig,ax=plt.subplots(figsize=(11,3.6))
rows=[('Viscosidade','d_visc'),('Tensão superficial','d_ts'),('FTIR (ATR + HATR)','d_ir'),('UV-Vis','d_uv')]
for i,(lab,c) in enumerate(rows[::-1]):
    ds=W[c].dropna().unique(); ax.plot(ds,[i]*len(ds),'o',color='#2a78d6',ms=7)
TGm=pd.read_csv('data/tg_main.csv',parse_dates=['date']); tgd=TGm.groupby(TGm.date.dt.to_period('W'))['date'].min().values
ax.plot(tgd,[4]*len(tgd),'o',color='#2a78d6',ms=7)
ax.set_yticks(range(5)); ax.set_yticklabels([r[0] for r in rows[::-1]]+['TG (ar)']); ax.grid(axis='y',visible=False)
ev=[('2026-08-13','TG: curvas deslocadas (31% das corridas)',5.25,'right'),('2026-09-04','UV: degrau de caminho óptico',4.6,'right'),('2026-09-23','FTIR: resolução 2 → 4 cm⁻¹',4.6,'right'),('2026-09-25','viscosímetro: offset de torque',5.25,'left'),('2026-09-29','tensiômetro: sensor de T fixo',4.6,'left')]
for d,t,yy,ha in ev:
    ax.axvline(pd.Timestamp(d),color=CRIT,lw=1,ls='--',ymax=(yy+0.3+0.6)/6.6); ax.text(pd.Timestamp(d)+pd.Timedelta(days=0.6 if ha=='left' else -0.6),yy,t,color=CRIT,fontsize=7.5,ha=ha,va='bottom')
ax.set_ylim(-0.6,6.0); ax.xaxis.set_major_formatter(fmt); ax.set_xlim(pd.Timestamp('2026-07-08'),pd.Timestamp('2026-10-28'))
fig.suptitle('Datas de medição por técnica e eventos instrumentais (2026)',x=0.02,ha='left',fontweight='bold',fontsize=11)
plt.tight_layout(); plt.savefig(OUT+'F1_linha_do_tempo.png',dpi=170,bbox_inches='tight'); plt.close()
# ---------- F2 composition
TGn=pd.read_csv('data/tg_main.csv',parse_dates=['date']); TGn=TGn[~TGn['shift']].rename(columns={'T50':'T50_tg'})
fig,ax=plt.subplots(1,5,figsize=(21,4.2))
specs=[('eta_slope',W.valid==True,'Viscosidade newtoniana (cP)','log'),('ts',W.ok==True,'Tensão superficial (mN/m)','lin'),('A_CO',W.pct>=0,'FTIR: área C=O (ATR)','quad'),('A450',W.pct>=0,'UV-Vis: A450','lin'),('T50_tg',None,'TG: T50 (°C), corridas normais','lin')]
for a,(v,cond,lab,model) in zip(ax,specs):
    d=(TGn if cond is None else W[cond]).dropna(subset=[v]); g=d.groupby('pct')[v].agg(['mean','std'])
    for p,r in g.iterrows(): a.errorbar(p,r['mean'],yerr=r['std'],fmt='o',color=CB['B%d'%p],ms=7,capsize=3,mec='white')
    x=np.linspace(0,100,200)
    if model=='log':
        l=stats.linregress(g.index/100,np.log(g['mean'])); a.plot(x,np.exp(l.intercept+l.slope*x/100),color=GRAY,lw=1,zorder=0); txt=f'ln μ linear em x\nR² = {l.rvalue**2:.3f}'.replace('.',',')
    elif model=='quad':
        c=np.polyfit(d.pct,d[v],2); a.plot(x,np.polyval(c,x),color=GRAY,lw=1,zorder=0); txt=f'quadrático\nR² = {1-np.sum((np.polyval(c,d.pct)-d[v])**2)/np.sum((d[v]-d[v].mean())**2):.3f}'.replace('.',',')
    else:
        l=stats.linregress(d.pct,d[v]); a.plot(x,l.intercept+l.slope*x,color=GRAY,lw=1,zorder=0); txt=f'linear\nR² = {l.rvalue**2:.3f}'.replace('.',',')
    a.text(0.04,0.96,txt,transform=a.transAxes,va='top',fontsize=8.5,color=TXT2)
    a.set_title(lab,loc='left'); a.set_xlabel('Biodiesel (% v/v)'); a.set_xticks([0,10,20,30,40,50,100])
fig.suptitle('Efeito da composição: média ± dp entre semanas válidas',x=0.01,ha='left',fontweight='bold',fontsize=11)
plt.tight_layout(); plt.savefig(OUT+'F2_composicao.png',dpi=170,bbox_inches='tight'); plt.close()
# ---------- F3 FTIR spectra + PCA
F=pd.read_pickle('data/ir_feat.pkl'); X=np.load('data/ir_X.npy'); grid=np.load('data/ir_grid.npy'); F['idx']=range(len(F))
A=F[(F.cell=='ATR')&F.blend.isin(order)]
fig,ax=plt.subplots(1,3,figsize=(17,4.4),gridspec_kw={'width_ratios':[1.6,1,1]})
for b in order:
    Y=X[A[A.blend==b].idx].mean(0); m=(grid>=650)&(grid<=3100); ax[0].plot(grid[m],Y[m],color=CB[b],lw=1)
for wn,lab,yy in [(2924,'C–H',0.295),(1742,'C=O éster',0.30),(1436,'O–CH₃',0.125),(1170,'C–O éster',0.18),(722,'(CH₂)ₙ',0.105)]:
    ax[0].text(wn,yy,lab,ha='center',fontsize=7.5,color=TXT2)
ax[0].set_xlim(3100,650); ax[0].set_ylim(-0.005,0.33); ax[0].set_xlabel('Número de onda (cm⁻¹)'); ax[0].set_ylabel('Absorbância (ATR)')
ax[0].set_title('Espectro médio por mistura (14 datas)',loc='left')
for k,b in enumerate(order): ax[0].text(0.40,0.88-0.07*k,b,transform=ax[0].transAxes,color=CB[b],fontsize=8.5,ha='left',fontweight='bold')
m=((grid>=700)&(grid<=1800))|((grid>=2800)&(grid<=3050))
off=np.array([X[i][(grid>=1850)&(grid<=1950)].mean() for i in A.idx]); Y=X[A.idx][:,m]-off[:,None]; Yc=Y-Y.mean(0)
U,s,Vt=np.linalg.svd(Yc,full_matrices=False); ev=s**2/np.sum(s**2); T=U*s
if np.corrcoef(T[:,0],A.pct)[0,1]<0: T[:,0]*=-1; Vt[0]*=-1
for b in order:
    ii=(A.blend==b).values; ax[1].plot(T[ii,0],T[ii,1],'o',color=CB[b],ms=5,mec='white',mew=0.5,label=b)
ax[1].set_xlabel(f'PC1 ({ev[0]*100:.1f}%)'.replace('.',',')); ax[1].set_ylabel(f'PC2 ({ev[1]*100:.1f}%)'.replace('.',',')); ax[1].legend(fontsize=7.5,frameon=False,ncol=2)
ax[1].set_title('PCA (ATR, 98 espectros)',loc='left')
gg=grid[m]; br=np.where(np.diff(gg)>1)[0][0]+1
for seg in [slice(0,br),slice(br,None)]:
    ax[2].plot(gg[seg],Vt[0][seg],color='#2a78d6',lw=1); ax[2].plot(gg[seg],Vt[1][seg],color=ORANGE,lw=1)
ax[2].plot([],[],color='#2a78d6',label='PC1 = teor de éster'); ax[2].plot([],[],color=ORANGE,label='PC2 = intensidade C–H (artefato)')
ax[2].invert_xaxis(); ax[2].legend(fontsize=7.5,frameon=False); ax[2].set_xlabel('Número de onda (cm⁻¹)'); ax[2].set_title('Pesos (loadings)',loc='left')
print('PC1 r with pct: %.3f'%np.corrcoef(T[:,0],A.pct)[0,1], 'EV',(ev[:3]*100).round(2))
plt.tight_layout(); plt.savefig(OUT+'F3_ftir_espectros_pca.png',dpi=170,bbox_inches='tight'); plt.close()
# ---------- F6 aging in MDC units
P=pd.read_csv('data/performance.csv').set_index('var')
sp=[('eta_slope',W.valid==True,'Viscosidade (até 17/09)','d_visc'),('ts',W.ok==True,'Tensão superficial','d_ts'),('A_CO',W.pct>=0,'FTIR: área C=O','d_ir'),('r1715',W.pct>0,'FTIR: ombro C=O (oxidação)','d_ir'),('r450_400',W.pct>0,'UV-Vis: forma A450/A400','d_uv'),('T50_tg',None,'TG: T50 (sem corridas deslocadas)','date')]
fig,ax=plt.subplots(1,6,figsize=(22,4),sharey=True)
for a,(v,cond,lab,dc) in zip(ax,sp):
    M=P.loc[v,'MDC']; d=(TGn if cond is None else W[cond]).dropna(subset=[v])
    a.axhspan(-1,1,color='#e7f1fb',zorder=0); a.axhline(0,color=GRAY,lw=0.6)
    for b in ['B0','B50','B100']:
        s=d[d.blend==b].sort_values(dc)
        if len(s)==0 or (v in ('r1715','r450_400') and b=='B0'): continue
        z=(s[v]-s[v].iloc[:3].mean())/M; a.plot(s[dc],z,'-o',color=CB[b],ms=4,lw=1.5,label=b)
    a.set_title(lab,loc='left'); a.xaxis.set_major_formatter(fmt); a.xaxis.set_major_locator(mdates.MonthLocator())
    a.set_xlim(pd.Timestamp('2026-07-20'),pd.Timestamp('2026-10-28'))
ax[0].set_ylabel('Desvio do início, em MDC'); ax[0].legend(frameon=False,fontsize=8,loc='lower left'); ax[0].set_ylim(-3.2,3.2)
ax[0].text(pd.Timestamp('2026-07-23'),1.08,'faixa ±1 MDC',fontsize=7.5,color=TXT2)
fig.suptitle('Envelhecimento: variação de cada marcador em relação às 3 primeiras datas, em unidades de MDC',x=0.01,ha='left',fontweight='bold',fontsize=11)
plt.tight_layout(); plt.savefig(OUT+'F6_envelhecimento_MDC.png',dpi=170,bbox_inches='tight'); plt.close()
# ---------- F8 Simpson
d=W[(W.valid==True)&(W.ok==True)].dropna(subset=['eta_slope','ts']).copy()
fig,ax=plt.subplots(1,2,figsize=(11,4.4))
for b in order:
    s=d[d.blend==b]; ax[0].plot(s.eta_slope,s.ts,'o',color=CB[b],ms=6,mec='white',label=b)
r0=stats.pearsonr(d.eta_slope,d.ts); ax[0].set_xlabel('Viscosidade newtoniana (cP)'); ax[0].set_ylabel('Tensão superficial (mN/m)')
ax[0].set_title(f'Todas as misturas juntas: r = {r0[0]:.2f}'.replace('.',','),loc='left'); ax[0].legend(fontsize=7.5,frameon=False,ncol=2)
for c in ['eta_slope','ts']: d[c+'_r']=smf.ols(f'{c} ~ C(blend)+C(w)',d).fit().resid
r1=stats.pearsonr(d.eta_slope_r,d.ts_r)
for b in order:
    s=d[d.blend==b]; ax[1].plot(s.eta_slope_r,s.ts_r,'o',color=CB[b],ms=6,mec='white')
ax[1].axhline(0,color=GRAY,lw=.6); ax[1].axvline(0,color=GRAY,lw=.6)
ax[1].set_xlabel('Resíduo da viscosidade (cP)'); ax[1].set_ylabel('Resíduo da tensão (mN/m)'); ax[1].set_title(f'Sem efeito de mistura e semana: r = {r1[0]:.2f} (p = {r1[1]:.2f})'.replace('.',','),loc='left')
print('Simpson n=%d r_pooled=%.2f r_resid=%.2f p=%.2f'%(len(d),r0[0],r1[0],r1[1]))
plt.tight_layout(); plt.savefig(OUT+'F8_correlacao_simpson.png',dpi=170,bbox_inches='tight'); plt.close()

# ---------- S3 TG artifact
import pickle
CV=pickle.load(open('data/tg_curves.pkl','rb')); TGm=pd.read_csv('data/tg_main.csv',parse_dates=['date'])
fig,ax=plt.subplots(1,3,figsize=(17,4.6))
for a,b in zip(ax[:2],['B0','B100']):
    for _,r in TGm[TGm.blend==b].iterrows():
        T,m,_,_,_=CV[r.key]; a.plot(T,m,color=CRIT if r['shift'] else '#2a78d6',lw=1.4 if r['shift'] else 1,alpha=0.9)
    a.plot([],[],color='#2a78d6',label='corridas normais'); a.plot([],[],color=CRIT,label='corridas deslocadas')
    a.set_xlabel('Temperatura (°C)'); a.set_ylabel('Massa (%)'); a.legend(frameon=False,fontsize=8); a.set_title(f'{b}: curvas TG (ar, 10 °C/min)',loc='left')
for sh,c,lab in [(False,'#2a78d6','normais'),(True,CRIT,'deslocadas')]:
    q=TGm[TGm['shift']==sh]; ax[2].plot(q.res400.clip(-1,4),q.dT50,'o',color=c,ms=6,mec='white',label=lab)
ax[2].axhline(-25,color=GRAY,ls='--',lw=1); ax[2].text(3.9,-23,'critério: −25 °C',ha='right',fontsize=8,color=TXT2)
ax[2].set_xlabel('Resíduo a 400 °C (%)'); ax[2].set_ylabel('T50 − T50 de referência (13/07–07/08), °C'); ax[2].legend(frameon=False,fontsize=8)
ax[2].set_title('Deslocadas: T50 25–94 °C menor e sem resíduo',loc='left')
plt.tight_layout(); plt.savefig(OUT+'S3_tg_artefato.png',dpi=170,bbox_inches='tight'); plt.close()
