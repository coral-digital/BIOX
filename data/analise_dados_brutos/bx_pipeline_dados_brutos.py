# /// script
# requires-python = ">=3.11"
# dependencies = ["numpy>=2", "pandas", "scipy", "statsmodels", "xlrd", "openpyxl"]
# ///
# Pipeline dos dados brutos BX: parsers → estatística → dados das figuras do TCC.
# Rodar da raiz do repositório:  uv run data/analise_dados_brutos/bx_pipeline_dados_brutos.py
# Requer pdftotext (poppler-utils) para os PDFs do viscosímetro e do tensiômetro.
# Intermediários em data/analise_dados_brutos/cache/; dados das figuras em src/img/resultados/dados/
# (as figuras em si são os .tex de src/img/resultados/, desenhados pelo pgfplots na compilação).

import os
ROOT=os.path.abspath(os.path.join(os.path.dirname(__file__),'..','..'))
RAW=os.path.join(ROOT,'data')
HERE=os.path.join(RAW,'analise_dados_brutos')
CACHE=os.path.join(HERE,'cache'); os.makedirs(CACHE,exist_ok=True)
OUT=os.path.join(ROOT,'src','img','resultados'); os.makedirs(OUT,exist_ok=True)
XLSX=os.path.join(HERE,'BX_dados_brutos_extraidos.xlsx')
def cpath(name): return os.path.join(CACHE,name)
def opath(name): return os.path.join(OUT,name)


# ==================== parse_ir ====================

import glob, re, csv, numpy as np, pandas as pd, pickle
rows=[]; specs={}
for f in sorted(glob.glob(os.path.join(RAW,'IV','*_spectrum.csv'))):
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
M.to_pickle(cpath('ir_meta.pkl')); pickle.dump(specs,open(cpath('ir_specs.pkl'),'wb'))


# ==================== parse_visc ====================

import subprocess
from scipy import stats
rows=[]; pts=[]
num=lambda s: float(s.replace(',','.'))
for f in sorted(glob.glob(os.path.join(RAW,'Visco','*','*.pdf'))):
    if '202606' in f: continue
    t=subprocess.run(['pdftotext','-layout',f,'-'],capture_output=True,text=True).stdout
    name=os.path.basename(f).replace('.pdf','')
    if 'Test Date:' not in t: print('SEM DADOS (PDF vazio ou ilegível):',f); continue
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
V.to_csv(cpath('visc_runs.csv'),index=False); PT.to_csv(cpath('visc_points.csv'),index=False)
print('viscosidade: %d corridas'%len(V))


# ==================== parse_ts ====================

rows=[]; pts=[]
for f in sorted(glob.glob(os.path.join(RAW,'Tensão Super','*','*.pdf'))):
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
TS=pd.DataFrame(rows); TS.to_csv(cpath('ts_runs.csv'),index=False); pd.concat(pts).to_csv(cpath('ts_points.csv'),index=False)
print('tensão: %d medidas'%len(TS))


# ==================== parse_uv ====================

rows=[]; info=[]
for f in sorted(glob.glob(os.path.join(RAW,'UV','*.xls*'))):
    date=pd.to_datetime(re.search(r'(\d{8})',os.path.basename(f)).group(1))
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
U=pd.DataFrame(rows); U.to_csv(cpath('uv_long.csv'),index=False)
print(pd.DataFrame(info).to_string())
# features: absorbância do poço menos o branco no mesmo comprimento de onda
Uw=U[U.well.str.match(r'^(B\d+|Branco)$')&U.wl.isin([350,400,450,500])]
Uw=Uw.pivot_table(index=['date','wl'],columns='well',values='A')
if 'Branco' in Uw:
    Uw=Uw.sub(Uw.pop('Branco'),axis=0)
UF=Uw.stack().rename('A').reset_index().rename(columns={'well':'blend'})
UF=UF.pivot_table(index=['date','blend'],columns='wl',values='A').reset_index()
UF.columns=['date','blend']+['A%d'%w for w in UF.columns[2:]]
UF['A450_A400']=UF.A450/UF.A400
UF.to_csv(cpath('uv_feat.csv'),index=False)


# ==================== parse_tad / parse_tg_all ====================

import struct
from scipy.signal import savgol_filter
def read_tad(path):
    b=open(path,'rb').read(); cols=[]
    for name in [b'CTimeData',b'CTempData',b'CDTAData',b'CTGAData']:
        j=b.find(name)
        if j<0: raise ValueError(f'{name} not found')
        j+=len(name); n=struct.unpack('<I',b[j+2:j+6])[0]
        cols.append(np.frombuffer(b[j+16:j+16+4*n],dtype='<f4').astype(float))
    m=min(len(c) for c in cols)
    return np.vstack([c[:m] for c in cols]).T
base=os.path.join(RAW,'TG')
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
R.to_csv(cpath('tg_all.csv'),index=False); pickle.dump(curves,open(cpath('tg_curves.pkl'),'wb'))
print('TG: %d corridas'%len(R))


# ==================== tg_analysis ====================

import statsmodels.formula.api as smf, statsmodels.api as sm
R=pd.read_csv(cpath('tg_all.csv'),parse_dates=['date']); CV=pickle.load(open(cpath('tg_curves.pkl'),'rb'))
order=['B0','B10','B20','B30','B40','B50','B100']
# derivative vs time & DTA features
f=[]
for _,r in R.iterrows():
    T,m,dtg,dta,t=CV[r.key]
    ms=savgol_filter(m,61,2); rate=-np.gradient(ms,t)*60  # %/min
    i=np.argmax(rate)
    dta_s=savgol_filter(dta,61,2); base=np.interp(60,T,dta_s)
    w=(T>280)&(T<395); j=np.argmax(dta_s[w])
    f.append(dict(key=r.key,Tpk_dtg=T[i],rate_max=rate[i],dta60=base,Tpk_dta=T[w][j],dta_pk=dta_s[w][j]-base,T0=T[0]))
R=R.merge(pd.DataFrame(f),on='key')
main=R[R.blend.isin(order)&~R.rep].copy()
# classify shifted runs: T50 vs blend reference (13/07–07/08)
ref=main[main.date<='2026-08-07'].groupby('blend').T50.mean(); main['T50_ref']=main.blend.map(ref)
main['dT50']=main.T50-main.T50_ref; main['shift']=main.dT50<-25
print('referência (13/07–07/08):',ref.round(1).to_dict())
R['shift']=R.key.map(main.set_index('key')['shift'])
print('shifted runs:',int(main['shift'].sum()),'of',len(main),'; by blend',main.groupby('blend')['shift'].sum().to_dict())
print('dT50 of shifted: median %.0f range %.0f..%.0f'%(main[main['shift']].dT50.median(),main[main['shift']].dT50.min(),main[main['shift']].dT50.max()))
N=main[~main['shift']]
for v in ['T10','T50','T90']:
    g=N.groupby('pct')[v].mean(); l=stats.linregress(N.pct,N[v]); print(v,'slope/%%B %.3f R2(all normal runs) %.3f'%(l.slope,l.rvalue**2), g.round(1).to_dict())
R.to_csv(cpath('tg_all_feat.csv'),index=False); main.to_csv(cpath('tg_main.csv'),index=False)


# ==================== ir_indices ====================

from scipy.ndimage import gaussian_filter1d
M=pd.read_pickle(cpath('ir_meta.pkl')); S=pickle.load(open(cpath('ir_specs.pkl'),'rb'))
grid=np.arange(650,4000.1,1.0)
def on_grid(k):
    d=S[k]; x,y=d[:,0],d[:,1]; dx=np.median(np.diff(x))
    if M.set_index('key').loc[k,'res']==2: y=gaussian_filter1d(y,2.0/dx)
    return np.interp(grid,x,y)
X=np.array([on_grid(k) for k in M.key]); np.save(cpath('ir_X.npy'),X); np.save(cpath('ir_grid.npy'),grid)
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
# conjunto ATR analisável: cristal de diamante (2 espectros "ATR" de 18/09 foram medidos no HATR) e sem as
# exportações duplicadas "_1" (mesmo horário de aquisição) → 1 espectro por mistura e data
F['atr_ok']=(F.cell=='ATR')&(F.mcell=='IRIS / Diamond')&~F.key.str.endswith('_1')
F.to_pickle(cpath('ir_feat.pkl'))


# ==================== ir_co (degrau do ombro C=O na troca de resolução) ====================

F=pd.read_pickle(cpath('ir_feat.pkl'))
F['week']=(F.date-pd.Timestamp('2026-07-22')).dt.days/7; F['res4']=(F.res==4).astype(int)
A=F[(F.cell=='ATR')&F.blend.isin(['B10','B20','B30','B40','B50','B100'])].copy()
print('\nombro C=O (r1715) por mistura: tendência semanal e degrau na troca 2→4 cm-1')
for b in ['B10','B20','B30','B40','B50','B100']:
    s=A[A.blend==b].sort_values('date')
    m=smf.ols('r1715 ~ week + res4',s).fit(); kt=stats.kendalltau(s.week,s.r1715)
    print(f'  {b:5s} slope/wk {m.params.week*1e4:7.2f}e-4 p={m.pvalues.week:.4f} step(res4)={m.params.res4*1e4:6.1f}e-4 p={m.pvalues.res4:.3f} | MK p={kt.pvalue:.4f}')


# ==================== ir_pca (calibração de composição e PCA) ====================

F=pd.read_pickle(cpath('ir_feat.pkl')); X=np.load(cpath('ir_X.npy')); grid=np.load(cpath('ir_grid.npy'))
F['idx']=range(len(F)); F['week']=(F.date-pd.Timestamp('2026-07-22')).dt.days/7
A=F[F.atr_ok].copy()
main=A[~A.blend.isin(['B10A','B10B','B10C'])]
lr=stats.linregress(main.pct,main.A_CO); print('ATR A_CO vs %%B: slope %.4f int %.4f R2 %.4f'%(lr.slope,lr.intercept,lr.rvalue**2))
# calibração inversa quadrática (%B em função da área C=O), validada deixando uma data de fora
err=[]
for d in main.date.unique():
    tr=main[main.date!=d]; te=main[main.date==d]
    c=np.polyfit(tr.A_CO,tr.pct,2); err+=list(np.polyval(c,te.A_CO)-te.pct)
err=np.array(err); print('calibração quadrática inversa, validação deixando uma data de fora: RMSEP %.2f p.p. (n=%d)'%(np.sqrt(np.mean(err**2)),len(err)))
c=np.polyfit(main.A_CO,main.pct,2); A['pct_hat']=np.polyval(c,A.A_CO)
print(A.groupby('blend').pct_hat.agg(['mean','std','min','max','count']).round(2))
m=((grid>=700)&(grid<=1800))|((grid>=2800)&(grid<=3050))
def pca(Y,k=5):
    Yc=Y-Y.mean(0); U,s,Vt=np.linalg.svd(Yc,full_matrices=False); ev=s**2/np.sum(s**2); return U[:,:k]*s[:k],Vt[:k],ev[:k]
sub=A[~A.blend.isin(['B10A','B10B','B10C'])].copy()
off=np.array([X[i][(grid>=1850)&(grid<=1950)].mean() for i in sub.idx]); Y=X[sub.idx.values][:,m]-off[:,None]
T,P,ev=pca(Y); print('Global PCA ATR EV%',(ev*100).round(2))
for j in range(3):
    print(f'PC{j+1}: r(score,%B)={stats.pearsonr(T[:,j],sub.pct)[0]:.3f}  r(score,week)={stats.pearsonr(T[:,j],sub.week)[0]:.3f}')


# ==================== integrate (tabela semanal, decomposição, correlações) ====================

order=['B0','B10','B20','B30','B40','B50','B100']
wk=lambda d: (pd.to_datetime(d)-pd.Timestamp('2026-07-20')).dt.days//7   # week index (Mon 20/07 = 0)
V=pd.read_csv(cpath('visc_runs.csv'),parse_dates=['date']); V=V[V.blend.isin(order)&(V.date>='2026-07-20')].copy()
V['valid']=V.date<='2026-09-20'; V['w']=wk(V.date)
v=V[['blend','w','date','visc_last','eta_slope','eta_int','valid']].rename(columns={'date':'d_visc'})
T=pd.read_csv(cpath('ts_runs.csv'),parse_dates=['date']); T=T[T.blend.isin(order)&(T.date>='2026-07-20')].copy()
T['ok']=T['mean'].between(20,32)
T=T.sort_values(['blend','date','ok','rep']).groupby(['blend','date'],as_index=False).last()
T['w']=wk(T.date); t=T[['blend','w','date','mean','ok','slope_push']].rename(columns={'date':'d_ts','mean':'ts','slope_push':'ts_decay'})
F=pd.read_pickle(cpath('ir_feat.pkl')); F=F[(F.cell=='ATR')&F.blend.isin(order)].sort_values('time').groupby(['blend','date']).last().reset_index()
F['w']=wk(F.date); f=F[['blend','w','date','A_CO','r1715','r1725','u3008','A_OH','h_trans','CO_CH','res']].rename(columns={'date':'d_ir'})
U=pd.read_csv(cpath('uv_feat.csv'),parse_dates=['date']); U=U[U.date>='2026-07-20'].copy(); U['w']=wk(U.date); U['r450_400']=U.A450/U.A400
u=U[['blend','w','date','A450','A400','r450_400']].rename(columns={'date':'d_uv'})
W=v.merge(t,on=['blend','w'],how='outer').merge(f,on=['blend','w'],how='outer').merge(u,on=['blend','w'],how='outer')
W['pct']=W.blend.str[1:].astype(int); W=W.sort_values(['pct','w'])
W.to_csv(cpath('weekly_merged.csv'),index=False)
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
D=pd.DataFrame(rows); D.to_csv(cpath('variance_decomp.csv'),index=False)
cols=['eta_slope','ts','A_CO','r1715','A450']
d=W[(W.valid==True)&(W.ok==True)].dropna(subset=cols)
print('\nN pooled =',len(d))
print('Pooled Pearson:\n',d[cols].corr().round(2))
Rr=d.copy()
for c in cols: Rr[c]=smf.ols(f'{c} ~ C(blend)+C(w)',d).fit().resid
print('Residual (blend+week removed) Pearson:\n',Rr[cols].corr().round(2))
n=len(d); print('|r| crit (p<.05) for residual ~',round(1.96/np.sqrt(n-7-d.w.nunique()),2))


# ==================== performance (MDC, sensibilidade, tendências) ====================

W=pd.read_csv(cpath('weekly_merged.csv'))
def mdc(d,var):
    nb=d.blend.nunique(); d=d[d.groupby('w').blend.transform('count')==nb]
    m=smf.ols(f'{var} ~ C(blend)+C(w)',d).fit(); s=np.sqrt(m.mse_resid); return 1.96*np.sqrt(2)*s, s
def perf(specs):
    rows=[]; trend=[]
    for lab,var,cond,comp in specs:
        d=W[cond].dropna(subset=[var]); M,s=mdc(d,var)
        means=d.groupby('pct')[var].mean()
        sens=np.polyfit(means.index,means.values,1)[0] if comp else np.nan
        rows.append(dict(tecnica=lab,var=var,n_datas=d.w.nunique(),s_rep=s,MDC=M,sens_por_pctB=sens,minB=M/abs(sens) if comp else np.nan,
                         faixa_B0_B100=means.iloc[-1]-means.iloc[0]))
        for b in ['B0','B50','B100']:
            s_=d[d.blend==b].sort_values('w')
            if len(s_)<5 or s_[var].std()==0: continue
            sl,ic,lo,hi=stats.theilslopes(s_[var],s_.w,0.95); span=s_.w.max()-s_.w.min()
            mk=stats.kendalltau(s_.w,s_[var]).pvalue
            trend.append(dict(tecnica=lab,blend=b,n=len(s_),semanas=span,delta=sl*span,lo=lo*span,hi=hi*span,MDC=M,delta_MDC=sl*span/M,maxabsCI_MDC=max(abs(lo),abs(hi))*span/M,MK_p=mk))
    return pd.DataFrame(rows),pd.DataFrame(trend)
P,T=perf([('Viscosidade newtoniana (cP), até 17/09','eta_slope',W.valid==True,True),
          ('Tensão superficial (mN/m)','ts',W.ok==True,True),
          ('FTIR área C=O (ATR)','A_CO',W.pct>=0,True),
          ('FTIR ombro C=O A1715/A1742','r1715',W.pct>0,False),
          ('UV-Vis A450','A450',W.pct>=0,True),
          ('UV-Vis A450/A400','r450_400',W.pct>0,False)])
P.to_csv(cpath('performance.csv'),index=False); T.to_csv(cpath('trends_mdc.csv'),index=False)
# outros marcadores de oxidação no FTIR (só para o texto; não entram na Tabela 3)
Px,Tx=perf([('FTIR OH (3150–3650 cm-1)','A_OH',W.pct>=0,False),
            ('FTIR =C–H cis (h3008/h2925)','u3008',W.pct>0,False),
            ('FTIR trans C=C (968 cm-1)','h_trans',W.pct>0,False)])
print('\nOutros marcadores FTIR (Δ no período em MDC):'); print(Tx[['tecnica','blend','n','delta_MDC','maxabsCI_MDC','MK_p']].round(3).to_string())
Tx.to_csv(cpath('trends_extra.csv'),index=False)
# B100-B0 TS differential
ts=W[(W.ok==True)].pivot_table(index='w',columns='blend',values='ts'); dlt=(ts['B100']-ts['B0']).dropna()
sl,ic,lo,hi=stats.theilslopes(dlt.values,dlt.index.values,0.95); print('TS B100-B0: slope %.3f/wk CI [%.3f,%.3f], MK p=%.3f, n=%d'%(sl,lo,hi,stats.kendalltau(dlt.index,dlt.values).pvalue,len(dlt)))


# ==================== tg_final (T50 no desempenho, tendências e decomposição) ====================

Mtg=pd.read_csv(cpath('tg_main.csv'),parse_dates=['date']); N=Mtg[~Mtg['shift']].copy(); N['ds']=N.date.dt.strftime('%m%d')
m=smf.ols('T50 ~ C(blend) + C(ds)',N).fit(); s=np.sqrt(m.mse_resid); MDC=1.96*np.sqrt(2)*s
a=sm.stats.anova_lm(m,typ=2); tot=a.sum_sq.sum()
g=N.groupby('pct').T50.mean(); sens=np.polyfit(g.index,g.values,1)[0]
print('TG T50 normal runs: s=%.2f MDC=%.1f sens=%.3f minB=%.0f comp=%.1f date=%.1f resid=%.1f'%(s,MDC,sens,MDC/sens,100*a.sum_sq['C(blend)']/tot,100*a.sum_sq['C(ds)']/tot,100*a.sum_sq['Residual']/tot))
Ma=Mtg.assign(ds=Mtg.date.dt.strftime('%m%d')); ma=smf.ols('T50 ~ C(blend) + C(ds)',Ma).fit(); aa=sm.stats.anova_lm(ma,typ=2); ta=aa.sum_sq.sum(); sa=np.sqrt(ma.mse_resid)
ga=Ma.groupby('pct').T50.mean()
P=pd.read_csv(cpath('performance.csv')); P=P[P['var']!='T50_tg']
P=pd.concat([P,pd.DataFrame([dict(tecnica='TG T50 (°C), corridas normais',var='T50_tg',n_datas=N.ds.nunique(),s_rep=s,MDC=MDC,sens_por_pctB=sens,minB=MDC/sens,faixa_B0_B100=g.iloc[-1]-g.iloc[0])])]); P.to_csv(cpath('performance.csv'),index=False)
T=pd.read_csv(cpath('trends_mdc.csv')); T=T[~T.tecnica.str.startswith('TG')]
t0=pd.Timestamp('2026-07-13'); rows=[]
for b in ['B0','B50','B100']:
    q=N[N.blend==b].sort_values('date'); w=(q.date-t0).dt.days/7; sl,ic,lo,hi=stats.theilslopes(q.T50,w,0.95); span=w.max()-w.min()
    rows.append(dict(tecnica='TG T50 (°C), corridas normais',blend=b,n=len(q),semanas=span,delta=sl*span,lo=lo*span,hi=hi*span,MDC=MDC,delta_MDC=sl*span/MDC,maxabsCI_MDC=max(abs(lo),abs(hi))*span/MDC,MK_p=stats.kendalltau(w,q.T50).pvalue))
T=pd.concat([T,pd.DataFrame(rows)]); T.to_csv(cpath('trends_mdc.csv'),index=False)
D=pd.read_csv(cpath('variance_decomp.csv')); D=D[~D['var'].str.startswith('TG')]
D=pd.concat([D,pd.DataFrame([
    dict(var='TG T50, corridas normais',n=len(N),weeks=N.ds.nunique(),comp=100*a.sum_sq['C(blend)']/tot,date=100*a.sum_sq['C(ds)']/tot,resid=100*a.sum_sq['Residual']/tot,sd_resid=s,MDC=MDC,span_B0_B100=g.iloc[-1]-g.iloc[0],span_over_MDC=(g.iloc[-1]-g.iloc[0])/MDC),
    dict(var='TG T50, todas as corridas',n=len(Ma),weeks=Ma.ds.nunique(),comp=100*aa.sum_sq['C(blend)']/ta,date=100*aa.sum_sq['C(ds)']/ta,resid=100*aa.sum_sq['Residual']/ta,sd_resid=sa,MDC=1.96*np.sqrt(2)*sa,span_B0_B100=ga.iloc[-1]-ga.iloc[0],span_over_MDC=(ga.iloc[-1]-ga.iloc[0])/(1.96*np.sqrt(2)*sa))])])
D.to_csv(cpath('variance_decomp.csv'),index=False)


# ==================== conferência com a planilha extraída ====================

def check(new,sheet,keys,cols,rtol=0.01,atol=1e-3):
    old=pd.read_excel(XLSX,sheet_name=sheet)
    j=old.merge(new,on=keys,how='outer',suffixes=('_xlsx','_novo'),indicator=True)
    bad=[]
    for _,r in j.iterrows():
        if r['_merge']!='both': bad.append((tuple(r[k] for k in keys),'linha só em '+('xlsx' if r['_merge']=='left_only' else 'novo'))); continue
        for c in cols:
            a,b=r[c+'_xlsx'],r[c+'_novo']
            if pd.isna(a) and pd.isna(b): continue
            if not np.isclose(a,b,rtol=rtol,atol=atol): bad.append((tuple(r[k] for k in keys),f'{c}: xlsx {a:.4g} × novo {b:.4g}'))
    print(f'\n[conferência] {sheet}: '+('ok' if not bad else f'{len(bad)} divergência(s)'))
    for k,msg in bad: print('   ',k,msg)
check(pd.read_csv(cpath('variance_decomp.csv')),'decomposicao',['var'],['n','comp','date','resid','MDC','span_over_MDC'])
check(pd.read_csv(cpath('performance.csv')),'desempenho',['var'],['n_datas','s_rep','MDC','sens_por_pctB','minB','faixa_B0_B100'])
check(pd.read_csv(cpath('trends_mdc.csv')),'tendencias_MDC',['tecnica','blend'],['n','delta','lo','hi','delta_MDC','maxabsCI_MDC','MK_p'])


# ==================== dados das figuras ====================
# As figuras são desenhadas pelo pgfplots em src/img/resultados/*.tex. Aqui só se gravam os dados que elas leem, em
# src/img/resultados/dados/ (CSV; datas AAAA-MM-DD; uma linha "nan" separa curvas), e os números escritos dentro
# delas em dados/valores.tex. Tamanhos de eixo (cm) e limites de y citados abaixo devem bater com os dos .tex:
# servem para reduzir o número de pontos das curvas e para afastar os rótulos de fim de série.

DADOS=os.path.join(OUT,'dados'); os.makedirs(DADOS,exist_ok=True)
VAL={}
def grava(df,name):
    df.to_csv(os.path.join(DADOS,name),index=False,float_format='%.5g',na_rep='nan',date_format='%Y-%m-%d'); print('dados',name,len(df))
def val(k,v,nd): VAL[k]=f'{v:.{nd}f}'.replace('.','{,}')
def reduz(x,ys,cx,cy,tol=0.004):
    # Ramer–Douglas–Peucker em cm de figura (cx, cy: cm por unidade de x e de y; tol em cm); com várias curvas no
    # mesmo x, mantém os pontos de que qualquer uma delas precisa
    x=np.asarray(x,float)*cx; keep=np.zeros(len(x),bool); keep[[0,-1]]=True
    for y in np.atleast_2d(ys):
        y=np.asarray(y,float)*cy; st=[(0,len(x)-1)]
        while st:
            a,b=st.pop()
            if b<=a+1: continue
            dx,dy=x[b]-x[a],y[b]-y[a]; d=np.abs(dy*(x[a+1:b]-x[a])-dx*(y[a+1:b]-y[a]))/(np.hypot(dx,dy) or 1); i=np.argmax(d)
            if d[i]>tol: keep[a+1+i]=True; st+=[(a,a+1+i),(a+1+i,b)]
    return keep
def curvas(blocos):
    # empilha várias curvas com uma linha "nan" entre elas (o pgfplots interrompe a linha ali)
    out=[]
    for b in blocos: out+=[b,b.iloc[:1].assign(**{c:np.nan for c in b.select_dtypes('number').columns})]
    return pd.concat(out[:-1],ignore_index=True)
def rotulos(nome,itens,ylim,alt_cm,dx=4,sep_cm=0.3):
    # rótulos de fim de série (data, y, texto): afasta na vertical os que ficariam a menos de sep_cm um do outro, alinha
    # todos dx dias depois do último fim de série e grava <nome>_rotulos.csv e <nome>_guias.csv (traço do fim da série ao rótulo)
    g=sep_cm*(ylim[1]-ylim[0])/alt_cm; it=sorted(itens,key=lambda t:t[1]); ys=[t[1] for t in it]
    for _ in range(200):
        moved=False
        for i in range(1,len(ys)):
            if ys[i]-ys[i-1]<g: dd=(g-(ys[i]-ys[i-1]))/2; ys[i]+=dd; ys[i-1]-=dd; moved=True
        if not moved: break
    xl=max(t[0] for t in it)+pd.Timedelta(days=dx)
    grava(pd.DataFrame([dict(data=xl,y=yy,rotulo=t) for (_,_,t),yy in zip(it,ys)]),nome+'_rotulos.csv')
    grava(curvas([pd.DataFrame(dict(data=[x,xl],y=[y0,yy])) for (x,y0,_),yy in zip(it,ys)]),nome+'_guias.csv')
srt=lambda df: df.assign(_o=df.mistura.map({b:i for i,b in enumerate(order)})).sort_values(['_o']+[c for c in ('data',) if c in df],kind='stable').drop(columns='_o')
W=pd.read_csv(cpath('weekly_merged.csv'),parse_dates=['d_visc','d_ts','d_ir','d_uv'])
TGm=pd.read_csv(cpath('tg_main.csv'),parse_dates=['date'])
TGn=TGm[~TGm['shift']].rename(columns={'T50':'T50_tg'})

# ---------- F1 linha do tempo (Parte experimental): linha 0 = UV-Vis, 1 = FTIR, 2 = tensão, 3 = viscosidade, 4 = TG
tgd=TGm.groupby(TGm.date.dt.to_period('W'))['date'].min().values
grava(pd.concat([pd.DataFrame(dict(linha=i,data=np.sort(W[c].dropna().unique()))) for i,c in enumerate(['d_uv','d_ir','d_ts','d_visc'])]
                +[pd.DataFrame(dict(linha=4,data=tgd))]),'F1_datas.csv')

# ---------- F2 efeito da composição: média e desvio-padrão entre semanas por mistura, e o ajuste de cada painel
sp=[('a','eta_slope',W.valid==True,'log'),('b','ts',W.ok==True,'lin'),('c','A_CO',W.pct>=0,'quad'),('d','A450',W.pct>=0,'lin'),('e','T50_tg',None,'lin')]
med=[]; aj=[]; x=np.linspace(0,100,51)
print('\nF2 (média por mistura):')
for p,v,cond,model in sp:
    d=(TGn if cond is None else W[cond]).dropna(subset=[v]); g=d.groupby('pct')[v].agg(['mean','std'])
    print('  ',v,g['mean'].round(3).to_dict())
    med.append(pd.DataFrame(dict(painel=p,mistura=['B%d'%q for q in g.index],pct=g.index,media=g['mean'].values,dp=g['std'].values)))
    if model=='log':
        l=stats.linregress(g.index/100,np.log(g['mean'])); y=np.exp(l.intercept+l.slope*x/100); r2=l.rvalue**2
    elif model=='quad':
        c=np.polyfit(d.pct,d[v],2); y=np.polyval(c,x); r2=1-np.sum((np.polyval(c,d.pct)-d[v])**2)/np.sum((d[v]-d[v].mean())**2)
    else:
        l=stats.linregress(d.pct,d[v]); y=l.intercept+l.slope*x; r2=l.rvalue**2
    print('      %s R² = %.3f'%(model,r2)); aj.append(pd.DataFrame(dict(painel=p,x=x,y=y))); val(f'F2/{p}/r2',r2,3)
grava(pd.concat(med),'F2_medias.csv'); grava(pd.concat(aj),'F2_ajustes.csv')

# ---------- F3 espectros FTIR + PCA ((a) 14,0 × 3,9 cm; (c) 6,1 × 3,4 cm)
F=pd.read_pickle(cpath('ir_feat.pkl')); X=np.load(cpath('ir_X.npy')); grid=np.load(cpath('ir_grid.npy')); F['idx']=range(len(F))
A=F[F.atr_ok&F.blend.isin(order)]
m=(grid>=650)&(grid<=3100); Ym=np.array([X[A[A.blend==b].idx].mean(0)[m] for b in order]); k=reduz(grid[m],Ym,14.0/2450,3.9/0.335)
grava(pd.DataFrame({'nu':grid[m][k],**{b:Ym[j][k] for j,b in enumerate(order)}}),'F3a_espectros.csv')
m=((grid>=700)&(grid<=1800))|((grid>=2800)&(grid<=3050))
off=np.array([X[i][(grid>=1850)&(grid<=1950)].mean() for i in A.idx]); Y=X[A.idx][:,m]-off[:,None]; Yc=Y-Y.mean(0)
U_,s_,Vt=np.linalg.svd(Yc,full_matrices=False); ev=s_**2/np.sum(s_**2); Tsc=U_*s_
if np.corrcoef(Tsc[:,0],A.pct)[0,1]<0: Tsc[:,0]*=-1; Vt[0]*=-1
grava(pd.DataFrame(dict(mistura=A.blend.values,pc1=Tsc[:,0],pc2=Tsc[:,1])),'F3b_escores.csv')
gg=grid[m]; br=np.where(np.diff(gg)>1)[0][0]+1; cur=[]
for seg in [slice(0,br),slice(br,None)]:
    k=reduz(gg[seg],Vt[:2,seg],6.1/2350,3.4/0.21); cur.append(pd.DataFrame(dict(nu=gg[seg][k],pc1=Vt[0][seg][k],pc2=Vt[1][seg][k])))
grava(curvas(cur),'F3c_pesos.csv'); val('F3/pc1',ev[0]*100,1); val('F3/pc2',ev[1]*100,1)
print('F3: %d espectros; PC1 r com %%B: %.3f; EV'%(len(A),np.corrcoef(Tsc[:,0],A.pct)[0,1]),(ev[:3]*100).round(2))

# ---------- F6 envelhecimento em unidades de MDC: desvio da média das três primeiras datas
P=pd.read_csv(cpath('performance.csv')).set_index('var')
sp=[('a','eta_slope',W.valid==True,'d_visc'),('b','ts',W.ok==True,'d_ts'),('c','A_CO',W.pct>=0,'d_ir'),
    ('d','r1715',W.pct>0,'d_ir'),('e','r450_400',W.pct>0,'d_uv'),('f','T50_tg',None,'date')]
L=[]
for p,v,cond,dc in sp:
    Mv=P.loc[v,'MDC']; d=(TGn if cond is None else W[cond]).dropna(subset=[v])
    for b in ['B0','B50','B100']:
        s=d[d.blend==b].sort_values(dc)
        if len(s)==0 or (v in ('r1715','r450_400') and b=='B0'): continue
        L.append(pd.DataFrame(dict(painel=p,mistura=b,data=s[dc].values,z=((s[v]-s[v].iloc[:3].mean())/Mv).values)))
grava(pd.concat(L),'F6_series.csv')

# ---------- F7 partição da variância (as chaves são as coordenadas y do .tex)
D=pd.read_csv(cpath('variance_decomp.csv'))
chaves={'Viscosidade (planilha: ponto 330 s-1), todas as datas':'visc-planilha','Viscosidade ponto 330 s-1, até 17/09':'visc-ponto',
 'Viscosidade newtoniana (inclinação), até 17/09':'visc-newt','TG T50, todas as corridas':'tg-todas','TG T50, corridas normais':'tg-normais',
 'Tensão superficial (sem falhas grosseiras)':'ts','FTIR área C=O (ATR)':'ftir-co','FTIR ombro C=O A1715/A1742':'ftir-ombro',
 'UV-Vis A450 (carotenoides)':'uv-a450','UV-Vis razão A450/A400':'uv-razao'}
D=D.set_index('var').loc[list(chaves)].reset_index()
grava(pd.DataFrame(dict(chave=D['var'].map(chaves),comp=D.comp,dia=D.date,residuo=D.resid,amplitude=D.span_over_MDC)),'F7_variancia.csv')

# ---------- F4 artefato do viscosímetro ((b) 6,08 × 4,0 cm, y de 2,25 a 4,15)
PT=pd.read_csv(cpath('visc_points.csv'),parse_dates=['date']); V=pd.read_csv(cpath('visc_runs.csv'),parse_dates=['date'])
V=V[V.blend.isin(order)&(V.date>='2026-07-20')]
b0=PT[(PT.blend=='B0')&(PT.date>='2026-07-20')]
grava(curvas([pd.DataFrame(dict(classe='artefato' if dte>=pd.Timestamp('2026-09-20') else 'normal',taxa=g.rate.values,visc=g.visc.values))
              for dte,g in b0.groupby('date')]),'F4a_curvas.csv')
s=srt(V.rename(columns={'blend':'mistura','date':'data'}))[['mistura','data','visc_last']]; grava(s,'F4b_series.csv')
rotulos('F4b',[(q.data.iloc[-1],q.visc_last.iloc[-1],b) for b,q in s.groupby('mistura')],(2.25,4.15),4.0)

# ---------- F5 tensão superficial ((a) 8,0 × 4,2 cm, y de 14 a 30; falhas grosseiras presas às bordas do eixo)
T=pd.read_csv(cpath('ts_runs.csv'),parse_dates=['date'])
Mt=T[T.blend.isin(order)&(T.date>='2026-07-20')]; L=[]; R=[]; Xf=[]
for b in order:
    s=Mt[(Mt.blend==b)].sort_values('date'); so=s[s['mean'].between(20,32)].groupby('date')['mean'].last()
    L.append(pd.DataFrame(dict(mistura=b,data=so.index,ts=so.values))); R.append((so.index[-1],so.values[-1],b))
    for _,r in s[~s['mean'].between(20.5,32)].iterrows():
        yv=min(max(r['mean'],14.5),29.6); Xf.append(dict(lado='sup' if yv>20 else 'inf',data=r.date,y=yv,rotulo=f"{b}: \\num{{{r['mean']:.1f}}}"))
# rótulo da falha abaixo (borda superior) ou acima (inferior) do ×, à esquerda se outra falha da mesma borda vier em até 14 dias
Xf=pd.DataFrame(Xf).sort_values('data')
Xf['ancora']=[('north' if r.lado=='sup' else 'south')+(' east' if ((Xf.lado==r.lado)&(Xf.data>r.data)&(Xf.data<=r.data+pd.Timedelta(days=14))).any() else ' west')
              for r in Xf.itertuples()]
grava(pd.concat(L),'F5a_series.csv'); rotulos('F5a',R,(14,30),4.2); grava(Xf,'F5a_falhas.csv')
# (b) medidas do B10 principal e das réplicas B10A–F (sem falhas grosseiras); x = posição da amostra no eixo
Rb=T[T.blend.str.match(r'B10[A-F]?$')&T['mean'].between(20,32)].sort_values(['blend','date']).copy()
am=sorted(Rb.blend.unique()); rng=np.random.default_rng(0)
Rb['x']=Rb.blend.map({b:i for i,b in enumerate(am)})+np.where(Rb.blend=='B10',rng.uniform(-0.22,0.22,len(Rb)),0)
grava(pd.DataFrame(dict(amostra=Rb.blend,tipo=np.where(Rb.blend=='B10','principal',np.where(Rb.rep.notna(),'remedida','replica')),x=Rb.x,ts=Rb['mean'])),'F5b_b10.csv')

# ---------- F8 correlação viscosidade × tensão (paradoxo de Simpson)
d=W[(W.valid==True)&(W.ok==True)].dropna(subset=['eta_slope','ts']).copy()
r0=stats.pearsonr(d.eta_slope,d.ts)
for c in ['eta_slope','ts']: d[c+'_r']=smf.ols(f'{c} ~ C(blend)+C(w)',d).fit().resid
r1=stats.pearsonr(d.eta_slope_r,d.ts_r)
grava(srt(pd.DataFrame(dict(mistura=d.blend,eta=d.eta_slope,ts=d.ts,eta_res=d.eta_slope_r,ts_res=d.ts_r))),'F8_pontos.csv')
print('Simpson n=%d r_pooled=%.2f r_resid=%.2f p=%.2f'%(len(d),r0[0],r1[0],r1[1]))

# ---------- S1 artefatos do FTIR ((b) 3,4 × 3,6 cm; (c) 3,4 × 3,6 cm, y de 0,96 a 1,08)
F=pd.read_pickle(cpath('ir_feat.pkl')); F['idx']=range(len(F)); S=pickle.load(open(cpath('ir_specs.pkl'),'rb'))
A=F[F.atr_ok]; mainA=A[A.blend.isin(order)]
c2=np.polyfit(mainA.pct,mainA.A_CO,2); xx=np.linspace(0,100,51); rng=np.random.default_rng(0)
pts=[pd.DataFrame(dict(serie=b,pct=s.pct+rng.uniform(-1,1,len(s)),area=s.A_CO)) for b in order for s in [mainA[mainA.blend==b]]]
rep=A[A.blend.isin(['B10A','B10B','B10C'])]
grava(pd.concat(pts+[pd.DataFrame(dict(serie='replica',pct=10,area=rep.A_CO))]),'S1a_pontos.csv')
grava(pd.DataFrame(dict(x=xx,y=np.polyval(c2,xx))),'S1a_ajuste.csv')
cur=[]
for _,r in F[(F.cell=='HATR')&(F.blend=='B0')].iterrows():
    dd=S[r.key]; mm=(dd[:,0]>1650)&(dd[:,0]<1820); x,y=dd[mm,0],dd[mm,1]; k=reduz(x,y,3.4/170,3.6/0.24)
    cur.append(pd.DataFrame(dict(classe='negativa' if y.min()<-0.01 else 'normal',nu=x[k],A=y[k])))
grava(curvas(cur),'S1b_hatr.csv')
L=[]; R=[]
for b in ['B40','B50','B100']:
    s=A[A.blend==b].sort_values('date'); r=s.r1715/s.r1715.iloc[:3].mean()
    L.append(pd.DataFrame(dict(mistura=b,data=s.date.values,r=r.values))); R.append((s.date.iloc[-1],r.iloc[-1],b))
grava(pd.concat(L),'S1c_series.csv'); rotulos('S1c',R,(0.96,1.08),3.6,dx=6)

# ---------- S2 UV-Vis ((a) 5,25 × 4,0 cm; (b) 5,25 × 4,0 cm, y de 0,86 a 1,04)
U=pd.read_csv(cpath('uv_long.csv'),parse_dates=['date']); U=U[(U.date>='2026-07-20')&U.wl.between(300,600)]
E=pd.read_csv(cpath('uv_feat.csv'),parse_dates=['date'])
cur=[]
for b in ['B0','B50','B100']:
    for dte,g in U[U.well==b].groupby('date'):
        g=g.sort_values('wl'); k=reduz(g.wl,g.A,5.25/300,4.0/4.2); cur.append(pd.DataFrame(dict(mistura=b,wl=g.wl.values[k],A=g.A.values[k])))
grava(curvas(cur),'S2a_espectros.csv')
L=[]; R=[]
for b in ['B100','B50']:
    s=E[E.blend==b].sort_values('date'); a=s.A450/s.A450.iloc[:3].mean(); q=s.A450/s.A400; q=q/q.iloc[:3].mean()
    L+=[pd.DataFrame(dict(serie=b+'_A450',data=s.date.values,v=a.values)),pd.DataFrame(dict(serie=b+'_razao',data=s.date.values,v=q.values))]
    R+=[(s.date.iloc[-1],a.iloc[-1],b+' A$_{450}$'),(s.date.iloc[-1],q.iloc[-1],b+' A$_{450}$/A$_{400}$')]
grava(pd.concat(L),'S2b_series.csv'); rotulos('S2b',R,(0.86,1.04),4.0,dx=5)

# ---------- S3 artefato do TG ((a, b) 3,7 × 3,4 cm)
CV=pickle.load(open(cpath('tg_curves.pkl'),'rb')); cur=[]
for b in ['B0','B100']:
    for _,r in TGm[TGm.blend==b].iterrows():
        Tt,mm=CV[r.key][:2]; k=reduz(Tt,mm,3.7/400,3.4/105)
        cur.append(pd.DataFrame(dict(mistura=b,classe='deslocada' if r['shift'] else 'normal',T=Tt[k],massa=mm[k])))
grava(curvas(cur),'S3ab_curvas.csv')
grava(pd.DataFrame(dict(classe=np.where(TGm['shift'],'deslocada','normal'),res400=TGm.res400.clip(-1,4),dT50=TGm.dT50)),'S3c_residuo.csv')

with open(os.path.join(DADOS,'valores.tex'),'w') as fh:
    fh.write('% Gerado por data/analise_dados_brutos/bx_pipeline_dados_brutos.py; não editar à mão.\n')
    for k,v in VAL.items(): fh.write(f'\\pgfkeyssetvalue{{/bx/{k}}}{{{v}}}\n')
