# /// script
# requires-python = ">=3.11"
# dependencies = ["numpy>=2", "pandas", "scipy", "statsmodels", "matplotlib", "xlrd", "openpyxl"]
# ///
# Pipeline dos dados brutos BX: parsers → estatística → figuras do TCC.
# Rodar da raiz do repositório:  uv run data/analise_dados_brutos/bx_pipeline_dados_brutos.py
# Requer pdftotext (poppler-utils) para os PDFs do viscosímetro e do tensiômetro.
# Intermediários em data/analise_dados_brutos/cache/; figuras em src/img/resultados/.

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


# ==================== figuras ====================

import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
import matplotlib.dates as mdates
from matplotlib.ticker import FuncFormatter
def _cf(v,p):
    s=f'{v:.6g}'; return s.replace('.',',').replace('-','−')
def commas(fig):
    for a in fig.axes:
        for axis in (a.xaxis,a.yaxis):
            if isinstance(axis.get_major_formatter(),mdates.DateFormatter) or axis.get_major_formatter().__class__.__name__ in ('FixedFormatter','StrMethodFormatter'): continue
            if axis.get_major_formatter().__class__.__name__=='ScalarFormatter': axis.set_major_formatter(FuncFormatter(_cf))
def save(fig,name):
    commas(fig); fig.savefig(opath(name),bbox_inches='tight'); plt.close(fig); print('figura',name)
# 16 cm = largura útil da página A4 na abnTeX2; as figuras entram com width=\textwidth
TW=16/2.54
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8,'axes.titlesize':8,'axes.labelsize':8,'xtick.labelsize':7,'ytick.labelsize':7,'legend.fontsize':7,
    'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#8a8984','axes.labelcolor':'#0b0b0b','xtick.color':'#52514e','ytick.color':'#52514e',
    'axes.grid':True,'grid.color':'#e6e5e0','grid.linewidth':0.5,'axes.titleweight':'bold','axes.titlelocation':'left','lines.linewidth':1.2,'pdf.fonttype':42})
ramp=['#86b6ef','#5598e7','#2a78d6','#256abf','#1c5cab','#184f95','#0d366b']; CB=dict(zip(order,ramp)); Cc=CB
CRIT='#d03b3b'; ORANGE='#eb6834'; GRAY='#8a8984'; TXT2='#52514e'
fmt=mdates.DateFormatter('%d/%m')
_q={}
def endlabel(ax,x,y,txt,c,gap=None):
    _q.setdefault(id(ax),(ax,[],[]))[1].append((x,y,txt))
    if gap: _q[id(ax)][2].append(gap)
def flush(ax):
    if id(ax) not in _q: return
    _,items,gaps=_q.pop(id(ax)); rng=ax.get_ylim(); g=gaps[0] if gaps else 0.035*(rng[1]-rng[0])
    items=sorted(items,key=lambda t:t[1]); ys=[t[1] for t in items]
    for _ in range(200):
        moved=False
        for i in range(1,len(ys)):
            if ys[i]-ys[i-1]<g:
                dd=(g-(ys[i]-ys[i-1]))/2; ys[i]+=dd; ys[i-1]-=dd; moved=True
        if not moved: break
    for (x,y,t),yy in zip(items,ys): ax.text(x,yy,' '+t,color=TXT2,fontsize=6.5,va='center')
W=pd.read_csv(cpath('weekly_merged.csv'),parse_dates=['d_visc','d_ts','d_ir','d_uv'])
TGm=pd.read_csv(cpath('tg_main.csv'),parse_dates=['date'])
TGn=TGm[~TGm['shift']].rename(columns={'T50':'T50_tg'})

# ---------- F1 linha do tempo (Parte experimental)
fig,ax=plt.subplots(figsize=(TW,2.4))
rows=[('Viscosidade','d_visc'),('Tensão superficial','d_ts'),('FTIR (ATR + HATR)','d_ir'),('UV-Vis','d_uv')]
for i,(lab,c) in enumerate(rows[::-1]):
    ds=W[c].dropna().unique(); ax.plot(ds,[i]*len(ds),'o',color='#2a78d6',ms=4.5)
tgd=TGm.groupby(TGm.date.dt.to_period('W'))['date'].min().values
ax.plot(tgd,[4]*len(tgd),'o',color='#2a78d6',ms=4.5)
ax.set_yticks(range(5)); ax.set_yticklabels([r[0] for r in rows[::-1]]+['TG (ar)']); ax.grid(axis='y',visible=False)
ev=[('2026-08-13','TG: curvas deslocadas',5.25,'right'),('2026-09-04','UV: degrau de caminho óptico',4.6,'right'),('2026-09-23','FTIR: resolução 2 → 4 cm⁻¹',4.6,'right'),('2026-09-25','viscosímetro: offset de torque',5.25,'left'),('2026-09-29','tensiômetro: sensor de T fixo',4.6,'left')]
for dte,txt,yy,ha in ev:
    ax.axvline(pd.Timestamp(dte),color=CRIT,lw=0.8,ls='--',ymax=(yy+0.3+0.6)/6.6); ax.text(pd.Timestamp(dte)+pd.Timedelta(days=0.6 if ha=='left' else -0.6),yy,txt,color=CRIT,fontsize=6,ha=ha,va='bottom')
ax.set_ylim(-0.6,6.0); ax.xaxis.set_major_formatter(fmt); ax.set_xlim(pd.Timestamp('2026-07-08'),pd.Timestamp('2026-10-28'))
save(fig,'F1_linha_do_tempo.pdf')

# ---------- F2 efeito da composição (5 painéis: 3 + 2)
fig=plt.figure(figsize=(TW,4.6)); gs=fig.add_gridspec(2,6,hspace=0.55,wspace=1.1)
axs=[fig.add_subplot(gs[0,0:2]),fig.add_subplot(gs[0,2:4]),fig.add_subplot(gs[0,4:6]),fig.add_subplot(gs[1,1:3]),fig.add_subplot(gs[1,3:5])]
specs=[('eta_slope',W.valid==True,'Viscosidade newtoniana (cP)','log'),('ts',W.ok==True,'Tensão superficial (mN/m)','lin'),
       ('A_CO',W.pct>=0,'Área C=O, ATR (u.a.)','quad'),('A450',W.pct>=0,'A$_{450}$','lin'),('T50_tg',None,'T$_{50}$ (°C)','lin')]
print('\nF2 (média por mistura):')
for k,(a,(v,cond,lab,model)) in enumerate(zip(axs,specs)):
    d=(TGn if cond is None else W[cond]).dropna(subset=[v]); g=d.groupby('pct')[v].agg(['mean','std'])
    print('  ',v,g['mean'].round(3).to_dict())
    for p,r in g.iterrows(): a.errorbar(p,r['mean'],yerr=r['std'],fmt='o',color=CB['B%d'%p],ms=4,capsize=2,mec='white',mew=0.5,elinewidth=1)
    x=np.linspace(0,100,200)
    if model=='log':
        l=stats.linregress(g.index/100,np.log(g['mean'])); a.plot(x,np.exp(l.intercept+l.slope*x/100),color=GRAY,lw=0.8,zorder=0); txt=f'ln μ linear\nR² = {l.rvalue**2:.3f}'
    elif model=='quad':
        c=np.polyfit(d.pct,d[v],2); a.plot(x,np.polyval(c,x),color=GRAY,lw=0.8,zorder=0); txt=f'quadrático\nR² = {1-np.sum((np.polyval(c,d.pct)-d[v])**2)/np.sum((d[v]-d[v].mean())**2):.3f}'
    else:
        l=stats.linregress(d.pct,d[v]); a.plot(x,l.intercept+l.slope*x,color=GRAY,lw=0.8,zorder=0); txt=f'linear\nR² = {l.rvalue**2:.3f}'
    print('     ',txt.replace('\n',' '))
    a.text(0.04,0.96,txt.replace('.',','),transform=a.transAxes,va='top',fontsize=6.5,color=TXT2)
    a.set_title('(%s)'%'abcde'[k]); a.set_ylabel(lab); a.set_xlabel('Biodiesel (% v/v)'); a.set_xticks([0,20,40,60,80,100])
save(fig,'F2_composicao.pdf')

# ---------- F3 espectros FTIR + PCA
F=pd.read_pickle(cpath('ir_feat.pkl')); X=np.load(cpath('ir_X.npy')); grid=np.load(cpath('ir_grid.npy')); F['idx']=range(len(F))
A=F[F.atr_ok&F.blend.isin(order)]
fig=plt.figure(figsize=(TW,5.0)); gs=fig.add_gridspec(2,2,height_ratios=[1.15,1],hspace=0.45,wspace=0.3)
ax=[fig.add_subplot(gs[0,:]),fig.add_subplot(gs[1,0]),fig.add_subplot(gs[1,1])]
for b in order:
    Y=X[A[A.blend==b].idx].mean(0); m=(grid>=650)&(grid<=3100); ax[0].plot(grid[m],Y[m],color=CB[b],lw=0.9,label=b)
for wn,lab,yy in [(2924,'C–H',0.295),(1742,'C=O éster',0.30),(1436,'O–CH₃',0.125),(1170,'C–O éster',0.18),(722,'(CH₂)ₙ',0.105)]:
    ax[0].text(wn,yy,lab,ha='center',fontsize=6.5,color=TXT2)
ax[0].set_xlim(3100,650); ax[0].set_ylim(-0.005,0.33); ax[0].set_xlabel('Número de onda (cm⁻¹)'); ax[0].set_ylabel('Absorbância (ATR)')
ax[0].legend(ncol=2,frameon=False,loc='center',bbox_to_anchor=(0.42,0.55),handlelength=1.5,columnspacing=1.2)
ax[0].set_title('(a)')
m=((grid>=700)&(grid<=1800))|((grid>=2800)&(grid<=3050))
off=np.array([X[i][(grid>=1850)&(grid<=1950)].mean() for i in A.idx]); Y=X[A.idx][:,m]-off[:,None]; Yc=Y-Y.mean(0)
U_,s_,Vt=np.linalg.svd(Yc,full_matrices=False); ev=s_**2/np.sum(s_**2); Tsc=U_*s_
if np.corrcoef(Tsc[:,0],A.pct)[0,1]<0: Tsc[:,0]*=-1; Vt[0]*=-1
for b in order:
    ii=(A.blend==b).values; ax[1].plot(Tsc[ii,0],Tsc[ii,1],'o',color=CB[b],ms=3.5,mec='white',mew=0.4)
ax[1].set_xlabel(f'PC1 ({ev[0]*100:.1f}%)'.replace('.',',')); ax[1].set_ylabel(f'PC2 ({ev[1]*100:.1f}%)'.replace('.',','))
ax[1].set_title('(b)')
gg=grid[m]; br=np.where(np.diff(gg)>1)[0][0]+1
for seg in [slice(0,br),slice(br,None)]:
    ax[2].plot(gg[seg],Vt[0][seg],color='#2a78d6',lw=0.8); ax[2].plot(gg[seg],Vt[1][seg],color=ORANGE,lw=0.8)
ax[2].plot([],[],color='#2a78d6',label='PC1'); ax[2].plot([],[],color=ORANGE,label='PC2')
ax[2].invert_xaxis(); ax[2].legend(frameon=False); ax[2].set_xlabel('Número de onda (cm⁻¹)'); ax[2].set_ylabel('Peso (loading)'); ax[2].set_title('(c)')
print('F3: %d espectros; PC1 r com %%B: %.3f; EV'%(len(A),np.corrcoef(Tsc[:,0],A.pct)[0,1]),(ev[:3]*100).round(2))
save(fig,'F3_ftir_espectros_pca.pdf')

# ---------- F6 envelhecimento em unidades de MDC (2 × 3)
P=pd.read_csv(cpath('performance.csv')).set_index('var')
sp=[('eta_slope',W.valid==True,'(a) Viscosidade','d_visc'),('ts',W.ok==True,'(b) Tensão superficial','d_ts'),('A_CO',W.pct>=0,'(c) FTIR: área C=O','d_ir'),
    ('r1715',W.pct>0,'(d) FTIR: ombro C=O','d_ir'),('r450_400',W.pct>0,'(e) UV-Vis: A$_{450}$/A$_{400}$','d_uv'),('T50_tg',None,'(f) TG: T$_{50}$','date')]
fig,ax=plt.subplots(2,3,figsize=(TW,4.4),sharey=True,sharex=True); ax=ax.ravel()
for a,(v,cond,lab,dc) in zip(ax,sp):
    Mv=P.loc[v,'MDC']; d=(TGn if cond is None else W[cond]).dropna(subset=[v])
    a.axhspan(-1,1,color='#e7f1fb',zorder=0); a.axhline(0,color=GRAY,lw=0.5)
    for b in ['B0','B50','B100']:
        s=d[d.blend==b].sort_values(dc)
        if len(s)==0 or (v in ('r1715','r450_400') and b=='B0'): continue
        z=(s[v]-s[v].iloc[:3].mean())/Mv; a.plot(s[dc],z,'-o',color=CB[b],ms=2.5,lw=1,label=b)
    a.set_title(lab); a.xaxis.set_major_formatter(fmt); a.xaxis.set_major_locator(mdates.MonthLocator())
    a.set_xlim(pd.Timestamp('2026-07-20'),pd.Timestamp('2026-10-28'))
for a in (ax[0],ax[3]): a.set_ylabel('Desvio do início (MDC)')
ax[0].legend(frameon=False,loc='lower left'); ax[0].set_ylim(-3.2,3.2)
save(fig,'F6_envelhecimento_MDC.pdf')

# ---------- F7 partição da variância
D=pd.read_csv(cpath('variance_decomp.csv'))
labmap={'Viscosidade (planilha: ponto 330 s-1), todas as datas':'Viscosidade – valor da planilha\n(todas as datas)',
 'Viscosidade ponto 330 s-1, até 17/09':'Viscosidade – mesmo ponto,\naté 17/09',
 'Viscosidade newtoniana (inclinação), até 17/09':'Viscosidade newtoniana\n(inclinação τ×γ̇), até 17/09',
 'TG T50, todas as corridas':'TG – T50, todas as corridas',
 'TG T50, corridas normais':'TG – T50, sem corridas\ndeslocadas',
 'Tensão superficial (sem falhas grosseiras)':'Tensão superficial\n(sem falhas grosseiras)',
 'FTIR área C=O (ATR)':'FTIR – área C=O (ATR)','FTIR ombro C=O A1715/A1742':'FTIR – ombro C=O\n(A1715/A1742)',
 'UV-Vis A450 (carotenoides)':'UV-Vis – A450','UV-Vis razão A450/A400':'UV-Vis – A450/A400'}
D=D.set_index('var').loc[list(labmap)].reset_index(); lab=[labmap[v] for v in D['var']]
fig,ax=plt.subplots(figsize=(TW-1.25,4.0))
y=np.arange(len(D))[::-1]
ax.barh(y,D.comp,color='#2a78d6',edgecolor='white',linewidth=1.2,label='Composição (mistura)')
ax.barh(y,D.date,left=D.comp,color=ORANGE,edgecolor='white',linewidth=1.2,label='Dia de medição')
ax.barh(y,D.resid,left=D.comp+D.date,color='#c3c2b7',edgecolor='white',linewidth=1.2,label='Resíduo (ruído)')
ax.set_yticks(y); ax.set_yticklabels(lab,fontsize=7); ax.set_xlim(0,100); ax.set_xlabel('% da variância (modelo aditivo mistura + semana)')
for yi,(_,r) in zip(y,D.iterrows()):
    ax.text(101,yi,f'faixa/MDC = {r.span_over_MDC:.1f}'.replace('.',','),va='center',fontsize=6.5,color=TXT2)
ax.legend(loc='lower left',bbox_to_anchor=(-0.02,1.0),ncol=3,frameon=False)
ax.grid(axis='y',visible=False)
save(fig,'F7_decomposicao_variancia.pdf')

# ---------- F4 artefato do viscosímetro (seção de artefatos; layout a revisar)
PT=pd.read_csv(cpath('visc_points.csv'),parse_dates=['date']); V=pd.read_csv(cpath('visc_runs.csv'),parse_dates=['date'])
V=V[V.blend.isin(order)&(V.date>='2026-07-20')]
fig,ax=plt.subplots(1,2,figsize=(TW,3.0))
b0=PT[(PT.blend=='B0')&(PT.date>='2026-07-20')]
for dte,g in b0.groupby('date'):
    bad=dte>=pd.Timestamp('2026-09-20')
    ax[0].plot(g.rate,g.visc,'-o',ms=2.5,lw=1.2 if bad else 0.9,color=CRIT if bad else '#86b6ef',alpha=0.95 if bad else 0.8)
ax[0].plot([],[],'-o',ms=2.5,color='#86b6ef',label='28/07 a 17/09'); ax[0].plot([],[],'-o',ms=2.5,color=CRIT,label='25/09 a 22/10')
ax[0].set_xlabel('Taxa de cisalhamento (s⁻¹)'); ax[0].set_ylabel('Viscosidade aparente (cP)'); ax[0].legend(frameon=False); ax[0].set_title('(a)')
for b in order:
    s=V[V.blend==b].sort_values('date'); ax[1].plot(s.date,s.visc_last,'-o',color=Cc[b],ms=2.5,lw=1)
ax[1].set_ylim(2.25,4.15)
for b in order:
    s=V[V.blend==b].sort_values('date'); endlabel(ax[1],s.date.iloc[-1],s.visc_last.iloc[-1],b,Cc[b],gap=0.07)
ax[1].axvspan(pd.Timestamp('2026-09-21'),pd.Timestamp('2026-10-25'),color='#fbe3e3',zorder=0)
ax[1].xaxis.set_major_formatter(fmt); ax[1].set_ylabel('Viscosidade a 330 s⁻¹ (cP)'); ax[1].set_title('(b)')
[flush(a) for a in fig.axes]; save(fig,'F4_viscosidade_artefato.pdf')

# ---------- F5 tensão superficial (seção de artefatos; layout a revisar)
T=pd.read_csv(cpath('ts_runs.csv'),parse_dates=['date'])
fig,ax=plt.subplots(1,2,figsize=(TW,3.2),gridspec_kw={'width_ratios':[2.0,1]})
Mt=T[T.blend.isin(order)&(T.date>='2026-07-20')]
for b in order:
    s=Mt[(Mt.blend==b)].sort_values('date'); ok=s['mean'].between(20,32)
    so=s[ok].groupby('date')['mean'].last()
    ax[0].plot(so.index,so.values,'-o',color=Cc[b],ms=2.5,lw=1); ax[0].set_ylim(14,30); endlabel(ax[0],so.index[-1],so.values[-1],b,Cc[b],gap=0.45)
    bad=s[~s['mean'].between(20.5,32)]
    for _,r in bad.iterrows():
        yv=min(max(r['mean'],14.5),29.6)
        ax[0].plot(r.date,yv,'x',color=CRIT,ms=5,mew=1.2)
        ax[0].annotate(f"{b}: {r['mean']:.1f}".replace('.',','),(r.date,yv),xytext=(3,-8 if yv>20 else 4),textcoords='offset points',fontsize=6,color=CRIT)
ax[0].set_ylim(14,30); ax[0].xaxis.set_major_formatter(fmt); ax[0].set_ylabel('Tensão superficial (mN/m)'); ax[0].set_title('(a)')
Rb=T[T.blend.str.match(r'B10[A-F]?$')&T['mean'].between(20,32)].copy(); Rb['lab']=Rb.blend+Rb.rep.fillna('').map(lambda x:' (rep.)' if x else '')+' '+Rb.date.dt.strftime('%d/%m')
Rb=Rb.sort_values('mean')
ax[1].barh(range(len(Rb)),Rb['mean'],color=['#2a78d6' if b=='B10' else '#86b6ef' for b in Rb.blend],edgecolor='white',linewidth=1)
ax[1].set_yticks(range(len(Rb))); ax[1].set_yticklabels(Rb.lab,fontsize=5); ax[1].set_xlim(20,28.5); ax[1].set_xlabel('mN/m'); ax[1].grid(axis='y',visible=False); ax[1].set_title('(b)')
[flush(a) for a in fig.axes]; save(fig,'F5_tensao_superficial.pdf')

# ---------- F8 correlação viscosidade × tensão (paradoxo de Simpson)
d=W[(W.valid==True)&(W.ok==True)].dropna(subset=['eta_slope','ts']).copy()
fig,ax=plt.subplots(1,2,figsize=(TW,2.9))
for b in order:
    s=d[d.blend==b]; ax[0].plot(s.eta_slope,s.ts,'o',color=CB[b],ms=3.5,mec='white',mew=0.4,label=b)
r0=stats.pearsonr(d.eta_slope,d.ts); ax[0].set_xlabel('Viscosidade newtoniana (cP)'); ax[0].set_ylabel('Tensão superficial (mN/m)')
ax[0].set_title('(a)'); ax[0].legend(frameon=False,ncol=2)
for c in ['eta_slope','ts']: d[c+'_r']=smf.ols(f'{c} ~ C(blend)+C(w)',d).fit().resid
r1=stats.pearsonr(d.eta_slope_r,d.ts_r)
for b in order:
    s=d[d.blend==b]; ax[1].plot(s.eta_slope_r,s.ts_r,'o',color=CB[b],ms=3.5,mec='white',mew=0.4)
ax[1].axhline(0,color=GRAY,lw=.5); ax[1].axvline(0,color=GRAY,lw=.5)
ax[1].set_xlabel('Resíduo da viscosidade (cP)'); ax[1].set_ylabel('Resíduo da tensão (mN/m)'); ax[1].set_title('(b)')
print('Simpson n=%d r_pooled=%.2f r_resid=%.2f p=%.2f'%(len(d),r0[0],r1[0],r1[1]))
save(fig,'F8_correlacao_simpson.pdf')

# ---------- S1 artefatos do FTIR (apêndice; layout a revisar)
F=pd.read_pickle(cpath('ir_feat.pkl')); F['idx']=range(len(F)); S=pickle.load(open(cpath('ir_specs.pkl'),'rb'))
fig,ax=plt.subplots(1,3,figsize=(TW,2.8))
A=F[F.atr_ok]; mainA=A[A.blend.isin(order)]
c2=np.polyfit(mainA.pct,mainA.A_CO,2); xx=np.linspace(0,100,200)
rng=np.random.default_rng(0)
for b in order:
    s=mainA[mainA.blend==b]; ax[0].plot(s.pct+rng.uniform(-1,1,len(s)),s.A_CO,'o',color=CB[b],ms=2.5,alpha=0.85)
rep=A[A.blend.isin(['B10A','B10B','B10C'])]
ax[0].plot(np.full(len(rep),10),rep.A_CO,'D',color=ORANGE,ms=4,mec='white',label='réplicas B10A/B/C')
ax[0].plot(xx,np.polyval(c2,xx),color=GRAY,lw=0.8,zorder=0,label='ajuste quadrático')
ax[0].set_xlabel('Biodiesel nominal (% v/v)'); ax[0].set_ylabel('Área C=O (ATR)'); ax[0].legend(frameon=False,fontsize=6); ax[0].set_title('(a)')
H=F[(F.cell=='HATR')&(F.blend=='B0')]
for _,r in H.iterrows():
    dd=S[r.key]; mm=(dd[:,0]>1650)&(dd[:,0]<1820)
    neg=dd[mm,1].min()<-0.01
    ax[1].plot(dd[mm,0],dd[mm,1],color=CRIT if neg else '#86b6ef',lw=1.0 if neg else 0.8)
ax[1].plot([],[],color='#86b6ef',label='datas normais'); ax[1].plot([],[],color=CRIT,label='banda negativa')
ax[1].invert_xaxis(); ax[1].set_xlabel('cm⁻¹'); ax[1].set_ylabel('Absorbância (HATR)'); ax[1].legend(frameon=False,fontsize=6); ax[1].set_title('(b)')
ax[2].set_ylim(0.96,1.08)
for b in ['B40','B50','B100']:
    s=A[A.blend==b].sort_values('date'); ax[2].plot(s.date,s.r1715/s.r1715.iloc[:3].mean(),'-o',color=CB[b],ms=2.5,lw=1); endlabel(ax[2],s.date.iloc[-1],(s.r1715/s.r1715.iloc[:3].mean()).iloc[-1],b,CB[b])
ax[2].axvline(pd.Timestamp('2026-09-21'),color=CRIT,ls='--',lw=0.8)
ax[2].xaxis.set_major_formatter(fmt); ax[2].set_ylabel('A1715/A1742 relativo ao início'); ax[2].set_title('(c)')
[flush(a) for a in fig.axes]; save(fig,'S1_ftir_artefatos.pdf')

# ---------- S2 UV-Vis (apêndice; layout a revisar)
U=pd.read_csv(cpath('uv_long.csv'),parse_dates=['date']); U=U[U.date>='2026-07-20']
E=pd.read_csv(cpath('uv_feat.csv'),parse_dates=['date'])
fig,ax=plt.subplots(1,2,figsize=(TW,3.0))
for wl_ in ['B0','B50','B100']:
    s=U[(U.well==wl_)]
    for dte,g in s.groupby('date'): ax[0].plot(g.wl,g.A,color=CB[wl_],lw=0.7,alpha=0.7)
ax[0].axvspan(300,360,color='#fbe3e3',zorder=0)
for wl_,yy in [('B100',1.9),('B50',1.08),('B0',0.3)]: ax[0].text(456,yy,wl_,color=TXT2,fontsize=7)
for p in [425,452,480]: ax[0].axvline(p,color=GRAY,lw=0.5,ls=':')
ax[0].set_xlim(300,600); ax[0].set_xlabel('Comprimento de onda (nm)'); ax[0].set_ylabel('Absorbância'); ax[0].set_title('(a)')
for b in ['B100','B50']:
    s=E[E.blend==b].sort_values('date')
    ax[1].plot(s.date,s.A450/s.A450.iloc[:3].mean(),'-o',color=CB[b],ms=2.5,lw=1); endlabel(ax[1],s.date.iloc[-1],(s.A450/s.A450.iloc[:3].mean()).iloc[-1],b+' A450',CB[b])
    r=s.A450/s.A400; ax[1].plot(s.date,r/r.iloc[:3].mean(),'--s',color=CB[b],ms=2,lw=0.8); endlabel(ax[1],s.date.iloc[-1],(r/r.iloc[:3].mean()).iloc[-1],b+' A450/A400',CB[b])
ax[1].xaxis.set_major_formatter(fmt); ax[1].set_ylabel('Relativo às 3 primeiras datas'); ax[1].set_title('(b)')
[flush(a) for a in fig.axes]; save(fig,'S2_uvvis.pdf')

# ---------- S3 artefato do TG (apêndice; layout a revisar)
CV=pickle.load(open(cpath('tg_curves.pkl'),'rb'))
fig,ax=plt.subplots(1,3,figsize=(TW,2.8))
for k,(a,b) in enumerate(zip(ax[:2],['B0','B100'])):
    for _,r in TGm[TGm.blend==b].iterrows():
        Tt,mm,_,_,_=CV[r.key]; a.plot(Tt,mm,color=CRIT if r['shift'] else '#2a78d6',lw=1.0 if r['shift'] else 0.7,alpha=0.9)
    a.plot([],[],color='#2a78d6',label='normais'); a.plot([],[],color=CRIT,label='deslocadas')
    a.set_xlabel('Temperatura (°C)'); a.set_ylabel('Massa (%)'); a.legend(frameon=False,fontsize=6); a.set_title('(%s) %s'%('ab'[k],b))
for sh,c,lab_ in [(False,'#2a78d6','normais'),(True,CRIT,'deslocadas')]:
    q=TGm[TGm['shift']==sh]; ax[2].plot(q.res400.clip(-1,4),q.dT50,'o',color=c,ms=3,mec='white',mew=0.4,label=lab_)
ax[2].axhline(-25,color=GRAY,ls='--',lw=0.8)
ax[2].set_xlabel('Resíduo a 400 °C (%)'); ax[2].set_ylabel('T50 − T50 de referência (°C)'); ax[2].legend(frameon=False,fontsize=6); ax[2].set_title('(c)')
save(fig,'S3_tg_artefato.pdf')
