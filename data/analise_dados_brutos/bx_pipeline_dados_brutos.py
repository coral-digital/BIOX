# /// script
# requires-python = ">=3.11"
# dependencies = ["numpy>=2", "pandas", "scipy", "statsmodels", "scikit-learn", "xlrd", "openpyxl"]
# ///
# Pipeline dos dados brutos BX: parsers → estatística → dados das figuras e tabelas do TCC → conferência dos números do texto.
# Rodar da raiz do repositório:  uv run data/analise_dados_brutos/bx_pipeline_dados_brutos.py
# Requer pdftotext (poppler-utils) para os PDFs do viscosímetro e do tensiômetro.
# Intermediários em data/analise_dados_brutos/cache/ (não versionados). Saídas versionadas, lidas pelo LaTeX:
#   src/figuras/dados/*.csv e valores.tex  →  desenhados pelos src/figuras/<nome>.tex (pgfplots), um por \label{fig:<nome>}
#   src/tabelas/tab_*.tex                  →  tabelas geradas (as demais tabelas do texto são escritas à mão)

import os
ROOT=os.path.abspath(os.path.join(os.path.dirname(__file__),'..','..'))
RAW=os.path.join(ROOT,'data')
HERE=os.path.join(RAW,'analise_dados_brutos')
CACHE=os.path.join(HERE,'cache'); os.makedirs(CACHE,exist_ok=True)
OUT=os.path.join(ROOT,'src','figuras'); os.makedirs(OUT,exist_ok=True)
TAB=os.path.join(ROOT,'src','tabelas'); os.makedirs(TAB,exist_ok=True)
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
# Regras de validade usadas em todo o pipeline:
# - viscosidade: só as corridas até 17/09; a partir de 25/09 há offset de torque em todas as misturas (fig:artefatos a)
VISC_VALIDA_ATE='2026-09-20'
# - tensão superficial: fora de 20–32 mN/m é falha grosseira (103–106 mN/m; 15,0 e 15,9 mN/m). TS_EXCLUIDAS lista leituras
#   dentro da faixa excluídas por decisão explícita, como (mistura, 'AAAA-MM-DD'):
#   - B100 em 05/10 (21,68 mN/m): ficou 2,3 mN/m abaixo do B0 do mesmo dia (23,99), a única data em que o B100 lê abaixo
#     do B0; a corrida em si não mostra falha (10 leituras estáveis, ±0,01 mN/m). Decisão de 06/11/2026.
TS_FAIXA=(20,32); TS_EXCLUIDAS=[('B100','2026-10-05')]
def ts_ok(T):
    exc=pd.Series([(b,str(pd.Timestamp(d).date())) in set(TS_EXCLUIDAS) for b,d in zip(T.blend,T.date)],index=T.index)
    return T['mean'].between(*TS_FAIXA)&~exc
wk=lambda d: (pd.to_datetime(d)-pd.Timestamp('2026-07-20')).dt.days//7   # week index (Mon 20/07 = 0)
V=pd.read_csv(cpath('visc_runs.csv'),parse_dates=['date']); V=V[V.blend.isin(order)&(V.date>='2026-07-20')].copy()
V['valid']=V.date<=VISC_VALIDA_ATE; V['w']=wk(V.date)
v=V[['blend','w','date','visc_last','eta_slope','eta_int','valid']].rename(columns={'date':'d_visc'})
T=pd.read_csv(cpath('ts_runs.csv'),parse_dates=['date']); T=T[T.blend.isin(order)&(T.date>='2026-07-20')].copy()
T['ok']=ts_ok(T)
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


# ==================== correlações (todas as medidas juntas × resíduos do modelo mistura + semana) ====================
# Cada variável tem o resíduo do SEU modelo aditivo (ajustado a todas as semanas válidas dela); depois se correlacionam os
# pares nas semanas em que as duas existem. O T50 (corridas normais) entra pela semana da corrida (média se houver duas).

W=pd.read_csv(cpath('weekly_merged.csv'))
tgw=pd.read_csv(cpath('tg_main.csv'),parse_dates=['date']); tgw=tgw[~tgw['shift']].assign(w=lambda d: wk(d.date))
W=W.merge(tgw.groupby(['blend','w'],as_index=False).T50.mean(),on=['blend','w'],how='left')
CORR_VARS={'eta':('Viscosidade','eta_slope',W.valid==True),'ts':('Tensão','ts',W.ok==True),'co':('C=O','A_CO',W.pct>=0),
           'a450':('$A_{450}$','A450',W.pct>=0),'t50':('$T_{50}$','T50',W.pct>=0)}
Wc=W[['blend','w']].copy()
for k,(_,v,cond) in CORR_VARS.items(): Wc[k]=W[v].where(cond)
Rc=pd.DataFrame({k:smf.ols(f'{k} ~ C(blend)+C(w)',Wc.dropna(subset=[k])).fit().resid for k in CORR_VARS}).reindex(Wc.index)
pares=[]; ks=list(CORR_VARS)
for i,a in enumerate(ks):
    for b in ks[i+1:]:
        d=Wc.dropna(subset=[a,b]); r=stats.pearsonr(d[a],d[b]); rr=stats.pearsonr(Rc.loc[d.index,a],Rc.loc[d.index,b])
        pares.append(dict(a=a,b=b,n=len(d),r=r[0],p=r[1],r_res=rr[0],p_res=rr[1]))
CORR=pd.DataFrame(pares); CORR.to_csv(cpath('correlacoes.csv'),index=False)
pd.concat([Wc,Rc.add_suffix('_res')],axis=1).to_csv(cpath('correlacoes_residuos.csv'),index=False)
n_tip=int(CORR.n.median()); tcrit=stats.t.ppf(0.975,n_tip-2); CORR_RCRIT=tcrit/np.sqrt(n_tip-2+tcrit**2)
print('\nCorrelações (bruta × residual):'); print(CORR.round(3).to_string())
print('|r| crítico (p = 0,05) para n = %d: %.3f'%(n_tip,CORR_RCRIT))


# ==================== conferência com a planilha extraída ====================

# A planilha foi gerada com TS_EXCLUIDAS=[]; as linhas de tensão superficial só podem bater com ela nesse caso.
TS_LINHAS={'Tensão superficial (sem falhas grosseiras)','ts','Tensão superficial (mN/m)'}
def check(new,sheet,keys,cols,rtol=0.01,atol=1e-3):
    old=pd.read_excel(XLSX,sheet_name=sheet)
    j=old.merge(new,on=keys,how='outer',suffixes=('_xlsx','_novo'),indicator=True)
    bad=[]; pulo=0
    for _,r in j.iterrows():
        if TS_EXCLUIDAS and r[keys[0]] in TS_LINHAS: pulo+=1; continue
        if r['_merge']!='both': bad.append((tuple(r[k] for k in keys),'linha só em '+('xlsx' if r['_merge']=='left_only' else 'novo'))); continue
        for c in cols:
            a,b=r[c+'_xlsx'],r[c+'_novo']
            if pd.isna(a) and pd.isna(b): continue
            if not np.isclose(a,b,rtol=rtol,atol=atol): bad.append((tuple(r[k] for k in keys),f'{c}: xlsx {a:.4g} × novo {b:.4g}'))
    print(f'\n[conferência] {sheet}: '+('ok' if not bad else f'{len(bad)} divergência(s)')+
          (f' (sem as {pulo} linhas de tensão: a planilha mantém as leituras de TS_EXCLUIDAS)' if pulo else ''))
    for k,msg in bad: print('   ',k,msg)
check(pd.read_csv(cpath('variance_decomp.csv')),'decomposicao',['var'],['n','comp','date','resid','MDC','span_over_MDC'])
check(pd.read_csv(cpath('performance.csv')),'desempenho',['var'],['n_datas','s_rep','MDC','sens_por_pctB','minB','faixa_B0_B100'])
check(pd.read_csv(cpath('trends_mdc.csv')),'tendencias_MDC',['tecnica','blend'],['n','delta','lo','hi','delta_MDC','maxabsCI_MDC','MK_p'])


# ==================== dados das figuras ====================
# Cada figura do texto é src/figuras/<nome>.tex (o mesmo nome do \label{fig:<nome>}), desenhada pelo pgfplots a partir dos
# CSVs src/figuras/dados/<nome>_*.csv gravados aqui (datas AAAA-MM-DD; uma linha "nan" separa curvas). Os números escritos
# dentro das figuras vão para src/figuras/dados/valores.tex (\bxval{<nome>/...}). Tamanhos de eixo (cm) citados abaixo devem
# bater com os dos .tex: servem para reduzir o número de pontos das curvas sem mudar o desenho.

DADOS=os.path.join(OUT,'dados'); os.makedirs(DADOS,exist_ok=True)
for f in glob.glob(os.path.join(DADOS,'*.csv')): os.remove(f)   # não sobra CSV de figura removida
VAL={}; RES={}   # VAL → valores.tex; RES → resultados usados na conferência do texto (fim do script)
def grava(df,name):
    df.to_csv(os.path.join(DADOS,name),index=False,float_format='%.5g',na_rep='nan',date_format='%Y-%m-%d'); print('dados',name,len(df))
def val(k,v,nd): VAL[k]=f'{v:.{nd}f}'.replace('.','{,}').replace('-','\\ensuremath{-}')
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
srt=lambda df: df.assign(_o=df.mistura.map({b:i for i,b in enumerate(order)})).sort_values(['_o']+[c for c in ('data','semana') if c in df],kind='stable').drop(columns='_o')
W=pd.read_csv(cpath('weekly_merged.csv'),parse_dates=['d_visc','d_ts','d_ir','d_uv'])
TGm=pd.read_csv(cpath('tg_main.csv'),parse_dates=['date'])
TGn=TGm[~TGm['shift']].rename(columns={'T50':'T50_tg'})
Vr=pd.read_csv(cpath('visc_runs.csv'),parse_dates=['date']); Vr=Vr[Vr.blend.isin(order)].copy()
Tr=pd.read_csv(cpath('ts_runs.csv'),parse_dates=['date']); Tr=Tr[Tr.blend.isin(order)].copy(); Tr['ok']=ts_ok(Tr)
Fi=pd.read_pickle(cpath('ir_feat.pkl')); Fi=Fi[Fi.blend.isin(order)]
Ue=pd.read_csv(cpath('uv_feat.csv'),parse_dates=['date'])

# ---------- eventos: data em que começou cada mudança no funcionamento dos instrumentos (fig:linha-tempo e fig:artefatos)
a=Ue[Ue.blend!='B0'].pivot(index='date',columns='blend',values='A450')
fixo=Tr.assign(f=(Tr.T_min==40)&(Tr.T_max==40)).groupby('date').f.all()
fixo_ate_o_fim=fixo.astype(int)[::-1].cummin()[::-1].astype(bool)
EV={'tg':TGm[TGm['shift']].date.min(),                 # 1: primeira curva de TG deslocada
    'uv':(a/a.shift()).median(axis=1).idxmin(),        # 2: maior queda simultânea da A450 (mediana de B10–B100) entre datas seguidas
    'ftir':Fi[Fi.res==4].date.min(),                   # 3: primeira data com resolução de 4 cm-1
    'visc':Vr[Vr.date>VISC_VALIDA_ATE].date.min(),     # 4: primeira corrida com offset de torque
    'ts':fixo_ate_o_fim[fixo_ate_o_fim].index.min()}   # 5: daí em diante, toda leitura de T do tensiômetro é 40,00 °C
for k,d in EV.items(): VAL[f'evento/{k}']=pd.Timestamp(d).strftime('%Y-%m-%d')
print('\neventos:',{k:pd.Timestamp(d).strftime('%d/%m') for k,d in EV.items()}); RES['eventos']=EV

# ---------- fig:linha-tempo (Parte experimental): linha 0 = TG, 1 = UV-Vis, 2 = FTIR, 3 = tensão, 4 = viscosidade
# estado de cada data: todas as corridas válidas, parte delas com falha ou todas com falha
estado=lambda ok: 'valida' if ok.all() else ('falha' if not ok.any() else 'parcial')
L=[dict(linha=0,data=d,estado=estado(~g['shift'])) for d,g in TGm.groupby('date')]
L+=[dict(linha=1,data=d,estado='valida') for d in sorted(Ue.date.unique())]
L+=[dict(linha=2,data=d,estado='valida') for d in sorted(Fi.date.unique())]
L+=[dict(linha=3,data=d,estado=estado(g.ok)) for d,g in Tr.groupby('date')]
L+=[dict(linha=4,data=d,estado=estado(g.date<=VISC_VALIDA_ATE)) for d,g in Vr.groupby('date')]
grava(pd.DataFrame(L),'linha-tempo_datas.csv')

# ---------- fig:composicao: média e desvio-padrão entre semanas por mistura, e o ajuste de cada painel
sp=[('a','eta_slope',W.valid==True,'log'),('b','ts',W.ok==True,'lin'),('c','A_CO',W.pct>=0,'quad'),('d','A450',W.pct>=0,'lin'),('e','T50_tg',None,'lin')]
med=[]; aj=[]; x=np.linspace(0,100,51); RES['composicao']={}
print('\nfig:composicao (média por mistura):')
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
    print('      %s R² = %.3f'%(model,r2)); aj.append(pd.DataFrame(dict(painel=p,x=x,y=y))); val(f'composicao/{p}/r2',r2,3)
    RES['composicao'][v]=dict(medias=g['mean'],dp=g['std'],r2=r2,n=d.groupby('pct').size())
grava(pd.concat(med),'composicao_medias.csv'); grava(pd.concat(aj),'composicao_ajustes.csv')

# ---------- fig:ftir-pca: espectros médios e PCA dos 98 espectros de ATR ((a) 14,0 × 3,9 cm; (c) 6,1 × 3,4 cm)
F=pd.read_pickle(cpath('ir_feat.pkl')); X=np.load(cpath('ir_X.npy')); grid=np.load(cpath('ir_grid.npy')); F['idx']=range(len(F))
A=F[F.atr_ok&F.blend.isin(order)]
m=(grid>=650)&(grid<=3100); Ym=np.array([X[A[A.blend==b].idx].mean(0)[m] for b in order]); k=reduz(grid[m],Ym,14.0/2450,3.9/0.335)
grava(pd.DataFrame({'nu':grid[m][k],**{b:Ym[j][k] for j,b in enumerate(order)}}),'ftir-pca_espectros.csv')
MIR=((grid>=700)&(grid<=1800))|((grid>=2800)&(grid<=3050)); MOFF=(grid>=1850)&(grid<=1950)   # regiões da PCA; linha de base
Y=X[A.idx][:,MIR]-X[A.idx][:,MOFF].mean(1)[:,None]; Yc=Y-Y.mean(0)
U_,s_,Vt=np.linalg.svd(Yc,full_matrices=False); ev=s_**2/np.sum(s_**2); Tsc=U_*s_
if np.corrcoef(Tsc[:,0],A.pct)[0,1]<0: Tsc[:,0]*=-1; Vt[0]*=-1
grava(pd.DataFrame(dict(mistura=A.blend.values,pc1=Tsc[:,0],pc2=Tsc[:,1])),'ftir-pca_escores.csv')
Er=pd.DataFrame(dict(mistura=A.blend.values,pc1=Tsc[:,0],pc2=Tsc[:,1])).groupby('mistura',sort=False).agg(pc1=('pc1','mean'),pc2=('pc2','max'))
grava(Er.reindex(order).reset_index().assign(pc2=Er.pc2.max()+0.07*(np.arange(len(order))%2)),'ftir-pca_rotulos.csv')   # (b): nome de cada mistura acima do seu grupo, em duas alturas alternadas
gg=grid[MIR]; br_=np.where(np.diff(gg)>1)[0][0]+1; cur=[]
for seg in [slice(0,br_),slice(br_,None)]:
    k=reduz(gg[seg],Vt[:2,seg],6.1/2350,3.4/0.21); cur.append(pd.DataFrame(dict(nu=gg[seg][k],pc1=Vt[0][seg][k],pc2=Vt[1][seg][k])))
grava(curvas(cur),'ftir-pca_pesos.csv'); val('ftir-pca/pc1',ev[0]*100,1); val('ftir-pca/pc2',ev[1]*100,1)
wA=(A.date-pd.Timestamp('2026-07-22')).dt.days/7
RES['ftir-pca']=dict(n=len(A),ev=ev,r_pct=[np.corrcoef(Tsc[:,j],A.pct)[0,1] for j in range(2)],r_sem=[np.corrcoef(Tsc[:,j],wA)[0,1] for j in range(2)])
print('fig:ftir-pca: %d espectros; PC1 r com %%B: %.3f; EV'%(len(A),RES['ftir-pca']['r_pct'][0]),(ev[:3]*100).round(2))
# Sem a composição (texto, 4.6.1): cada espectro menos o espectro médio da sua mistura; um sinal de tempo pequeno, escondido
# atrás dos 97 % da composição, apareceria em algum dos primeiros componentes desta PCA.
Ys=Y-pd.DataFrame(Y).groupby(A.blend.values).transform('mean').values
u_s,s_s,Vt_s=np.linalg.svd(Ys-Ys.mean(0),full_matrices=False); ev_s=s_s**2/np.sum(s_s**2); sc_s=u_s*s_s
for j in range(3):
    if np.corrcoef(sc_s[:,j],wA)[0,1]<0: sc_s[:,j]*=-1; Vt_s[j]*=-1           # sinal arbitrário: escore cresce com o tempo
RES['ftir-pca-sem-comp']=dict(ev=ev_s[:3],r_sem=[np.corrcoef(sc_s[:,j],wA)[0,1] for j in range(3)],
    nu_pc2=grid[MIR][np.argmax(np.abs(Vt_s[1]))],r_pc2_mistura={b:np.corrcoef(sc_s[(A.blend==b).values,1],wA[A.blend==b])[0,1] for b in order})
print('PCA do FTIR sem a composição: EV',(ev_s[:3]*100).round(1),'r(PC, semana)',np.round(RES['ftir-pca-sem-comp']['r_sem'],2),
      '; PC2: maior peso em %.0f cm-1; r com a semana por mistura'%RES['ftir-pca-sem-comp']['nu_pc2'],
      {b:round(x,2) for b,x in RES['ftir-pca-sem-comp']['r_pc2_mistura'].items()})

# ---------- fig:mdc: desvio de cada medida em relação à média das três primeiras datas, em unidades de MDC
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
grava(pd.concat(L),'mdc_series.csv')

# ---------- fig:variancia (as chaves são as coordenadas y do .tex)
D=pd.read_csv(cpath('variance_decomp.csv'))
chaves={'Viscosidade (planilha: ponto 330 s-1), todas as datas':'visc-planilha','Viscosidade ponto 330 s-1, até 17/09':'visc-ponto',
 'Viscosidade newtoniana (inclinação), até 17/09':'visc-newt','Tensão superficial (sem falhas grosseiras)':'ts','FTIR área C=O (ATR)':'ftir-co',
 'FTIR ombro C=O A1715/A1742':'ftir-ombro','UV-Vis A450 (carotenoides)':'uv-a450','UV-Vis razão A450/A400':'uv-razao',
 'TG T50, corridas normais':'tg-normais','TG T50, todas as corridas':'tg-todas'}
D=D.set_index('var').loc[list(chaves)].reset_index()
grava(pd.DataFrame(dict(chave=D['var'].map(chaves),comp=D.comp,dia=D.date,residuo=D.resid,amplitude=D.span_over_MDC)),'variancia.csv')

# ---------- fig:artefatos ((b): eixo de 21 a 29,5 mN/m; leituras acima do topo ficam presas na borda, com o valor escrito)
grava(srt(Vr.rename(columns={'blend':'mistura','date':'data'}))[['mistura','data','eta_int']],'artefatos_tau0.csv')       # (a)
t=Tr[Tr.blend.isin(['B0','B100'])].sort_values(['date','time'])
grava(srt(t[t.ok].rename(columns={'blend':'mistura','date':'data','mean':'ts'}))[['mistura','data','ts']],'artefatos_ts.csv')  # (b)
grava(srt(t[t.ok].groupby('blend',as_index=False).last().rename(columns={'blend':'mistura','date':'data','mean':'ts'}))[['mistura','data','ts']],
      'artefatos_ts_rotulos.csv')   # último ponto válido de cada série, onde vai o nome da mistura
x=t[~t.ok]; TS_TOPO=29.2
grava(pd.DataFrame(dict(mistura=x.blend,data=x.date,y=x['mean'].clip(upper=TS_TOPO),
                        rotulo=[f'{v:.0f}' if v>TS_TOPO else '' for v in x['mean']])),'artefatos_ts_excluidas.csv')
grava(Tr.groupby('date',as_index=False)['T'].mean().rename(columns={'date':'data'}),'artefatos_ts_temp.csv')
L=[]
for b in order[1:]:                                                                                                         # (c)
    s=Ue[Ue.blend==b].sort_values('date'); L.append(pd.DataFrame(dict(mistura=b,data=s.date,r=s.A450/s.A450.iloc[:4].mean())))
A450r=pd.concat(L); grava(A450r,'artefatos_a450.csv'); RES['a450_rel']=A450r
grava(srt(TGm.rename(columns={'blend':'mistura','date':'data'}).assign(classe=lambda d: np.where(d['shift'],'deslocada','normal')))
      [['mistura','data','T50','classe']],'artefatos_t50.csv')                                                            # (d)

# ---------- fig:correlacao: (a) e (b) viscosidade × tensão, brutas e resíduos; (c) todos os pares (seção "correlações")
Cr=pd.read_csv(cpath('correlacoes_residuos.csv')).rename(columns={'blend':'mistura'}).dropna(subset=['eta','ts'])
grava(srt(Cr[['mistura','eta','ts','eta_res','ts_res']]),'correlacao_pontos.csv')
l=stats.linregress(Cr.eta,Cr.ts); xr=np.array([Cr.eta.min(),Cr.eta.max()])
grava(pd.DataFrame(dict(eta=xr,ts=l.intercept+l.slope*xr)),'correlacao_reta.csv')   # (a): reta de regressão do conjunto
grava(CORR.assign(par=CORR.a+'-'+CORR.b)[['par','r','r_res']],'correlacao_pares.csv')
p0=CORR[(CORR.a=='eta')&(CORR.b=='ts')].iloc[0]
val('correlacao/r',p0.r,2); VAL['correlacao/n']=str(int(p0.n)); val('correlacao/rres',p0.r_res,2); val('correlacao/pres',p0.p_res,2)
val('correlacao/rcrit',CORR_RCRIT,2); VAL['correlacao/rcrit-num']=f'{CORR_RCRIT:.4f}'   # o -num vai em coordenadas

# ---------- fig:pca-marcadores: PCA dos marcadores escalares de B10–B100, cada um padronizado dentro da sua mistura
# (só as semanas com os cinco marcadores; o B0 não tem os marcadores de éster e de carotenoides)
cols=['ts','r1715','u3008','A450','r450_400']
d=W[W.pct>0].copy(); d['ts']=d.ts.where(d.ok==True); d=d.dropna(subset=cols)
Z=d.groupby('blend')[cols].transform(lambda x:(x-x.mean())/x.std())
U_,s_,Vt=np.linalg.svd(Z.values-Z.values.mean(0),full_matrices=False); ev=s_**2/np.sum(s_**2); Tsc=U_*s_
if np.corrcoef(Tsc[:,0],d.w)[0,1]<0: Tsc[:,0]*=-1; Vt[0]*=-1          # sinal do PC1: cresce com o tempo
if Vt[1][np.argmax(np.abs(Vt[1]))]>0: Tsc[:,1]*=-1; Vt[1]*=-1         # sinal do PC2 (arbitrário): maior peso em módulo negativo
grava(srt(pd.DataFrame(dict(mistura=d.blend.values,semana=d.w.values,pc1=Tsc[:,0]))),'pca-marcadores_escores.csv')
rot={'ts':'Tensão','r1715':'$A_{1715}/A_{1742}$','u3008':r'\ce{=C-H} 3008','A450':'$A_{450}$','r450_400':'$A_{450}/A_{400}$'}
anc=['north' if abs(b_)>abs(a_) and b_<0 else 'south' if abs(b_)>abs(a_) else 'west' if a_>0 else 'east' for a_,b_ in zip(Vt[0],Vt[1])]
grava(pd.DataFrame(dict(marcador=cols,rotulo=[rot[c] for c in cols],ancora=anc,pc1=Vt[0],pc2=Vt[1])),'pca-marcadores_pesos.csv')   # ancora: lado do rótulo na ponta da seta
rpm=np.corrcoef(Tsc[:,0],d.w)[0,1]
val('pca-marcadores/pc1',ev[0]*100,1); val('pca-marcadores/pc2',ev[1]*100,1); val('pca-marcadores/r',rpm,2); VAL['pca-marcadores/n']=str(len(d))
RES['pca-marcadores']=dict(n=len(d),ev=ev,r=rpm,pesos=pd.DataFrame(dict(pc1=Vt[0],pc2=Vt[1]),index=cols),
    r_mistura={b:np.corrcoef(Tsc[(d.blend==b).values,0],d.w[d.blend==b])[0,1] for b in order[1:]},r_pc2=np.corrcoef(Tsc[:,1],d.w)[0,1])
print('\nfig:pca-marcadores: n=%d EV'%len(d),(ev*100).round(1),'r(PC1, semana)=%.3f'%rpm,'\n',RES['pca-marcadores']['pesos'].round(2).T.to_string())
# Mesma PCA com os degraus instrumentais conhecidos retirados (texto, 4.6.3): sem a A450 (degrau de volume de 04/09; a razão
# A450/A400 não depende do volume), ombro C=O centrado dentro de cada resolução (troca de 2 para 4 cm-1 em 23/09) e tensão só
# antes de 29/09 (sensor travado). Duas versões: (a) os quatro marcadores, só nas semanas antes de 29/09; (b) sem a tensão,
# em todas as semanas. Para cada uma: r(PC1, semana) e a inclinação de Theil–Sen do PC1 por mistura, comparada com o teor.
def pca_corrigida(cols_,ate=None):
    q=W[W.pct>0].copy(); q['ts']=q.ts.where(q.ok==True)
    q['r1715']=q.r1715-q.groupby(['blend','res']).r1715.transform('mean')
    if ate is not None: q=q[q.d_ts<ate]
    q=q.dropna(subset=cols_); Zc=q.groupby('blend')[cols_].transform(lambda x:(x-x.mean())/x.std())
    u_,s_,vt_=np.linalg.svd(Zc.values-Zc.values.mean(0),full_matrices=False); sc=u_[:,0]*s_[0]
    if np.corrcoef(sc,q.w)[0,1]<0: sc=-sc; vt_[0]*=-1
    incl={b:stats.theilslopes(sc[(q.blend==b).values],q.w[q.blend==b])[0] for b in order[1:]}
    pct=[int(b[1:]) for b in incl]
    return dict(n=len(q),ev1=(s_[0]**2/np.sum(s_**2)),r=np.corrcoef(sc,q.w)[0,1],pesos=dict(zip(cols_,vt_[0])),incl=incl,
                r_incl_teor=stats.spearmanr(pct,list(incl.values()))[0])
RES['pca-marcadores-corr']={'a':pca_corrigida(['ts','r1715','u3008','r450_400'],ate='2026-09-29'),'b':pca_corrigida(['r1715','u3008','r450_400'])}
for k_,v_ in RES['pca-marcadores-corr'].items():
    print(f'PCA dos marcadores corrigida ({k_}): n={v_["n"]} PC1 {100*v_["ev1"]:.1f}% r(PC1, semana)={v_["r"]:.2f}; pesos',
          {c:round(x,2) for c,x in v_['pesos'].items()},'; inclinação por mistura',{b:round(x,3) for b,x in v_['incl'].items()},
          '; Spearman(inclinação, teor)=%.2f'%v_['r_incl_teor'])

# ---------- fig:pca-integrada e tab:pca-integrada: a abordagem original do projeto, refeita a partir dos dados brutos
# Para cada mistura: PCA de cada técnica ao longo das datas → PC1 e PC2 por semana; mais viscosidade (ponto a 330 s-1, a
# leitura da planilha original, todas as datas) e tensão superficial; só as semanas com as seis técnicas; variáveis
# padronizadas dentro da mistura; PCA; K-means com K de 2 a 5 sobre os PCs que somam 90% da variância (K escolhido pela
# silhueta média: o menor K a menos de 0,10 da melhor silhueta). Escolhas de cada técnica:
#   ATR e HATR: um espectro por acessório, mistura e data (sem as exportações "_1"; os 2 espectros "ATR" de 18/09 medidos no
#               HATR contam como HATR); regiões e linha de base da fig:ftir-pca; centrados na média da mistura
#   TG: todas as corridas (normais e deslocadas), massa (%) entre 40 e 400 °C a cada 1 °C
#   UV-Vis: espectro do poço menos o branco, de 360 a 600 nm (abaixo disso a microplaca satura), a partir de 20/07
#   sinal de cada PC por técnica: o maior peso em módulo positivo (o sinal é arbitrário)
from sklearn.cluster import KMeans
from sklearn.metrics import silhouette_score
PCAI_K=range(2,6); PCAI_TOL=0.10; PCAI_SEED=0
Fp=F[~F.key.str.endswith('_1')&F.blend.isin(order)].assign(acc=lambda q: np.where(q.mcell=='IRIS / Diamond','ATR','HATR'))
Fp=Fp.sort_values('time').groupby(['blend','acc','date']).last().reset_index()
CV=pickle.load(open(cpath('tg_curves.pkl'),'rb')); TGRID=np.arange(40,400.1,1.0)
Ul=pd.read_csv(cpath('uv_long.csv'),parse_dates=['date']); Ul=Ul[Ul.wl.between(360,600)&(Ul.date>='2026-07-20')]
Ubr=Ul[Ul.well=='Branco'].set_index(['date','wl']).A
def pcs_tecnica(datas,Y,tag):
    Yc=Y-Y.mean(0); u,s,vt=np.linalg.svd(Yc,full_matrices=False); sc=u[:,:2]*s[:2]
    for j in range(2):
        if vt[j][np.argmax(np.abs(vt[j]))]<0: sc[:,j]*=-1
    q=pd.DataFrame({tag+'1':sc[:,0],tag+'2':sc[:,1]}); q['w']=wk(pd.Series(datas)).values
    return q.groupby('w').mean()
rows=[]; esc=[]; hatr=[]
for b in order:
    partes=[]
    for acc in ['ATR','HATR']:
        q=Fp[(Fp.blend==b)&(Fp.acc==acc)].sort_values('date'); Y=X[q.idx.values][:,MIR]-X[q.idx.values][:,MOFF].mean(1)[:,None]
        partes.append(pcs_tecnica(q.date.values,Y,acc))
    q=TGm[TGm.blend==b].sort_values('date'); partes.append(pcs_tecnica(q.date.values,np.array([np.interp(TGRID,CV[k][0],CV[k][1]) for k in q.key]),'TG'))
    u=Ul[Ul.well==b]; u=u.assign(A=u.A.values-Ubr.reindex(pd.MultiIndex.from_frame(u[['date','wl']])).values)
    Pu=u.pivot_table(index='date',columns='wl',values='A'); partes.append(pcs_tecnica(Pu.index.values,Pu.values,'UV'))
    v=Vr[Vr.blend==b]; partes.append(pd.DataFrame({'visc':v.visc_last.values},index=wk(v.date).values).groupby(level=0).mean())
    t=Tr[(Tr.blend==b)&Tr.ok].sort_values(['date','rep']).groupby('date',as_index=False).last()
    partes.append(pd.DataFrame({'ts':t['mean'].values},index=wk(t.date).values).groupby(level=0).mean())
    D=pd.concat(partes,axis=1); D=D[D.index>=0]
    h=D[['HATR1','visc']].dropna(); h_=h[~h.index.isin([9,10])]   # sem as semanas 9 e 10 (salto do viscosímetro, 25/09)
    hatr.append(dict(mistura=b,n=len(h),r=np.corrcoef(h.HATR1,h.visc)[0,1],r_sem_9_10=np.corrcoef(h_.HATR1,h_.visc)[0,1]))
    D=D.dropna(); Z=(D-D.mean())/D.std()
    u_,s_,vt_=np.linalg.svd(Z.values,full_matrices=False); ev=s_**2/np.sum(s_**2); sc=u_*s_
    n90=int(np.searchsorted(np.cumsum(ev),0.90)+1); sck=sc[:,:n90]          # o K-means agrupa os PCs que somam 90% da variância
    sil={k:silhouette_score(sck,KMeans(k,n_init=50,random_state=PCAI_SEED).fit_predict(sck)) for k in PCAI_K if k<len(D)}
    K=min(k for k,v in sil.items() if v>=max(sil.values())-PCAI_TOL)
    g=KMeans(K,n_init=50,random_state=PCAI_SEED).fit_predict(sck)
    g=pd.Series(g).map({c:i for i,c in enumerate(pd.unique(g))}).values      # grupo 0 = o da primeira semana
    rows.append(dict(mistura=b,semanas=len(D),pc1=ev[0]*100,pc2=ev[1]*100,n90=n90,K=K,silhueta=sil[K],
                     r=np.corrcoef(sc[:,0],D.index)[0,1],grupos=[list(D.index[g==i]) for i in range(K)]))
    esc.append(pd.DataFrame(dict(mistura=b,semana=D.index,pc1=sc[:,0],pc2=sc[:,1],grupo=g)))
    val(f'pca-integrada/{b}/pc1',ev[0]*100,1); val(f'pca-integrada/{b}/pc2',ev[1]*100,1); VAL[f'pca-integrada/{b}/K']=str(K); val(f'pca-integrada/{b}/sil',sil[K],2)
PCAI=pd.DataFrame(rows); RES['pca-integrada']=PCAI; RES['hatr-visc']=pd.DataFrame(hatr)
grava(pd.concat(esc),'pca-integrada_escores.csv')
print('\nfig:pca-integrada:'); print(PCAI.round(2).to_string()); print('PC1 do HATR × viscosidade (330 s-1), por mistura:'); print(RES['hatr-visc'].round(2).to_string())

with open(os.path.join(DADOS,'valores.tex'),'w') as fh:
    fh.write('% Gerado por data/analise_dados_brutos/bx_pipeline_dados_brutos.py; não editar à mão.\n')
    for k,v in VAL.items(): fh.write(f'\\pgfkeyssetvalue{{/bx/{k}}}{{{v}}}\n')


# ==================== tabelas geradas (src/tabelas/) ====================
# tabularray (tblr) com as bibliotecas booktabs e siunitx, carregadas em src/includes/preamble.tex. As colunas numéricas
# são do tipo si (alinhadas pela vírgula); células que não são número vão entre {{{ }}}.

def nm(v,nd):   # número para coluna si: vírgula decimal e "-" (o siunitx compõe o sinal de menos)
    s=f'{v:.{nd}f}'
    if float(s)==0: s=s.lstrip('-')
    return s.replace('.',',')
def nm_p(p): return '<0,001' if p<0.001 else nm(p,3 if p<0.01 else 2)
TXT=lambda t: '{{{'+t+'}}}'
def tabela(nome,caption,label,spec,cabecalho,linhas,legenda):
    corpo=['% Gerado por data/analise_dados_brutos/bx_pipeline_dados_brutos.py; não editar à mão.',
           r'\begin{table}[htbp]',r'\centering',r'\caption{'+caption+'}',r'\label{'+label+'}',r'\small',
           r'\begin{tblr}{'+spec+'}',r'\toprule',cabecalho+r' \\',r'\midrule']+linhas+[
           r'\bottomrule',r'\end{tblr}',r'\legend{'+legenda+'}',r'\fontebx',r'\end{table}']
    with open(os.path.join(TAB,nome+'.tex'),'w') as fh: fh.write('\n'.join(corpo)+'\n')
    print('tabela',nome)
SI=lambda fmt: 'Q[c, si={table-format='+fmt+'}]'
CAB='row{1}={guard, halign=c, valign=m}, cell{1}{1}={halign=l}'

# tab:desempenho — performance.csv e, para a amplitude, variance_decomp.csv
P=pd.read_csv(cpath('performance.csv')).set_index('var'); D=pd.read_csv(cpath('variance_decomp.csv')).set_index('var')
spec=[('Viscosidade newtoniana, até 17/09 (cP)','eta_slope','Viscosidade newtoniana (inclinação), até 17/09',3,3,4,0),
      ('Tensão superficial (mN/m)','ts','Tensão superficial (sem falhas grosseiras)',2,2,3,0),
      (r'FTIR, área \ce{C=O} (ATR)','A_CO','FTIR área C=O (ATR)',3,3,3,1),
      (r'FTIR, ombro \ce{C=O} ($A_{1715}/A_{1742}$)','r1715','FTIR ombro C=O A1715/A1742',4,4,None,None),
      ('UV-Vis, $A_{450}$','A450','UV-Vis A450 (carotenoides)',3,3,3,1),
      ('UV-Vis, $A_{450}/A_{400}$','r450_400','UV-Vis razão A450/A400',4,4,None,None),
      (r'TG, $T_{50}$ sem corridas deslocadas (\unit{\degreeCelsius})','T50_tg','TG T50, corridas normais',1,1,2,0)]
lin=[]
for lab,v,dv,ns,nm_,nb,nB in spec:
    r=P.loc[v]; mb=TXT('---') if nB is None else (TXT('$>$100') if r.minB>100 else nm(r.minB,nB))
    lin.append(f'{lab} & {nm(r.s_rep,ns)} & {nm(r.MDC,nm_)} & '+(TXT('---') if nb is None else nm(r.sens_por_pctB,nb))+
               f' & {mb} & {nm(D.loc[dv,"span_over_MDC"],1)} \\\\')
tabela('tab_desempenho',
       'Desempenho de cada técnica: desvio-padrão residual entre semanas ($s$), mudança mínima detectável (MDC), sensibilidade ao teor ($b$) e menor diferença de teor distinguível',
       'tab:desempenho','width=\\linewidth, colspec={X[l] '+SI('1.4')+' '+SI('2.4')+' '+SI('1.4')+' '+SI('2.1')+' '+SI('2.1')+'}, '+CAB,
       r'Técnica e variável & $s$ & MDC & {$b$\\(por p.p.)} & {Menor diferença\\de teor (p.p.)} & {Amplitude\\em MDC}',lin,
       'As razões $A_{1715}/A_{1742}$ e $A_{450}/A_{400}$ medem a forma das bandas e não são usadas para quantificar o teor. Amplitude: diferença entre a maior e a menor média das misturas, dividida pela MDC.')

# tab:variacao — trends_mdc.csv
T=pd.read_csv(cpath('trends_mdc.csv'))
spec=[('Viscosidade newtoniana (cP), até 17/09','Viscosidade newtoniana, até 17/09 (cP)',3),('Tensão superficial (mN/m)','Tensão superficial (mN/m)',2),
      ('FTIR área C=O (ATR)',r'FTIR, área \ce{C=O} (ATR)',3),('FTIR ombro C=O A1715/A1742',r'FTIR, ombro \ce{C=O} ($A_{1715}/A_{1742}$)',4),
      ('UV-Vis A450','UV-Vis, $A_{450}$',3),('UV-Vis A450/A400','UV-Vis, $A_{450}/A_{400}$',3),
      ('TG T50 (°C), corridas normais',r'TG, $T_{50}$ sem corridas deslocadas (\unit{\degreeCelsius})',0)]
lin=[]
for tec,lab,nd in spec:
    lin.append(r'\SetCell[c=7]{l}\textit{'+lab+r'} & & & & & & \\')
    for _,r in T[T.tecnica==tec].iterrows():
        lin.append(f'\\quad {r.blend} & {int(r.n)} & {nm(r.delta,nd)} & [\\num{{{nm(r.lo,nd)}}}; \\num{{{nm(r.hi,nd)}}}] & {nm(r.delta_MDC,2)} & {nm(r.maxabsCI_MDC,1)} & {nm_p(r.MK_p)} \\\\')
tabela('tab_variacao','Variação de cada marcador no período de armazenamento','tab:variacao',
       'colspec={Q[l] Q[c] '+SI('-2.4')+' Q[c] '+SI('-1.2')+' '+SI('1.1')+' '+SI('<1.3')+'}, '+CAB,
       r'Mistura & $n$ & $\Delta$ & IC 95\,\% de $\Delta$ & $\Delta$/MDC & {Maior $|\Delta|$\\compatível (MDC)} & $p$ (MK)',lin,
       r'$n$: número de datas; $\Delta$: inclinação de Theil--Sen multiplicada pela duração da série; maior $|\Delta|$ compatível: maior valor absoluto do intervalo de confiança de $\Delta$, em MDC; $p$: teste de Mann--Kendall. As razões não são calculadas para o B0.')

# tab:pca-integrada — resultado da seção fig:pca-integrada
lin=[f'{r.mistura} & {r.semanas} & {nm(r.pc1,1)} & {nm(r.pc2,1)} & {r.n90} & {r.K} & {nm(r.silhueta,2)} & {nm(r.r,2)} \\\\' for r in PCAI.itertuples()]
tabela('tab_pca_integrada',
       'PCA integrada por mistura, na abordagem original do projeto: variância explicada, número de componentes para 90\\,\\%, agrupamento por \\textit{K-means} e correlação do PC1 com a semana',
       'tab:pca-integrada','colspec={Q[l] Q[c] '+SI('2.1')+' '+SI('2.1')+' Q[c] Q[c] '+SI('1.2')+' '+SI('-1.2')+'}, '+CAB,
       r'Mistura & Semanas & PC1 (\%) & PC2 (\%) & {PCs para\\90\,\%} & $K$ & Silhueta & {$r$(PC1,\\semana)}',lin,
       r'Variáveis de entrada: PC1 e PC2 das PCAs feitas por mistura com os espectros de ATR e de HATR (\qtyrange{700}{1800}{\cmi} e \qtyrange{2800}{3050}{\cmi}), as curvas de TG de todas as corridas (\qtyrange{40}{400}{\degreeCelsius}) e os espectros de UV-Vis (\qtyrange{360}{600}{\nano\metre}, descontado o branco), mais a viscosidade (ponto a \qty{330}{\psec}) e a tensão superficial, padronizadas dentro de cada mistura. Usadas só as semanas com as seis técnicas. \textit{K-means} sobre os componentes que somam \qty{90}{\percent} da variância, com $K$ escolhido pela silhueta média, preferindo o menor $K$ a menos de 0,10 da melhor silhueta. O sinal do PC1 é arbitrário em cada mistura.')


# ==================== conferência dos números do texto ====================
# Cada número citado no texto (resumo, abstract, capítulos 3 a 5) e nas tabelas escritas à mão (tab:inventario,
# tab:artefatos, tab:sintese), com o valor recalculado aqui a partir dos dados brutos. "texto" é o número como está escrito
# (vírgula decimal); o valor calculado é arredondado com as mesmas casas decimais. OK = iguais; DIVERGE = diferentes;
# VER = afirmação que não é um número único (faixa, padrão, versão anterior da análise) e precisa de leitura humana.
# Saída: data/analise_dados_brutos/conferencia_texto.csv (versionado) e, no terminal, só o que não está OK.

CONF=[]
def confere(onde,oque,texto,calc,nota=''):
    if isinstance(calc,pd.Timestamp):
        cs=calc.strftime('%d/%m'); ok=cs==texto
    elif texto.startswith('<'):
        lim=float(texto[1:].replace(',','.')); cs=f'{calc:.4f}'.replace('.',','); ok=calc<lim
    elif texto.startswith('>'):
        lim=float(texto[1:].replace(',','.')); cs=f'{calc:.1f}'.replace('.',','); ok=calc>lim
    else:
        nd=len(texto.split(',')[1]) if ',' in texto else 0
        cs=f'{calc:.{nd}f}'
        if float(cs)==0: cs=cs.lstrip('-')
        cs=cs.replace('.',','); ok=cs==texto.replace('−','-')
        cs=cs.replace('-','−')
    CONF.append(dict(onde=onde,oque=oque,texto=texto,calculado=cs,estado='OK' if ok else 'DIVERGE',nota=nota))
def ver(onde,oque,texto,calculado,nota='',ok=None):   # ok: resultado de uma comparação exata, quando houver
    CONF.append(dict(onde=onde,oque=oque,texto=texto,calculado=calculado,estado='VER' if ok is None else ('OK' if ok else 'DIVERGE'),nota=nota))
P=pd.read_csv(cpath('performance.csv')).set_index('var'); D=pd.read_csv(cpath('variance_decomp.csv')).set_index('var')
T=pd.read_csv(cpath('trends_mdc.csv')); Tx=pd.read_csv(cpath('trends_extra.csv'))
def tr(tec,b,c,tab=T): return tab[(tab.tecnica==tec)&(tab.blend==b)][c].iloc[0]
TV,TT,TC,TO,TA,TR,TG_='Viscosidade newtoniana (cP), até 17/09','Tensão superficial (mN/m)','FTIR área C=O (ATR)','FTIR ombro C=O A1715/A1742','UV-Vis A450','UV-Vis A450/A400','TG T50 (°C), corridas normais'
W=pd.read_csv(cpath('weekly_merged.csv'),parse_dates=['d_visc','d_ts','d_ir','d_uv'])
CMP=RES['composicao']; PM=RES['pca-marcadores']; FP=RES['ftir-pca']
Tall=pd.read_csv(cpath('ts_runs.csv'),parse_dates=['date']); TGa=pd.read_csv(cpath('tg_all.csv'),parse_dates=['date'])
dc=lambda a,b: CORR[(CORR.a==a)&(CORR.b==b)].iloc[0]

# calibração inversa do teor pela área C=O, deixando uma data de fora (mesmo cálculo da seção ir_pca)
Am=F[F.atr_ok&F.blend.isin(order)]; err=[]
for dte in Am.date.unique():
    tr_,te_=Am[Am.date!=dte],Am[Am.date==dte]; err+=list(np.polyval(np.polyfit(tr_.A_CO,tr_.pct,2),te_.A_CO)-te_.pct)
rmsep=np.sqrt(np.mean(np.square(err)))

# --- resumo, abstract e conclusões
confere('resumo; 4.2; 4.7','FTIR: menor diferença de teor distinguível (p.p.)','3,6',P.loc['A_CO','minB'])
confere('resumo; 4.1; 4.7; 5','FTIR: erro da calibração do teor, validação por data (p.p.)','1,8',rmsep)
confere('5','FTIR: menor diferença de teor ("cerca de")','4',P.loc['A_CO','minB'])
confere('resumo; 4.5; 5','r viscosidade × tensão, todas as misturas juntas','0,75',dc('eta','ts').r)
confere('4.5; 5','r viscosidade × tensão, resíduos','0,14',dc('eta','ts').r_res)
confere('resumo; 5; tab:sintese','tensão: menor diferença de teor distinguível (p.p., "cerca de")','70',P.loc['ts','minB'])

# --- capítulo 3
datas=pd.concat([Tr.date,Vr.date,TGm.date,Fi.date,Ue.date])
confere('3.2','primeira data de medição','07/07',datas.min()); confere('3.2','última data de medição','23/10',datas.max())
confere('3.2','última semana do período (semana 0 = 20/07)','13',W.w.max())
confere('tab:inventario','viscosidade: corridas das sete misturas','92',len(Vr))
confere('tab:inventario','tensão: medidas das sete misturas','92',len(Tr))
confere('tab:inventario','FTIR: espectros das sete misturas (sem exportações "_1")','194',(~Fi.key.str.endswith('_1')).sum())
confere('tab:inventario','UV-Vis: espectros das sete misturas','84',len(Ue))
confere('tab:inventario','TG: corridas das sete misturas','85',TGa.blend.isin(order).sum())
confere('3.3.1; tab:artefatos','viscosímetro: menor temperatura gravada (média da corrida, °C)','22',Vr.T_mean.min())
confere('3.3.1; tab:artefatos','viscosímetro: maior temperatura gravada (média da corrida, °C)','30',Vr.T_mean.max())
confere('3.3.5','TG: massa inicial média (mg)','18,5',TGm.w0.mean())
imp=Tall[Tall['mean']>100]['mean']
confere('3.5; 4.4; tab:artefatos','tensão: leituras impossíveis (> 100 mN/m)','4',len(imp))
confere('3.5; 4.4; tab:artefatos','tensão: menor leitura impossível (mN/m)','103',imp.min()); confere('3.5; 4.4; tab:artefatos','tensão: maior leitura impossível (mN/m)','106',imp.max())
tsv=lambda b,d: Tall[(Tall.blend==b)&(Tall.date==d)]['mean'].min()
confere('3.5','tensão baixa: B10 em 13/10 (mN/m)','14,99',tsv('B10','2026-10-13')); confere('3.5','tensão baixa: B40 em 22/10 (mN/m)','15,89',tsv('B40','2026-10-22'))
confere('3.5','tensão baixa: B100 em 05/10 (mN/m)','21,68',tsv('B100','2026-10-05'))
baixas=[('B10','2026-10-13'),('B40','2026-10-22'),('B100','2026-10-05')]
inc=[(b,d) for b,d in baixas if Tr[(Tr.blend==b)&(Tr.date==d)].ok.any()]
ver('3.5','tensão: as três leituras baixas foram excluídas','15,0; 15,9; 21,7 excluídas','incluída na análise: '+', '.join(f'{b} {d[8:]}/{d[5:7]}' for b,d in inc) if inc else 'as três excluídas',
    'regra do pipeline: faixa 20–32 mN/m mais a lista TS_EXCLUIDAS',ok=not inc)
confere('3.5','tensão: B0 em 05/10 (mN/m)','23,99',tsv('B0','2026-10-05'))
b0b100=Tall[Tall.blend.isin(['B0','B100'])&Tall['mean'].between(*TS_FAIXA)].groupby(['date','blend'])['mean'].mean().unstack().dropna()
abaixo=b0b100[b0b100.B100<b0b100.B0].index
ver('3.5','tensão: datas em que o B100 lê abaixo do B0','só 05/10',', '.join(d.strftime('%d/%m') for d in abaixo),ok=list(abaixo)==[pd.Timestamp('2026-10-05')])
confere('3.5; 4.1; 4.4; tab:artefatos','TG: corridas deslocadas','26',TGm['shift'].sum()); confere('3.5; 4.1; 4.4; tab:artefatos','TG: corridas das sete misturas no período','84',len(TGm))
confere('3.6; 4.1','PCA do FTIR: espectros','98',FP['n'])

# --- 4.1 composição
c=CMP['eta_slope']; confere('4.1','viscosidade média do B0 (cP)','2,45',c['medias'][0]); confere('4.1','viscosidade média do B100 (cP)','3,52',c['medias'][100]); confere('4.1','R² de ln(viscosidade) × teor','0,990',c['r2'])
c=CMP['ts']; mb=c['medias'].drop(100)
confere('4.1','tensão: menor média de B0 a B50 (mN/m)','24,2',mb.min()); confere('4.1','tensão: maior média de B0 a B50 (mN/m)','25,1',mb.max())
confere('4.1','tensão: menor DP entre semanas de B0 a B50 (mN/m)','0,3',c['dp'].drop(100).min()); confere('4.1','tensão: maior DP entre semanas de B0 a B50 (mN/m)','1,1',c['dp'].drop(100).max())
confere('4.1','tensão média do B100 (mN/m)','26,7',c['medias'][100]); confere('4.1','tensão média do B0 (mN/m)','24,9',c['medias'][0])
confere('4.1','tensão: R² linear','0,425',c['r2']); confere('4.1','tensão: % da variância explicada pela reta','42',100*c['r2'])
c=CMP['A_CO']; confere('4.1','área C=O média do B100','6,5',c['medias'][100]); confere('4.1','área C=O: R² quadrático','0,997',c['r2'])
c=CMP['A450']; confere('4.1','A450 média do B0','0,07',c['medias'][0]); confere('4.1','A450 média do B100','1,55',c['medias'][100]); confere('4.1','A450: R² linear','0,991',c['r2'])
c=CMP['T50_tg']; confere('4.1','T50 média do B0 (°C)','247',c['medias'][0]); confere('4.1','T50 média do B100 (°C)','320',c['medias'][100]); confere('4.1','T50: R² linear','0,853',c['r2'])
dT=TGm[TGm['shift']].dT50
confere('4.1; 4.4; tab:artefatos','TG: menor deslocamento da T50 (°C abaixo da referência)','25',-dT.max()); confere('4.1; 4.4; tab:artefatos','TG: maior deslocamento da T50 (°C)','94',-dT.min())
Ul_=pd.read_csv(cpath('uv_long.csv'),parse_dates=['date']); Ul_=Ul_[Ul_.wl.between(380,520)]
sb=(Ul_[Ul_.well=='B100'].groupby('wl').A.mean()-Ul_[Ul_.well=='Branco'].groupby('wl').A.mean()).dropna()
from scipy.signal import find_peaks
pk=sb.index[find_peaks(sb.values,prominence=0.01)[0]]
ver('4.1','UV-Vis: bandas do B100 (nm)','425; 452; 480','; '.join(f'{x:.0f}' for x in pk),'máximos locais do espectro médio do B100 menos o branco; OK se a até 3 nm',
    ok=len(pk)==3 and all(abs(a_-b_)<=3 for a_,b_ in zip(pk,[425,452,480])))
confere('4.1; 4.6','PCA do FTIR: variância do PC1 (%)','97,3',100*FP['ev'][0]); confere('4.1; 4.6','PCA do FTIR: r(PC1, teor)','0,997',FP['r_pct'][0])
confere('4.1; 4.6','PCA do FTIR: variância do PC2 (%)','1,5',100*FP['ev'][1]); confere('4.1','PCA do FTIR: r(PC2, teor)','−0,004',FP['r_pct'][1]); confere('4.1','PCA do FTIR: r(PC2, tempo)','−0,07',FP['r_sem'][1])

# --- 4.2 desempenho
dv=lambda k,c: D.loc[k,c]
confere('4.2','FTIR área C=O: % da variância da composição','99,8',dv('FTIR área C=O (ATR)','comp')); confere('4.2','UV-Vis A450: % da variância da composição','99,2',dv('UV-Vis A450 (carotenoides)','comp'))
confere('4.2; 4.7','UV-Vis A450: menor diferença de teor (p.p.)','5,5',P.loc['A450','minB'])
confere('4.2','viscosidade newtoniana: % da variância da composição','97',dv('Viscosidade newtoniana (inclinação), até 17/09','comp'))
confere('4.2; 4.7','viscosidade: MDC (cP)','0,13',P.loc['eta_slope','MDC']); confere('4.2; 4.7','viscosidade: menor diferença de teor (p.p.)','13',P.loc['eta_slope','minB'])
confere('4.2; 4.7','TG: menor diferença de teor (p.p.)','29',P.loc['T50_tg','minB']); confere('4.2; 4.7','TG: MDC (°C)','21',P.loc['T50_tg','MDC'])
confere('4.2','tensão: amplitude entre as médias das misturas (mN/m)','2,8',dv('Tensão superficial (sem falhas grosseiras)','span_B0_B100'))
confere('4.2; 4.7','tensão: MDC (mN/m)','1,6',P.loc['ts','MDC']); confere('4.2','tensão: % da variância no resíduo','20',dv('Tensão superficial (sem falhas grosseiras)','resid'))
confere('4.2','tensão: menor diferença de teor distinguível (p.p.)','70',P.loc['ts','minB']); confere('4.2','tensão: amplitude/MDC','1,8',dv('Tensão superficial (sem falhas grosseiras)','span_over_MDC'))
ver('4.2','tensão: B100 − B0 maior que a MDC ("basta para separar o B0 do B100")','sim','%.2f mN/m; MDC %.2f'%(P.loc['ts','faixa_B0_B100'],P.loc['ts','MDC']),ok=bool(P.loc['ts','faixa_B0_B100']>P.loc['ts','MDC']))
confere('4.2','viscosidade da planilha, todas as datas: % da variância do dia','25',dv('Viscosidade (planilha: ponto 330 s-1), todas as datas','date'))
confere('4.2','viscosidade no ponto, até 17/09: amplitude/MDC','8,3',dv('Viscosidade ponto 330 s-1, até 17/09','span_over_MDC'))
confere('4.2','viscosidade da planilha, todas as datas: amplitude/MDC','4,6',dv('Viscosidade (planilha: ponto 330 s-1), todas as datas','span_over_MDC'))
confere('4.2','viscosidade no ponto, até 17/09: % da variância do dia','0,4',dv('Viscosidade ponto 330 s-1, até 17/09','date'))
confere('4.2','TG sem deslocadas: % da composição','82',dv('TG T50, corridas normais','comp')); confere('4.2','TG com deslocadas: % da composição','35',dv('TG T50, todas as corridas','comp'))
confere('4.2','TG sem deslocadas: MDC (°C)','21',dv('TG T50, corridas normais','MDC')); confere('4.2','TG com deslocadas: MDC (°C)','65',dv('TG T50, todas as corridas','MDC'))
confere('4.2; 4.7','ombro C=O: MDC','0,0070',P.loc['r1715','MDC']); confere('4.2; 4.7','A450/A400: MDC','0,023',P.loc['r450_400','MDC'])
confere('4.7','área C=O: MDC','0,23',P.loc['A_CO','MDC']); confere('4.7','A450: MDC','0,082',P.loc['A450','MDC'])

# --- 4.3 envelhecimento
confere('4.3','viscosidade B100: Δ (cP)','−0,03',tr(TV,'B100','delta')); confere('4.3; 4.7','viscosidade B100: Δ/MDC','−0,2',tr(TV,'B100','delta_MDC'))
confere('4.3','viscosidade B100: p (MK)','0,90',tr(TV,'B100','MK_p')); confere('4.3','viscosidade B100: semanas da série','7',tr(TV,'B100','semanas'))
confere('4.3','viscosidade B100: maior |Δ| compatível (MDC)','2,4',tr(TV,'B100','maxabsCI_MDC'))
confere('4.3','tensão B100: queda (mN/m)','3,0',-tr(TT,'B100','delta')); confere('4.3; 4.6.3; 4.7','tensão B100: Δ/MDC','−1,9',tr(TT,'B100','delta_MDC')); confere('4.3','tensão B100: p (MK)','0,001',tr(TT,'B100','MK_p'))
confere('4.3','tensão B50: queda (mN/m)','2,3',-tr(TT,'B50','delta')); confere('4.3','tensão B50: Δ/MDC','−1,5',tr(TT,'B50','delta_MDC')); confere('4.3','tensão B50: p (MK)','<0,001',tr(TT,'B50','MK_p'))
confere('4.3','tensão B0: queda (mN/m)','1,3',-tr(TT,'B0','delta')); confere('4.3','tensão B0: Δ/MDC','−0,8',tr(TT,'B0','delta_MDC')); confere('4.3','tensão B0: p (MK)','0,11',tr(TT,'B0','MK_p'))
tsw=W[W.ok==True].pivot_table(index='w',columns='blend',values='ts'); dl=(tsw['B100']-tsw['B0']).dropna()
confere('4.3','tensão B100 − B0, semana a semana: p (MK)','0,18',stats.kendalltau(dl.index,dl.values).pvalue)
confere('4.3; 4.7','área C=O B100: Δ/MDC','−0,7',tr(TC,'B100','delta_MDC')); confere('4.3','área C=O B100: p (MK)','0,39',tr(TC,'B100','MK_p'))
confere('4.3','ombro C=O B50: p (MK)','0,002',tr(TO,'B50','MK_p')); confere('4.3','ombro C=O B100: p (MK)','0,001',tr(TO,'B100','MK_p'))
confere('4.3','ombro C=O B50: Δ','0,004',tr(TO,'B50','delta')); confere('4.3','ombro C=O B100: Δ','0,004',tr(TO,'B100','delta'))
A0=Am[Am.blend=='B100'].sort_values('date').r1715
confere('4.3','ombro C=O B100: Δ em % do valor inicial (média das 3 primeiras datas)','5',100*tr(TO,'B100','delta')/A0.iloc[:3].mean())
confere('4.3; 4.7','ombro C=O B100: Δ/MDC','0,6',tr(TO,'B100','delta_MDC'))
rel=Am.pivot(index='date',columns='blend',values='r1715'); rel=rel/rel.iloc[:3].mean()-1
confere('4.3','ombro C=O B20: última data acima do início (%)','4',100*rel['B20'].dropna().iloc[-1]); confere('4.3','ombro C=O B10: última data acima do início (%)','25',100*rel['B10'].dropna().iloc[-1])
confere('4.3','ombro C=O B100: menor valor das 3 últimas datas acima do início (%)','3',100*rel['B100'].dropna().iloc[-3:].min()); confere('4.3','ombro C=O B100: maior valor das 3 últimas datas (%)','5',100*rel['B100'].dropna().iloc[-3:].max())
dd=(rel['B100']-rel[['B10','B20','B30']].mean(axis=1)).dropna()
confere('4.3','ombro C=O: B100 − média de B10–B30 (relativos): p (MK)','0,33',stats.kendalltau(range(len(dd)),dd.values).pvalue)
s2=Am[(Am.blend=='B100')&(Am.res==2)].sort_values('date'); confere('4.3','ombro C=O B100, só a 2 cm-1: p (MK)','0,045',stats.kendalltau(s2.date.map(pd.Timestamp.toordinal),s2.r1715).pvalue)
outros=[(b,r_) for b in ['B10','B20','B30','B40','B50'] for r_ in (2,4) for s_ in [Am[(Am.blend==b)&(Am.res==r_)]] if stats.kendalltau(s_.date.map(pd.Timestamp.toordinal),s_.r1715).pvalue<0.05]
ver('4.3','ombro C=O: outras séries por resolução com p < 0,05','nenhuma',', '.join(f'{b} a {r_} cm-1' for b,r_ in outros) or 'nenhuma',ok=not outros)
TOH,TCIS,TTR='FTIR OH (3150–3650 cm-1)','FTIR =C–H cis (h3008/h2925)','FTIR trans C=C (968 cm-1)'
confere('4.3','O–H B100: Δ/MDC','0,4',tr(TOH,'B100','delta_MDC',Tx)); confere('4.3','O–H B100: p (MK)','0,13',tr(TOH,'B100','MK_p',Tx))
confere('4.3','=C–H cis B50: Δ/MDC','0,4',tr(TCIS,'B50','delta_MDC',Tx)); confere('4.3','=C–H cis B50: p (MK)','0,04',tr(TCIS,'B50','MK_p',Tx)); confere('4.3','=C–H cis B100: p (MK)','0,33',tr(TCIS,'B100','MK_p',Tx))
confere('4.3','C=C trans B100: Δ/MDC','0,7',tr(TTR,'B100','delta_MDC',Tx)); confere('4.3','C=C trans B100: p (MK)','0,03',tr(TTR,'B100','MK_p',Tx))
confere('4.3','A450 B100: Δ','−0,18',tr(TA,'B100','delta')); confere('4.3; 4.7','A450 B100: Δ/MDC','−2,1',tr(TA,'B100','delta_MDC')); confere('4.3','A450 B100: p (MK)','0,09',tr(TA,'B100','MK_p'))
confere('4.3','A450 B50: Δ','−0,09',tr(TA,'B50','delta')); confere('4.3','A450 B50: Δ/MDC','−1,1',tr(TA,'B50','delta_MDC')); confere('4.3','A450 B50: p (MK)','0,02',tr(TA,'B50','MK_p'))
a=Ue.pivot(index='date',columns='blend',values='A450'); deg=100*(1-a.loc['2026-09-04']/a.loc['2026-08-26'])
r4=100*(1-RES['a450_rel'].pivot(index='data',columns='mistura',values='r').loc['2026-09-04'])
B2=['B20','B30','B40','B50','B100']
confere('4.3; 4.4; tab:artefatos','A450 em 04/09: menor queda em B20–B100, em relação à média das 4 primeiras datas (%)','4',r4[B2].min(),
        'de 26/08 para 04/09: %.0f a %.0f%%'%(deg[B2].min(),deg[B2].max()))
confere('4.3; 4.4; tab:artefatos','idem: maior queda (%)','11',r4[B2].max())
confere('4.3; 4.6.3','A450 em 04/09: queda do B100 em relação ao início (%)','8',r4['B100']); confere('4.4','idem: B10 (%)','24',r4['B10'])
confere('4.3; 4.7','A450/A400 B100: Δ/MDC','0,0',tr(TR,'B100','delta_MDC')); confere('4.3','A450/A400 B100: p (MK)','1,0',tr(TR,'B100','MK_p'))
confere('4.3','B0: absorbância média em 400 nm','0,24',Ue[Ue.blend=='B0'].A400.mean()); confere('4.3','B0: absorbância média em 450 nm','0,07',Ue[Ue.blend=='B0'].A450.mean())
Mr=P.loc['r450_400','MDC']
for b,txt in [('B10','−3,2'),('B20','−1,8'),('B30','−1,2'),('B40','−1,7'),('B50','−0,8'),('B100','0'),('B0','−0,2')]:
    s_=W[W.blend==b].dropna(subset=['r450_400']).sort_values('w'); sl=stats.theilslopes(s_.r450_400,s_.w,0.95)[0]; p_=stats.kendalltau(s_.w,s_.r450_400).pvalue
    confere('4.3',f'A450/A400 {b}: Δ/MDC',txt,sl*(s_.w.max()-s_.w.min())/Mr)
    if b not in ('B100','B0'): confere('4.3',f'A450/A400 {b}: p (MK)','<0,001',p_)
confere('4.3','T50 B100: Δ (°C)','6',tr(TG_,'B100','delta')); confere('4.3','T50 B100: semanas da série','12',tr(TG_,'B100','semanas'))
confere('4.3; 4.7','T50 B100: Δ/MDC','0,3',tr(TG_,'B100','delta_MDC')); confere('4.3','T50 B100: IC 95% inferior (°C)','−17',tr(TG_,'B100','lo')); confere('4.3','T50 B100: IC 95% superior (°C)','36',tr(TG_,'B100','hi'))
confere('4.3; 4.7','T50 B100: p (MK)','0,56',tr(TG_,'B100','MK_p'))
for tec,txt,nome in [(TR,'0,3','A450/A400'),(TO,'0,8','ombro C=O'),(TG_,'1,7','T50'),(TC,'2,1','área C=O'),(TV,'2,4','viscosidade')]:
    confere('4.3',f'{nome} B100: maior |Δ| compatível (MDC)',txt,tr(tec,'B100','maxabsCI_MDC'))

# --- 4.4 erros sistemáticos
ok_=Vr[Vr.date<=VISC_VALIDA_ATE]; bad=Vr[Vr.date>VISC_VALIDA_ATE]
confere('4.4','τ0 até 17/09: menor (D cm-2)','−0,3',ok_.eta_int.min()); confere('4.4','τ0 até 17/09: maior (D cm-2)','0,6',ok_.eta_int.max())
d25=bad[bad.date==bad.date.min()]
confere('4.4','τ0 em 25/09: menor (D cm-2)','0,9',d25.eta_int.min()); confere('4.4','τ0 em 25/09: maior (D cm-2)','2,5',d25.eta_int.max())
confere('4.4; tab:artefatos','τ0 de 25/09 a 22/10: menor (D cm-2)','0,4',bad.eta_int.min()); confere('4.4; tab:artefatos','τ0 de 25/09 a 22/10: maior (D cm-2)','2,8',bad.eta_int.max())
confere('4.4','última corrida com offset','22/10',bad.date.max())
confere('4.4','R² da reta τ × γ̇ a partir de 25/09: menor valor','>0,996',bad.eta_r2.min())
vl=Vr.pivot(index='date',columns='blend',values='visc_last'); sal=100*(vl.loc['2026-09-25']/vl.loc['2026-09-17']-1)
confere('4.4; tab:artefatos; 5','leitura a 330 s-1, de 17/09 para 25/09: menor aumento (%)','11',sal.min()); confere('4.4; tab:artefatos; 5','idem: maior aumento (%)','29',sal.max())
confere('4.4','leitura a 330 s-1 do B0 em 17/09 (cP)','2,46',vl.loc['2026-09-17','B0']); confere('4.4','idem em 25/09 (cP)','3,04',vl.loc['2026-09-25','B0'])
confere('4.4','leitura a 330 s-1 do B100 em 17/09 (cP)','3,55',vl.loc['2026-09-17','B100']); confere('4.4','idem em 25/09 (cP)','4,07',vl.loc['2026-09-25','B100'])
confere('4.4','tensão baixa: B10 (mN/m)','15,0',tsv('B10','2026-10-13')); confere('4.4','tensão baixa: B40 (mN/m)','15,9',tsv('B40','2026-10-22')); confere('4.4','tensão baixa: B100 (mN/m)','21,7',tsv('B100','2026-10-05'))
confere('4.4; tab:artefatos','tensiômetro: início da temperatura fixa em 40,00 °C','29/09',pd.Timestamp(RES['eventos']['ts']))
Sp=pickle.load(open(cpath('ir_specs.pkl'),'rb')); hb=F[(F.cell=='HATR')&(F.blend=='B0')&~F.key.str.endswith('_1')]
neg=sorted({r_.date for _,r_ in hb.iterrows() for d_ in [Sp[r_.key]] if d_[(d_[:,0]>1650)&(d_[:,0]<1820),1].min()<-0.01})
confere('4.4; tab:artefatos','HATR: datas com banda C=O negativa no B0','4',len(neg))
confere('3.3.3; 4.4','FTIR: data da troca de resolução','23/09',pd.Timestamp(RES['eventos']['ftir']))
confere('4.4','A450: data do degrau simultâneo','04/09',pd.Timestamp(RES['eventos']['uv']))
confere('4.4','TG: primeira curva deslocada','13/08',pd.Timestamp(RES['eventos']['tg']))
b0=TGm[TGm.blend=='B0'].sort_values('date'); ver('4.4','TG: sequência do B0 a partir de 03/09','deslocado 03/09 e 10/09; normal 17/09 e 24/09; deslocado 01/10 e 08/10',
    '; '.join(f"{r_.date:%d/%m} {'deslocado' if r_['shift'] else 'normal'}" for _,r_ in b0[b0.date>='2026-09-01'].iterrows()),
    ok=list(b0[b0.date>='2026-09-01']['shift'])==[True,True,False,False,True,True])
N_,S_=TGm[~TGm['shift']],TGm[TGm['shift']]
confere('4.4','TG: massa inicial média, corridas normais (mg)','18,7',N_.w0.mean()); confere('4.4','TG: massa inicial média, corridas deslocadas (mg)','18,1',S_.w0.mean())
for v,txt in [('T10','37'),('T50','58'),('T90','60')]:
    confere('4.4',f'TG: {v} das deslocadas abaixo das normais (diferença das médias, °C)',txt,N_[v].mean()-S_[v].mean())
confere('4.4','TG: resíduo a 400 °C, corridas normais (%)','2,2',N_.res400.mean()); confere('4.4','TG: resíduo a 400 °C, corridas deslocadas (%)','0,5',S_.res400.mean())
confere('4.7','TG: % de corridas deslocadas','31',100*TGm['shift'].mean()); ver('5','TG: "quase um terço das corridas"','quase um terço','%.0f%%'%(100*TGm['shift'].mean()),ok=0.28<TGm['shift'].mean()<1/3)

# --- 4.5 correlações
confere('4.5','viscosidade × tensão: n','54',dc('eta','ts').n); confere('4.5; 5','viscosidade × tensão, resíduos: p','0,31',dc('eta','ts').p_res)
confere('4.5','menor r com as misturas juntas','0,56',CORR.r.min()); confere('4.5','maior r com as misturas juntas','0,99',CORR.r.max())
confere('4.5','maior |r| entre os resíduos','0,24',CORR.r_res.abs().max())
sig=CORR[CORR.p_res<0.05]; confere('4.5','pares residuais com p < 0,05','1',len(sig))
ver('4.5','o par residual com p < 0,05','C=O × A450',', '.join(f'{a_} × {b_}' for a_,b_ in zip(sig.a,sig.b)),ok=list(zip(sig.a,sig.b))==[('co','a450')])
confere('4.5','resíduos C=O × A450: r','−0,23',dc('co','a450').r_res); confere('4.5','resíduos C=O × A450: p','<0,05',dc('co','a450').p_res)
confere('fig:correlacao (legenda)','|r| crítico a 5%','0,27',CORR_RCRIT); confere('fig:correlacao (legenda)','número típico de pares (mediana)','52',CORR.n.median())
Xp=pd.concat([pd.read_excel(os.path.join(RAW,'VISCxTS','Corr_VISCxTS.xlsx'),sheet_name=b).iloc[:,:3].set_axis(['data','visc','ts'],axis=1).assign(blend=b) for b in order])
Xp=Xp[pd.to_datetime(Xp.data,errors='coerce').notna()].copy(); Xp['ord']=Xp.groupby('blend').cumcount()
confere('4.5','planilha original: medidas','84',len(Xp)); confere('4.5','planilha original: r com todas juntas','0,35',np.corrcoef(Xp.visc,Xp.ts)[0,1])
rin=Xp.groupby('blend').apply(lambda g: np.corrcoef(g.visc,g.ts)[0,1],include_groups=False)
confere('4.5','planilha: menor r dentro de uma mistura','−0,34',rin.min()); confere('4.5','planilha: maior r dentro de uma mistura','0,27',rin.max())
Zp=Xp.groupby('blend')[['visc','ts']].transform(lambda x:(x-x.mean())/x.std()); confere('4.5','planilha: r padronizando dentro da mistura','−0,03',np.corrcoef(Zp.visc,Zp.ts)[0,1])
rw=Xp.groupby('ord').apply(lambda g: np.corrcoef(g.visc,g.ts)[0,1],include_groups=False)
confere('4.5','planilha: menor r entre misturas nas 10 primeiras semanas','0,57',rw.iloc[:10].min()); confere('4.5','planilha: maior r entre misturas nas 10 primeiras semanas','0,97',rw.iloc[:10].max())
ver('4.5','planilha: r entre misturas nas duas últimas semanas ("cai")','cai','; '.join('%.2f'%x for x in rw.iloc[10:]),ok=bool((rw.iloc[10:]<rw.iloc[:10].min()).all()))
dn=W[(W.valid==True)&(W.ok==True)].dropna(subset=['eta_slope','ts'])
rn=dn.groupby('blend').apply(lambda g: np.corrcoef(g.eta_slope,g.ts)[0,1],include_groups=False)
confere('4.5','viscosidade newtoniana: menor r dentro de uma mistura (B30)','−0,58',rn.min()); confere('4.5','viscosidade newtoniana: maior r dentro de uma mistura (B100)','0,22',rn.max())
ver('4.5','viscosidade newtoniana: mistura com menor e maior r','B30; B100',f'{rn.idxmin()}; {rn.idxmax()}',ok=(rn.idxmin(),rn.idxmax())==('B30','B100'))
# só o efeito da mistura retirado: cada variável padronizada dentro da sua mistura, misturas juntas (conclusão)
Zn=dn.groupby('blend')[['eta_slope','ts']].transform(lambda x:(x-x.mean())/x.std()); r_mist=np.corrcoef(Zn.eta_slope,Zn.ts)[0,1]
print('\nviscosidade newtoniana × tensão, padronizadas dentro da mistura: r = %.3f (n = %d)'%(r_mist,len(Zn)))
confere('resumo; 4.5; 5','r viscosidade newtoniana × tensão, padronizadas dentro da mistura','−0,14',r_mist); confere('4.5','idem: n','54',len(Zn))
confere('4.5','viscosidade newtoniana: menor número de semanas por mistura','6',dn.groupby('blend').size().min()); confere('4.5','idem: maior','8',dn.groupby('blend').size().max())
rbw=dn.groupby('w').apply(lambda g: np.corrcoef(g.eta_slope,g.ts)[0,1] if len(g)>=5 else np.nan,include_groups=False).dropna()
confere('4.5','viscosidade newtoniana: menor r entre misturas numa semana','0,69',rbw.min()); confere('4.5','idem: maior','0,98',rbw.max())
hv=RES['hatr-visc']; h5=hv[hv.r.abs()>=0.5]
ver('4.5','r(PC1 do HATR, viscosidade a 330 s-1): misturas com |r| ≥ 0,5','cinco',', '.join(h5.mistura),ok=len(h5)==5,nota='sinal do PC1 escolhido pelo maior peso; é arbitrário')
confere('4.5','idem: menor r nessas cinco','−0,79',h5.r.min()); confere('4.5','idem: maior r','−0,50',h5.r.max())
confere('4.5','idem, sem as semanas 9 e 10: menor r','−0,40',h5.r_sem_9_10.min()); confere('4.5','idem: maior r','0,07',h5.r_sem_9_10.max())

# --- 4.6 PCA
FS=RES['ftir-pca-sem-comp']
confere('4.6.1','PCA do FTIR sem a composição: variância do PC1 (%)','88',100*FS['ev'][0]); confere('4.6.1','idem: r(PC1, semana)','0,07',FS['r_sem'][0])
confere('4.6.1','idem: variância do PC2 (%)','4,6',100*FS['ev'][1]); confere('4.6.1','idem: r(PC2, semana)','0,33',FS['r_sem'][1])
confere('4.6.1','idem: r(PC2, semana) no B0','0,53',FS['r_pc2_mistura']['B0']); confere('4.6.1','idem: no B100','−0,07',FS['r_pc2_mistura']['B100'])
ver('4.6.1','idem: maior peso do PC2 ("em torno de 2970 cm-1")','2970','%.0f'%FS['nu_pc2'],ok=abs(FS['nu_pc2']-2970)<=5)
Pi=RES['pca-integrada']
confere('4.6.2','PCA integrada: menor nº de semanas','6',Pi.semanas.min()); confere('4.6.2','idem: maior','9',Pi.semanas.max())
confere('4.6.2','PCA integrada: menor variância do PC1 (%)','28',Pi.pc1.min()); confere('4.6.2','PCA integrada: maior variância do PC1 (%)','40',Pi.pc1.max())
confere('4.6.2','PCA integrada: menor nº de PCs para 90%','4',Pi.n90.min()); confere('4.6.2','PCA integrada: maior nº de PCs para 90%','5',Pi.n90.max())
ver('4.6.2','PCA integrada: K escolhido','2 em todas as misturas',', '.join(f'{r_.mistura} {r_.K}' for r_ in Pi.itertuples()),ok=bool((Pi.K==2).all()))
confere('4.6.2','PCA integrada: menor silhueta','0,16',Pi.silhueta.min()); confere('4.6.2','PCA integrada: maior silhueta','0,34',Pi.silhueta.max())
gr=Pi.set_index('mistura').grupos
esperado={'B0':[[1,2,4,5,6,7,8],[11]],'B10':[[1,2,5,6,7,8,10,11],[4]],'B20':[[1,5,6,7,8],[10]],'B30':[[1,2,5,6],[7,8,10,11]],
          'B40':[[1,2],[6,7,10,11]],'B50':[[1,2,5],[6,7,8,10,11]],'B100':[[1,2,5,6,7,8],[10]]}
ver('4.6.2','PCA integrada: grupos por semana','B0: 11 isolada; B20 e B100: 10; B10: 4; B30, B40 e B50: iniciais × finais (B50: 1, 2, 5 × 6–11)',
    '; '.join(f'{b}: '+' × '.join(','.join(map(str,g)) for g in gr[b]) for b in order),ok=all(sorted(map(sorted,gr[b]))==sorted(esperado[b]) for b in order))
pi=Pi.set_index('mistura')
confere('4.6.2','silhueta do B0','0,34',pi.loc['B0','silhueta']); confere('4.6.2','silhueta do B100','0,33',pi.loc['B100','silhueta'])
confere('4.6.2','r(PC1, semana) do B0','0,57',pi.loc['B0','r']); confere('4.6.2','r(PC1, semana) do B100','−0,64',pi.loc['B100','r'])
iso={b:min(gr[b],key=len) for b in ['B0','B20','B100']}
ver('4.6.2','B0, B20 e B100: a semana isolada é a primeira depois de 25/09 e 29/09 (semanas 9 e 10)','sim',
    '; '.join(f'{b}: isolada {iso[b]}, demais até {max(max(g) for g in gr[b] if g!=iso[b])}' for b in iso),
    ok=all(len(iso[b])==1 and iso[b][0]>=10 and max(max(g) for g in gr[b] if g!=iso[b])<9 for b in iso))
confere('4.6.3','PCA dos marcadores: variância do PC1 (%)','45,3',100*PM['ev'][0]); confere('4.6.3','PCA dos marcadores: r(PC1, semana)','0,90',PM['r'])
confere('4.6.3','PCA dos marcadores: observações','61',PM['n'])
confere('4.6.3','PCA dos marcadores: menor r(PC1, semana) numa mistura','0,86',min(PM['r_mistura'].values())); confere('4.6.3','idem: maior','0,98',max(PM['r_mistura'].values()))
pw=PM['pesos']
confere('4.6.3','PCA dos marcadores: peso da A450 no PC1','−0,51',pw.loc['A450','pc1']); confere('4.6.3','peso da A450/A400 no PC1','−0,58',pw.loc['r450_400','pc1'])
confere('4.6.3','peso do ombro C=O no PC1','0,47',pw.loc['r1715','pc1']); confere('4.6.3','PCA dos marcadores: variância do PC2 (%)','21,9',100*PM['ev'][1])
confere('4.6.3','peso da tensão no PC2','−0,56',pw.loc['ts','pc2']); confere('4.6.3','peso da banda =C–H cis no PC2','−0,75',pw.loc['u3008','pc2'])
confere('4.6.3','r(PC2, semana) ("sem relação com o tempo")','0,0',PM['r_pc2'])
ver('4.6.3','"No B100, fora a A450 e a tensão, nenhuma dessas variações passa de 1 MDC"','< 1 MDC',
    'B100 em MDC: ombro %.2f; A450/A400 %.2f'%(tr(TO,'B100','delta_MDC'),tr(TR,'B100','delta_MDC')),
    ok=bool(abs(tr(TO,'B100','delta_MDC'))<1 and abs(tr(TR,'B100','delta_MDC'))<1))
PC=RES['pca-marcadores-corr']
confere('4.6.3','PCA dos marcadores corrigida, sem a tensão: r(PC1, semana)','0,72',PC['b']['r']); confere('4.6.3','idem: peso do ombro C=O no PC1','0,09',PC['b']['pesos']['r1715'])
confere('4.6.3','idem: Spearman entre a inclinação do PC1 de cada mistura e o teor','0,03',PC['b']['r_incl_teor'])
ver('4.6.3','idem: o PC1 avança menos no B100 que nas demais misturas','sim','; '.join(f'{b} {v_:.3f}' for b,v_ in PC['b']['incl'].items()),
    ok=min(PC['b']['incl'],key=PC['b']['incl'].get)=='B100')
ver('4.6.3','idem: o PC1 combina a queda de A450/A400 e a subida da banda cis','sim','pesos: '+', '.join(f'{c} {v_:.2f}' for c,v_ in PC['b']['pesos'].items()),
    ok=PC['b']['pesos']['r450_400']<-0.5 and PC['b']['pesos']['u3008']>0.5)
confere('4.6.3','PCA corrigida com a tensão, só antes de 29/09: r(PC1, semana)','0,29',PC['a']['r'])

CF=pd.DataFrame(CONF); CF.to_csv(os.path.join(HERE,'conferencia_texto.csv'),index=False)
print('\n[conferência do texto] %d itens: %s'%(len(CF),CF.estado.value_counts().to_dict()))
print(CF[CF.estado!='OK'].to_string(index=False))
