function R = analise_visc_ts(arquivo, modo, pastaSaida, B, bloco)
% ANALISE_VISC_TS PCA e correlacoes de medidas repetidas de misturas diesel/biodiesel.
% R = analise_visc_ts(arquivo,'ambos',pastaSaida,5000,3)
% modo: 'concentracao', 'tempo' ou 'ambos'. MATLAB R2020b+ e Statistics Toolbox.
% Cada aba Bxx representa uma amostra acompanhada ao longo das datas.
% Inferencia EXPLORATORIA: nao existem replicas independentes por mistura.
% Nenhum ponto discrepante e removido; a aba Global nao e usada.

if nargin < 1 || isempty(arquivo)
    [f,p] = uigetfile('*.xlsx','Selecione Corr_VISCxTS.xlsx');
    if isequal(f,0), error('Selecao cancelada.'); end
    arquivo = fullfile(p,f);
end
if nargin < 2 || isempty(modo), modo = 'ambos'; end
modo = validatestring(modo,{'concentracao','tempo','ambos'});
if nargin < 3 || isempty(pastaSaida)
    pastaSaida = fullfile(pwd,'resultados_visc_ts');
end
if nargin < 4 || isempty(B), B = 5000; end
if nargin < 5 || isempty(bloco), bloco = 3; end
validateattributes(B,{'numeric'},{'scalar','integer','>=',200});
validateattributes(bloco,{'numeric'},{'scalar','integer','>=',1});
assert(exist('pca','file')==2 && exist('corr','file')==2, ...
    'Instale Statistics and Machine Learning Toolbox.');
if ~isfolder(pastaSaida), mkdir(pastaSaida); end
estadoRng = rng; restaurarRng = onCleanup(@() rng(estadoRng));
rng(20261023,'twister');

%% 1. Importar somente abas de medidas, sem linhas r e sem duplicar Global.
abas = string(sheetnames(arquivo));
ok = ~cellfun(@isempty,regexp(cellstr(abas),'^B\d+$','once'));
abas = abas(ok);
assert(~isempty(abas),'Nenhuma aba B0, B10, ... encontrada.');
conc = str2double(extractAfter(abas,1));
[conc,ordem] = sort(conc); abas = abas(ordem);
D = table();
for k = 1:numel(abas)
    C = readcell(arquivo,'Sheet',abas(k));
    for j = 2:size(C,1)
        t = dataValida(C{j,1});
        v = numero(C{j,2}); s = numero(C{j,3});
        if ~isnat(t)
            if ~isfinite(v) || ~isfinite(s)
                error('Medida ausente/invalida em %s, linha %d.',abas(k),j);
            end
            linha = table(abas(k),conc(k),t,v,s,j, ...
                'VariableNames',{'Mistura','Biodiesel_pct','Data', ...
                'Viscosidade','Tensao','LinhaExcel'});
            D = [D; linha]; %#ok<AGROW>
        end
    end
end
D = sortrows(D,{'Biodiesel_pct','Data'});
datas = unique(D.Data); nt = numel(datas); nc = numel(conc);
assert(nt>=4 && nc>=3,'Sao necessarias >=4 datas e >=3 misturas.');
assert(bloco<nt,'O bloco deve ser menor que o numero de datas.');
assert(height(unique(D(:,{'Mistura','Data'})))==height(D), ...
    'Mais de uma observacao por mistura/data. Identifique replicas antes de analisar.');
assert(height(D)==nt*nc,'As misturas devem ter as mesmas datas, sem lacunas.');
V = nan(nt,nc); S = V;
for k = 1:nc
    dk = D(D.Mistura==abas(k),:);
    assert(isequal(dk.Data,datas),'Datas nao alinhadas na aba %s.',abas(k));
    V(:,k) = dk.Viscosidade; S(:,k) = dk.Tensao;
end
D.Dias = days(D.Data-min(D.Data));
writetable(D,fullfile(pastaSaida,'dados_utilizados.csv'));
warning('Analise exploratoria: uma serie por mistura; testes nao sao confirmatorios.');

%% 2. Um PCA comum: somente viscosidade e tensao, ambas em z-score.
% Tempo e concentracao sao etiquetas; nao entram como variaveis do PCA.
X = [D.Viscosidade D.Tensao];
mu = mean(X,1); sigma = std(X,0,1);
assert(all(sigma>0),'Uma das variaveis e constante.');
Z = (X-mu)./sigma;
[coef,escore,autovalor,~,explicada] = pca(Z);
R.PCA.cargas = table(["Viscosidade";"Tensao"],coef(:,1),coef(:,2), ...
    'VariableNames',{'Variavel','PC1','PC2'});
R.PCA.variancia = table((1:2)',autovalor,explicada, ...
    'VariableNames',{'Componente','Autovalor','Variancia_pct'});
R.PCA.media = mu; R.PCA.desvio = sigma;
R.PCA.escores = [D table(escore(:,1),escore(:,2), ...
    'VariableNames',{'PC1','PC2'})];
writetable(R.PCA.cargas,fullfile(pastaSaida,'pca_cargas.csv'));
writetable(R.PCA.variancia,fullfile(pastaSaida,'pca_variancia.csv'));
writetable(R.PCA.escores,fullfile(pastaSaida,'pca_escores.csv'));
f = figure('Color','w','Name','PCA','Position',[100 100 1250 450]);
tiledlayout(1,3);
nexttile; gscatter(escore(:,1),escore(:,2),categorical(D.Mistura,abas));
xlabel(sprintf('PC1 (%.1f%%)',explicada(1))); ylabel(sprintf('PC2 (%.1f%%)',explicada(2)));
title('PCA por concentracao'); grid on;
nexttile; scatter(escore(:,1),escore(:,2),40,D.Dias,'filled');
cb=colorbar; cb.Label.String='Dias desde a primeira medida';
xlabel('PC1'); ylabel('PC2'); title('Mesmo PCA por tempo'); grid on;
nexttile; bar(coef); xticks(1:2); xticklabels({'Viscosidade','Tensao'});
legend({'PC1','PC2'},'Location','best'); ylabel('Coeficiente'); title('Cargas do PCA'); grid on;
exportgraphics(f,fullfile(pastaSaida,'pca.png'),'Resolution',180);

%% 3. Correlacao global apenas descritiva e correlacao residual.
% Residuos retiram efeitos aditivos de mistura e data (nao autocorrelacao).
% Isto nao substitui um modelo longitudinal com replicas independentes.
A = [ones(height(D),1),dummyvar(categorical(D.Mistura)), ...
    dummyvar(categorical(string(D.Data,'yyyy-MM-dd')))];
A = A(:,[1,3:(nc+1),(nc+3):size(A,2)]);
res = X-A*(A\X);
R.global = table(corr(X(:,1),X(:,2),'Type','Pearson'), ...
    corr(X(:,1),X(:,2),'Type','Spearman'), ...
    corr(res(:,1),res(:,2),'Type','Pearson'), ...
    'VariableNames',{'PearsonAgrupado','SpearmanAgrupado','PearsonResidualMisturaData'});
writetable(R.global,fullfile(pastaSaida,'correlacao_global_descritiva.csv'));

%% 4. Correlacoes e comparacoes entre grupos com reamostragem conjunta.
% Concentracao: blocos circulares de datas; todas as misturas usam os mesmos
% indices, preservando pareamento entre misturas e dependencia temporal local.
% Tempo: reamostrar trajetorias completas das misturas (clusters). Esse
% bootstrap descreve sensibilidade ao conjunto empirico das 7 misturas,
% que sao niveis fixos; nao permite inferencia populacional sobre concentracoes.
if any(strcmp(modo,{'concentracao','ambos'}))
    [R.concentracao,R.comparacoesConcentracao] = analisar(V,S,abas,B,bloco,'concentracao');
    writetable(R.concentracao,fullfile(pastaSaida,'correlacoes_concentracao.csv'));
    writetable(R.comparacoesConcentracao,fullfile(pastaSaida,'comparacoes_concentracao.csv'));
    graficoGrupos(V,S,abas,'concentracao',pastaSaida);
end
if any(strcmp(modo,{'tempo','ambos'}))
    rotulos = string(datas,'dd/MM/yyyy');
    [R.tempo,R.comparacoesTempo] = analisar(V,S,rotulos,B,bloco,'tempo');
    writetable(R.tempo,fullfile(pastaSaida,'correlacoes_tempo.csv'));
    writetable(R.comparacoesTempo,fullfile(pastaSaida,'comparacoes_tempo.csv'));
    graficoGrupos(V',S',rotulos,'tempo',pastaSaida);
end
R.dados=D;
R.config = struct('arquivo',arquivo,'modo',modo,'B',B,'bloco',bloco, ...
    'semente',20261023,'natureza','EXPLORATORIA');
save(fullfile(pastaSaida,'analise_completa.mat'),'R');
disp(R.PCA.variancia); disp(R.global);
if isfield(R,'concentracao'), disp(R.concentracao); end
if isfield(R,'tempo'), disp(R.tempo); end
fprintf('\nResultados em: %s\n',pastaSaida);
end

function t = dataValida(x)
t = NaT;
if isdatetime(x) && isscalar(x), t=x; return; end
% Numeros seriais Excel so sao aceitos no intervalo de datas plausiveis.
if isnumeric(x) && isscalar(x) && isfinite(x) && x>20000 && x<100000
    t=datetime(x,'ConvertFrom','excel'); return;
end
if ischar(x) || (isstring(x) && isscalar(x))
    for formato = ["dd/MM/yyyy","yyyy-MM-dd","dd-MM-yyyy"]
        try
            u=datetime(string(x),'InputFormat',formato);
            if ~isnat(u), t=u; return; end
        catch
        end
    end
end
end

function y = numero(x)
y=NaN;
if isnumeric(x) && isscalar(x), y=double(x);
elseif ischar(x) || (isstring(x) && isscalar(x))
    y=str2double(strrep(string(x),',','.'));
end
end

function [T,C] = analisar(V,S,rotulos,B,bloco,modo)
if strcmp(modo,'concentracao'), x=V; y=S; else, x=V'; y=S'; end
ng=size(x,2); n=size(x,1);
r=nan(ng,1); rho=r;
for j=1:ng
    r(j)=correlacao(x(:,j),y(:,j),'Pearson');
    rho(j)=correlacao(x(:,j),y(:,j),'Spearman');
end
br=nan(B,ng); bs=br;
for b=1:B
    if strcmp(modo,'concentracao')
        inicios=randi(n,ceil(n/bloco),1);
        idx=reshape(mod(inicios+(0:bloco-1)-1,n)'+1,[],1);
        idx=idx(1:n);
    else
        idx=randi(n,n,1); % Mesma selecao de trajetorias para todas as datas.
    end
    for j=1:ng
        br(b,j)=correlacao(x(idx,j),y(idx,j),'Pearson');
        bs(b,j)=correlacao(x(idx,j),y(idx,j),'Spearman');
    end
end
li=r; ls=r; lis=r; lss=r; validos=zeros(ng,1);
for j=1:ng
    v=br(:,j); v=v(isfinite(v)); validos(j)=numel(v);
    if numel(v)>=0.9*B, q=prctile(v,[2.5 97.5]); li(j)=q(1); ls(j)=q(2);
    else, li(j)=NaN; ls(j)=NaN; end
    v=bs(:,j); v=v(isfinite(v));
    if numel(v)>=0.9*B, q=prctile(v,[2.5 97.5]); lis(j)=q(1); lss(j)=q(2);
    else, lis(j)=NaN; lss(j)=NaN; end
end
T=table(rotulos(:),repmat(n,ng,1),r,li,ls,rho,lis,lss,validos, ...
    'VariableNames',{'Grupo','N','Pearson','IC95_inf','IC95_sup', ...
    'Spearman','IC95_S_inf','IC95_S_sup','BootstrapValidos'});
pp=nan(ng,1); ps=pp;
for j=1:ng
    v=br(:,j); v=v(isfinite(v));
    if numel(v)>=0.9*B && isfinite(r(j))
        pp(j)=(1+sum(abs(v-r(j))>=abs(r(j))))/(numel(v)+1);
    end
    v=bs(:,j); v=v(isfinite(v));
    if numel(v)>=0.9*B && isfinite(rho(j))
        ps(j)=(1+sum(abs(v-rho(j))>=abs(rho(j))))/(numel(v)+1);
    end
end
T.p_Pearson_boot_aprox=pp; T.p_Spearman_boot_aprox=ps;
aj=holm([pp;ps]); T.p_Pearson_Holm=aj(1:ng); T.p_Spearman_Holm=aj(ng+1:end);
% Comparar r entre grupos: diferenca r_i-r_j, NAO diferenca de p-valores.
% Intervalos percentis sao marginais (sem ajuste simultaneo).
% p aproximado usa distribuicao bootstrap centrada na estimativa observada.
pares=nchoosek(1:ng,2); m=size(pares,1);
delta=nan(m,1); inferior=delta; superior=delta; p=delta; nv=zeros(m,1);
for k=1:m
    i=pares(k,1); j=pares(k,2); delta(k)=r(i)-r(j);
    d=br(:,i)-br(:,j); d=d(isfinite(d)); nv(k)=numel(d);
    if numel(d)>=0.9*B && isfinite(delta(k))
        q=prctile(d,[2.5 97.5]); inferior(k)=q(1); superior(k)=q(2);
        p(k)=(1+sum(abs(d-delta(k))>=abs(delta(k))))/(numel(d)+1);
    end
end
ph=holm(p);
C=table(rotulos(pares(:,1)),rotulos(pares(:,2)),delta,inferior,superior,p,ph,nv, ...
    'VariableNames',{'Grupo1','Grupo2','DeltaPearson','IC95_inf','IC95_sup', ...
    'p_boot_aprox','p_Holm','BootstrapValidos'});
C.EvidenciaExploratoria=ph<0.05;
end

function r = correlacao(x,y,tipo)
if numel(x)<3 || std(x)==0 || std(y)==0, r=NaN; return; end
r=corr(x,y,'Type',tipo);
end

function q = holm(p)
% Familia: todos os pares do mesmo tipo de agrupamento. NaN nao rejeita.
q=nan(size(p)); ids=find(isfinite(p));
[s,o]=sort(p(ids)); m=numel(p);
if isempty(s), return; end
aj=min(1,cummax((m-(0:numel(s)-1)').*s)); q(ids(o))=aj;
end

function graficoGrupos(V,S,rotulos,nome,pasta)
ng=size(V,2); f=figure('Color','w','Name',nome,'Position',[80 80 1200 750]);
tiledlayout(ceil(ng/4),4,'TileSpacing','compact');
for k=1:ng
    nexttile; scatter(V(:,k),S(:,k),30,'filled'); hold on;
    if std(V(:,k))>0
        c=polyfit(V(:,k),S(:,k),1); xx=linspace(min(V(:,k)),max(V(:,k)),50);
        plot(xx,polyval(c,xx),'k-');
    end
    title(rotulos(k)); xlabel('Viscosidade'); ylabel('Tensao superficial'); grid on;
end
sgtitle(['Associacao por ' nome ' (retas apenas descritivas)']);
exportgraphics(f,fullfile(pasta,['dispersao_' nome '.png']),'Resolution',180);
end
