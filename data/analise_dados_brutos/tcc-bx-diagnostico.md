# TCC BX (Isabela Julio, orient. Rita Sebastião) — diagnóstico

Plano completo (Claude Doc, 27/10): https://claude.ai/artifact/P2YWShJs7cjeNAv5uDhdR8
Pasta local do Heliton: ~/BIOX (IV, UV, TG, Visco, Tensão Super, VISCxTS). Resultados desta rodada em ~/BIOX/analise_dados_brutos/ (figuras, BX_dados_brutos_extraidos.xlsx, script).
Script: claude/tcc-bx-pipeline-brutos.py (parsers de PDF Rheocalc/DCAT, CSV Lyza 7000, xls Multiskan GO, txt TG).

## Rodada 2 — dados brutos (27/10/2026)

Inventário: viscosidade e tensão 7 misturas × 13 datas (28/07–22/10) + réplicas B10A–F; FTIR ATR diamante + HATR ZnSe, 7 × 14 datas (22/07–23/10); UV-Vis microplaca 12 datas (310–600 nm a partir de 07/08); TG só 13–14/07 e 30–31/07 (+ B10A–E).

Achados principais:
- Viscosidade: a planilha usa o ponto a 330 s⁻¹. Curvas planas (newtonianas) até 17/09; de 25/09 em diante todas as misturas, inclusive B0, ficam "pseudoplásticas" (offset de torque, intercepto τ 1–2,8 D/cm²) → o salto de 21/09 e 28/09 é do viscosímetro. Até 17/09: 98% composição, 0,4% data; CV 1,8–2,5% por mistura; MDC ≈ 0,13 cP. Banho "EEEE" (não registrado); sonda 18–31 °C sem efeito na viscosidade; valores absolutos (B100 3,52; B0 2,45 cP) batem com literatura a 40 °C → confirmar temperatura. Regra de mistura ln μ linear (R² 0,990, G = 0,02).
- Tensão (anel, ~40 °C): 4 falhas ~104–106 mN/m (B0 11/08, 29/09, 22/10; B10F 21/08), suspeitos B10 13/10 = 14,99, B40 22/10 = 15,89, B100 05/10 = 21,68. Sensor de T fixo em 40,00 a partir de 29/09. Precisão interna 0,03 mN/m, mas réplicas B10 de preparos diferentes vão de 23,2 a 27,1. 34% composição / 16% data / 50% resíduo; MDC 2,6 mN/m > faixa B0–B100 (2,1). B100 caiu ~1%/semana (MK p = 0,001), mas em 08/07 já media 25,2/26,2 → "queda" frágil. Pasta 21/09 vazia; planilha 28/09 B0 = 24,83 não tem bruto correspondente.
- FTIR: resolução mudou 2 → 4 cm⁻¹ em 23/09; B0_ATR_20260918_095219 é na verdade HATR; HATR com bandas de éster negativas no B0 em 4 datas (background contaminado); C=O do B100 no HATR ~1,5 de absorbância (não linear). ATR área C=O: 99,8% composição, calibração quadrática RMSEP 1,8 p.p. (LODO); B10A/B/C (28/07) saem 7–9% vs 11% do B10 principal. Envelhecimento: sem mudança em OH, 3008 cm⁻¹, trans 968; ombro C=O (A1715/A1742) sobe ~4–5% em B40–B100, mas é deriva comum a todas as misturas (some com efeito de dia) e tem degrau na troca de resolução. PCA global: PC1 = 97% composição; PCs seguintes = artefatos na região C–H.
- UV-Vis: amostra pura em placa de poliestireno → saturado/opaco < ~360 nm; 232/270 nm impossíveis assim. B100 tem carotenoides (425/452/480 nm), A450 linear com %B. A450 cai ~8% em 04/09 em todas as misturas (caminho óptico/volume); A450/A400 constante ±0,3% → sem branqueamento.
- TG (ar, 10 °C/min): evaporação domina; T50 sobe 252 → 315 °C (B0 → B100); depende da massa (15–26 mg). Só 2 datas → não serve para envelhecimento.
- Correlações: r agrupado entre técnicas 0,7–0,99 (composição); residual (tirando mistura e semana) |r| ≤ 0,38 (crítico ≈ 0,34) → nenhuma assinatura de envelhecimento acoplada.

Conclusão: em 13 semanas, nenhuma técnica mostra envelhecimento acima do ruído/artefatos; composição é medida muito bem por FTIR, UV-Vis e viscosidade.

Opções de escopo apresentadas ao Heliton (aguardando decisão):
A) Sensibilidade/detectabilidade: o que cada técnica de bancada detecta (composição sim, envelhecimento natural de 13 semanas não), com MDC, artefatos e protocolo — dados já existem.
B) A + experimento curto de oxidação acelerada (controle positivo, ~1 semana) para calibrar a resposta de cada marcador.
C) Foco em composição/controle de qualidade (FTIR × técnicas baratas para quantificar %B).
Perguntas em aberto: temperatura real da viscosidade; o que mudou no laboratório por volta de 20–25/09; o que são as réplicas B10A–F; existe estoque lacrado de B0/B100 original; acesso a Rancimat/índice de acidez; data de defesa.

## Rodada 1 (planilha Corr_VISCxTS.xlsx, 27/10)
Ver plano no Claude Doc. ANOVA aditiva visc 72/25/3; tensão 38/21/41; correlação visc×tensão global 0,35 → residual 0,03 (Simpson). Script antigo: claude/tcc-bx-analise.py.
