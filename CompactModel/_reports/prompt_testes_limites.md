PROMPT — TSOM COMPACTO: TESTES DE FLUXO DE BORDA E DE LIMITES DEGENERADOS (VALORES PEQUENOS, NUNCA ZERO)

Papel
Atue como especialista em verificação de códigos científicos para EDPs de evolução. Trabalhe no repositório AnomalousDiffusion, dentro de `CompactModel/`, reutilizando a infraestrutura existente:
- resolvedor `_shared/src/tsomc_run.cpp`;
- pacote Python `_shared/python/tsomc`: `Case`, `Model`, `mms.build`, `reference`, `plotting`;
- convenções dos casos C01–C15 e S01–S05.
Não altere código legado. MPI e paralelismo estão fora do escopo; rode tudo em um processo.

Modelo a testar (forma compacta, sinal derivado −q)

    Ψ_τ = (M_θ)_ξξ
    (M_θ)_τ = 𝒟_θ (M_θ)_ξξ − Λ_θ (M_θ − φΨ)
    V_τ = Λ_c Ψ − Λ_θ V + R_θ (M_θ)_ξξ      (auxiliar)

σ = α+ρ, φ = ρ/σ, C_θ = 1 − σθ(1−θ), 𝒟_θ = 1 − αC_θ, Λ_θ = σC_θ/Δτ_micro,
p = 1−αθ, q = 1−σθ, R_θ = α(1−θ), M_θ = pΨ − qV, contorno físico a M + b M_ξ = γ(τ).

REGRA INEGOCIÁVEL: nenhum parâmetro do modelo pode ser exatamente zero (nem exatamente 1 quando isso zera outro coeficiente). Os limites são estudados com uma sequência de valores pequenos:

    ε ∈ {1e-2, 1e-3, 1e-4, 1e-6, 1e-8}

Para cada teste, registre, em função de ε:
- os parâmetros derivados;
- o erro em relação ao modelo-limite;
- a ordem observada em ε;
- o patamar a partir do qual o erro deixa de cair (discretização ou arredondamento);
- o número de condição estimado do sistema linear;
- qualquer aviso numérico (KSP, NaN, perda de precisão na recuperação de V).

Um teste só é aprovado se o comportamento previsto for observado e documentado. Nunca ajuste tolerâncias para forçar aprovação; registre FAIL e explique.

Organização
Cada teste ocupa uma pasta própria, diretamente em `CompactModel/`, com `README.md`, `config.yaml` (única fonte de parâmetros), `run.py` (perfis `smoke` e `production`), `data/`, `tables/` (CSV + LaTeX), `figures/` (PDF + PNG, quando houver), `logs/`, `RESULTS_<perfil>.md` e `manifest.json` / `manifest_<perfil>.json`. Registre cada pasta em `cases_manifest.yaml` e rode `_shared/tools/summarize.py` ao final. Toda linha de CSV leva as colunas padrão (`case_id`, `run_id`, `variant`, `θ`, `α`, `ρ`, `φ`, `σ`, `C_θ`, `𝒟_θ`, `Λ_θ`, `Δτ_micro`, `δτ_solver`, `N`, `h`, `τ_final`, contorno, `stop_reason`) e também o valor de `ε`.

------------------------------------------------------------------
V01_MMS_boundary_flux — MMS com fluxo de borda ativo (para o material suplementar)
- Objetivo: exercitar o fechamento de borda com fluxo não nulo, que as tabelas MMS do artigo não testam (lá g = g′ = 0 nas paredes).
- Campos manufaturados: Ψ = e^{−τ}(1 + ξ + ξ²/2) e V = e^{−τ}(0.4 + 0.2 e^{ξ}). Assim M_ξ ≠ 0 nas duas paredes.
- Fontes: gere S_Ψ, S_V e S_M = pS_Ψ − qS_V simbolicamente a partir das equações escritas, com verificação de resíduo nulo antes de rodar malhas (`tsomc.mms.build`).
- Contornos (em M), três variantes:
  (i) Robin, com a = 1.0, b = 0.5 a oeste e a = 2.0, b = 0.25 a leste;
  (ii) Neumann não homogêneo, com γ(τ) igual ao M_ξ exato;
  (iii) Dirichlet dependente do tempo.
  Os γ(τ) vêm da solução exata.
- Parâmetros: θ ∈ {1e-3, 0.5, 1 − 1e-3}, α = 0.3, ρ = 0.4, Δτ_micro = 0.02.
- Estudos:
  - espacial: N = 16…512 com δτ_solver pequeno e fixo;
  - temporal: N = 1024 com δτ_solver ∈ {4e-3, …, 2.5e-4}.
- Verificação extra: o balanço de massa discreto deve fechar com os fluxos de borda, isto é, M(τ) − M(0) = ∫(fluxos) + ∫S_Ψ, até o arredondamento.
- Aceite: ordem L2 > 1.9 no espaço e > 0.9 no tempo para Ψ, U e V em todas as variantes; balanço de massa fechado.

------------------------------------------------------------------
V02_Limit_D_small — 𝒟_θ → 0 (regime quase hiperbólico)
- Parâmetros: α = 1 − ε com θ = ε (e repetir com θ = 1 − ε), ρ = 0.3, Δτ_micro = 0.02. Calcule 𝒟_θ para cada ε (deve ser O(ε)). Nunca use α = 1 nem θ ∈ {0, 1}.
- Previsão: para 𝒟 → 0 o sistema tende ao telegráfico amortecido Ψ_ττ + Λ Ψ_τ = Λφ Ψ_ξξ. O polinômio de Fourier é λ² + (Λ + 𝒟k²)λ + Λφk² = 0.
- Testes:
  (a) modo único Ψ₀ = 1 + 0.1 cos(kπξ), k ∈ {1, 4, 16}, com M₀ escolhido para excitar os dois ramos: comparar a evolução numérica do modo com a solução exata de dois exponenciais (raízes do polinômio);
  (b) MMS suave, verificando se a ordem 2 é uniforme em ε ou se degrada (registre);
  (c) estabilidade e energia: nenhum crescimento; F^h → (2/3)φ F^h(0) com Ψ₀ = sin²πξ e V₀ = 0;
  (d) positividade: mínimos de Ψ, U e V em todos os passos (registre, sem exigir positividade).
- Aceite: (a) com erro de modo O(δτ) + O(h²), uniforme em ε; (c) sem crescimento; comportamento em ε documentado.

------------------------------------------------------------------
V03_Limit_sigma_small — troca fraca (σ → 0), dois protocolos
- Protocolo A (Δτ_micro fixo, então Λ = σC/Δτ_micro → 0): α = (1−φ)ε, ρ = φε, com φ = 0.5, θ ∈ {ε, 0.5, 1−ε}, Δτ_micro = 0.02.
  - Modelo-limite: sem troca e com 𝒟 → 1, ou seja, U se difunde com coeficiente 1 e V fica congelado.
  - Comparar com o modelo-limite resolvido independentemente; o erro deve ser O(ε).
- Protocolo B (Λ fixo, então Δτ_micro = σC/Λ ∝ ε): mesmo α, ρ, θ, com Λ_θ = 10.
  - Modelo-limite: p, q → 1, R_θ → 0, 𝒟 → 1, isto é, o modelo móvel–imóvel clássico (MIM):
        Ψ_τ = Ψ_ξξ − V_ξξ,  V_τ = Λ_c Ψ − Λ V
    (equivalente a U_τ = U_ξξ − Λ_c U + Λ_r V, V_τ = Λ_c U − Λ_r V).
  - Implementar um resolvedor MIM independente em `_shared/python/tsomc/reference.py` e comparar; o erro deve ser O(ε). Este teste mostra formalmente que o TSOM contém o MIM como limite.
- IC: pulso gaussiano resolvido (σ₀ = 0.12), V₀ = 0.2Ψ₀; contorno sem fluxo.
- Aceite: erro contra o modelo-limite decrescendo linearmente em ε até o patamar de discretização, nos dois protocolos e nos três θ.

------------------------------------------------------------------
V04_Limit_q_small — q → 0 (transformação (Ψ, V) ↔ (Ψ, M) quase singular)
- Parâmetros: σ = 1.25 (α = 0.75, ρ = 0.5), θ = (1 ± ε)/σ, para que q = 1 − σθ = ∓ε (testar os dois lados), Δτ_micro = 0.02.
- Previsão: quando q → 0, M_θ → φΨ identicamente, e a equação de Ψ fecha exatamente em Ψ_τ = φΨ_ξξ (sem aproximação de equilíbrio local).
- Testes:
  (a) distância de Ψ a Fick(φ) com contorno sem fluxo, que deve ser O(ε);
  (b) a recuperação de V pela equação auxiliar deve ser estável; registrar a discrepância com V = (pΨ − M)/q e mostrar que ela cresce como 1/ε (por isso o código usa a equação auxiliar);
  (c) conservação de massa e solução exata da massa retida (V₀ = 0).
- Aceite: (a) O(ε); (c) até o arredondamento; (b) documentado, sem NaN.

------------------------------------------------------------------
V05_Limit_phi_extremes — φ → 0 e φ → 1
- φ = ε (ρ = σε, quase toda a massa retida no equilíbrio) e φ = 1 − ε (α = σε, quase sem retenção), com σ = 0.6, θ = 0.5, Δτ_micro = 0.02.
- Previsões:
  - φ = 1 − ε: Ψ tende à equação do calor com coeficiente p ≈ 1;
  - φ = ε: difusividade tardia φ → 0, ou seja, equalização muito lenta, e fração retida (1−φ)(1−e^{−Λτ});
  - critério de positividade: V ≥ 0 se σ₀² ≥ Δτ_micro(1−θ)(1−αθ)/C_θ.
- Testes: retenção exata, fórmula F3 no início (paredes a pelo menos 5σ), distância ao calor (φ = 1 − ε), sinal de min V contra o critério.
- Aceite: retenção exata até o arredondamento; F3 com erro < 1e-3; critério de positividade acertado em todos os ε.

------------------------------------------------------------------
V06_Limit_fast_exchange — Δτ_micro → valores pequenos (Λ grande)
- Δτ_micro ∈ {1e-2, 1e-3, 1e-4, 1e-5, 1e-6} (Λ de cerca de 50 a 5e5), com σ = 0.6, φ = 0.5, θ = 0.5. Reportar h_micro/L = (2Δτ_micro/β)^{1/2}.
- IC: Ψ₀ = 1 + 0.1 cos πξ, em equilíbrio local (V₀ = (1−φ)Ψ₀); τ_f = 0.1.
- Previsão: Ψ → Fick(φ) com desvio O(1/Λ) = O(Δτ_micro), o que vale porque 𝒟 ≠ φ e o equilíbrio não é invariante.
- Verificar também a rigidez: o sistema linear continua bem condicionado e o passo implícito não introduz oscilações.
- Aceite: desvio a Fick(φ) proporcional a Δτ_micro até o patamar de discretização; nenhuma oscilação ou NaN.

------------------------------------------------------------------
V07_Limit_theta_endpoints — θ → 0 e θ → 1 (continuidade das extremidades)
- θ ∈ {ε, 1−ε} contra os resultados de referência em θ = 1e-12 e 1 − 1e-12 (nunca exatamente 0 ou 1), com α = 0.3, ρ = 0.4, Δτ_micro = 0.02, pulso resolvido.
- Previsão: diferença O(ε) em Ψ, U e V; C_θ, 𝒟_θ e Λ_θ contínuos; em θ → 1, R_θ = α(1−θ) → 0, e V perde o termo espacial de forma contínua.
- Aceite: diferença linear em ε.

------------------------------------------------------------------
Entregáveis
1. As pastas V01–V07, completas e documentadas (README com objetivo, modelo-limite, previsão analítica, parâmetros, critérios e como rodar).
2. Para cada teste de limite, uma tabela (CSV + LaTeX) "erro × ε" e uma figura log-log do erro em função de ε, com a reta de inclinação esperada.
3. Uma linha por teste em `_reports/campaign_summary.csv` (via `summarize.py`) e uma seção nova em `_reports/validation_report.md`.
4. Relatório final no console: testes previstos, executados, aprovados e reprovados, com o comando que reproduz cada um.

Ordem de trabalho: V01, depois V03 (o limite MIM é o mais relevante para o artigo), V02, V04, V06, V05 e V07. Rode o perfil smoke de cada um antes do de produção.
