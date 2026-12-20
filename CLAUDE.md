# Contexto do projeto (artigo PRE: TSOM x modelo fracionário)

Vamos programar em C++ os modelos numéricos do meu artigo.

## Regras de trabalho
- Não faça commit nem push sem eu pedir.
- Se houver código ou estrutura que conflite com o plano, pare e pergunte.
- Se um critério falhar, investigue a causa; não afrouxe o critério nem altere o caso sem perguntar.

## PROJETO
Artigo para a Physical Review E que compara o TSOM (um tempo de retenção) com um modelo fracionário. Pergunta: quantos tempos de retenção os dados revelam, e quando poucos tempos e lei de potência ficam indistinguíveis? A BGC está fora deste artigo.

## DIRETRIZES
- Todo resultado mostrado no artigo sai de código C++ auditável. Só avaliações simples de resultados já gravados podem ficar fora do C++.
- Python pode desenhar figuras, mas só lendo o CSV, sem calcular.
- Mesmo padrão do repositório github.com/livro-mvf/tsom (C++20, CMake, YAML na entrada, CSV na saída). Esse repositório, v1.0.0, está citado em outro artigo: não o altere (pasta tsom/).
- Código e comentários em inglês; converse comigo em português.
- Seja direto, sem acréscimos que eu não pedi.
- Cada função que implementa uma equação cita o número dela.
- Não use -ffast-math nem -march=native.

## MODELO FRACIONÁRIO (móvel-imóvel com retenção de Mittag-Leffler), 0 < gamma <= 1
u = parte móvel, v = parte retida, Psi = u + v, x em [0,1]
(1) u_t + v_t = D u_xx + S1
(2) v_t = ka u - kb D_t^(1-gamma) v + S2
D_t^(1-gamma) é a derivada de Riemann-Liouville. S1 = S2 = 0 fora da fase B.
Salvo indicação: v(x,0) = 0 e paredes sem fluxo.

## ESQUEMA: volumes finitos centrados na célula, malha uniforme h = 1/N, Euler implícito, passo dt
(3) Grünwald-Letnikov (GL):
    D_t^(1-gamma) v(t_n) ~ dt^(gamma-1) * soma_{j=0..n} w_j v^(n-j)
    w_0 = 1;  w_j = (1 - (2-gamma)/j) w_(j-1)
(4) q = kb dt^gamma
    G = ( v^(n-1) - q soma_{j=1..n} w_j v^(n-j) + dt S2^n ) / (1+q)
    v^n = G + dt ka u^n / (1+q)
(5) (1 + dt ka/(1+q)) u^n - dt D L u^n = u^(n-1) + v^(n-1) - G + dt S1^n
    L = diferença de fluxos. Um sistema tridiagonal por passo (Thomas); PETSc não é necessário.
(6) Parede: a u + b u_x = g(t). Gradiente pela parábola que passa pelo valor na parede e pelos dois centros vizinhos, como no tsom:
    esquerda: u_x = (9a u_1 - a u_2 - 8g) / (3ah - 8b)
    direita:  u_x = (a u_(N-1) - 9a u_N + 8g) / (3ah + 8b)
    Sem fluxo: a = 0, b = 1, g = 0.
Fontes calculadas nos centros das células, em t_n.

## FASE A: derivada isolada
(7) D_t^(1-gamma) t^p = Gamma(p+1)/Gamma(p+gamma) * t^(p+gamma-1)
gamma = 0.3; 0.5; 0.7; 0.9. Erro em t = 1, com n = 512, 1024, 2048, 4096.
A1: t^p, p = 1; 1+gamma; 2, por GL. Esperado: ordem 1.
A2: as mesmas funções, por L1:
    dt^(gamma-1)/Gamma(1+gamma) * soma_{j=0..n-1} [(j+1)^gamma - j^gamma] (y^(n-j) - y^(n-j-1))
    Esperado: exato em p = 1 (erro < 1e-12, sem calcular ordem); ordem 1+gamma nas outras.
A3: y' = -D_t^(1-gamma) y, y(0) = 1, por GL, sem correção. Exato: E_gamma(-t^gamma), que em t = 1 sai da série de potências. Esperado: ordem gamma.
A4: igual a A3, trocando y_0 por y_0/(1 + dt^gamma) nos DOIS lugares em que aparece: na história e na diferença (y^1 - y^0). Trocar só na história não recupera a ordem. Esperado: ordem 1.
Critério: ordem do último par a até 0,1 da esperada. Só passe à fase B se a A for aprovada.

## FASE B: solução manufaturada (MMS)
u = U(t) X(x), v = W(t) X(x), até t = 1
(8) S1 = (U' + W') X - D U X''
    S2 = (W' - ka U + kb D_t^(1-gamma) W) X
D = 0.7; ka = 2; kb = 3; gamma = 0.3; 0.5; 0.7; 0.9; 1. O g(t) das paredes vem da solução exata.
B1: U = 1+t;           W = t^2;           X = 2+cos(pi x); sem fluxo nas duas paredes
B2: U = 1+t^(1+gamma); W = t+t^(1+gamma); X = 2+cos(pi x); sem fluxo nas duas paredes
B3: U e W de B2; X = exp(x); fluxo dado nas duas
B4: U e W de B2; X = exp(x); valor dado à esquerda, fluxo dado à direita
B5: U e W de B2; X = exp(x); u - 0.5 u_x dado à esquerda, 2u + 0.25 u_x dado à direita
Tempo: N = 256; 64, 128, 256, 512, 1024 passos. Esperado: ordem 1.
Espaço: N = 8, 16, 32, 64, com N^2 passos. Esperado: ordem 2.
Saída: erro máximo de u e de v, ordem e resíduo do balanço de massa por passo, com fontes e fluxos. Resíduo < 1e-12.
Critério: ordem do último par a até 0,1 da esperada.

## SAÍDA DE CADA RODADA
- entrada.yaml: todos os dados de entrada
- resultado.csv: uma linha por medida, com caso, modelo, parâmetros, malha, passos, grandeza, valor, erro, ordem
- registro.yaml: commit, compilador, semente (se houver), tempo de cálculo, aprovado ou reprovado
O programa termina com código diferente de zero se algum critério falhar. Registre as fases no ctest.

## DEPOIS, SÓ QUANDO EU PEDIR
Fase C, sem fontes: comparar com a solução exata de cada modo cos(m pi x), por inversão numérica de Laplace, com Q = m pi:
    u^ = 1/(s + D Q^2 + ka s^gamma/(s^gamma + kb));  v^ = ka s^(gamma-1)/(s^gamma + kb) * u^
    Essas fórmulas valem para u(0) = 1 e v(0) = 0.
    C1: m = 0, 1, 2, 4; t = 0.01, 0.1, 1; N = 256; n = 64 a 1024. Trocar Q^2 por (4/h^2) sen^2(Qh/2) na solução exata. Ordem 1.
    C2: gamma = 1 contra o MIM clássico exato.
    C3: tudo retido no início, sem correção (ordem gamma) e com v_0/(1+q) na equação de v, mantendo v_0 original no balanço (5) (ordem 1). Com gamma <= 0.5 a ordem 1 corrigida só aparece com muitos passos, e o erro pode trocar de sinal. A solução exata precisa ser refeita para esse estado inicial.
    C4: pulso gaussiano de desvio 0.02 em x = 0.5: sem negativos, massa constante até 1e-12.
    C5: custo com n = 1024 a 8192: quadruplica a cada dobra.
    C6: seis erros plantados, um por vez, todos detectados: gamma no lugar de 1-gamma nos pesos; ka e kb trocados; dt no lugar de dt^gamma; D omitido; história truncada na metade; v ausente do balanço.
Fase D: TSOM contra fracionário com gamma = 1. Conversão: ka = Lambda(1 - phi/D), kb = Lambda phi/D, u = M/D, v = Psi - M/D. Estado inicial V_0 = R Psi_0, e não 0. Diferença esperada < 1e-11. Se ka < 0, parar com erro.
Fases E a I (N taxas, imitação, ruído, mapa, dados reais): https://claude.ai/artifact/XyQCHAqNVdiNw9D8TJGuzj
Se não conseguir abrir o documento, peça-me o texto quando chegarmos lá.

## MUDANÇAS DE CRITÉRIO (fase C, autorizadas pelo autor em 2026-12-16)
Motivo: na primeira rodada da fase C o código estava certo, mas os critérios de C3 e C5 eram inadequados.
- C3, gamma < 1: a ordem do último par com n = 64 a 1024 não mede a correção. O erro mistura os termos dt^gamma e dt, ainda é pré-assintótico e pode trocar de sinal (com 16384 passos a ordem ainda não tinha chegado ao valor esperado em vários casos).
- C5: o tempo de relógio cresce mais que n^2 quando a história sai do cache (16.8 MB em n = 8192, com N = 256). O custo aritmético continua O(n^2).
Novos critérios:
- C3, gamma < 1: gravar no CSV o erro com sinal das amplitudes de u e v. Para cada modo, tempo e variável, ajustar por mínimos quadrados, com n = 64 a 1024:
    e(dt) = Cg dt^gamma + C1 dt + C2 dt^(1+gamma)
  (a) desvio máximo do ajuste < 2% do maior |e| da série, com e sem correção;
  (b) |Cg com correção| < 5% de |Cg sem correção|.
  As ordens continuam gravadas, mas não reprovam. Em gamma = 1 fica o critério de ordem 1.
- C3: erro plantado: correção de v^0 aplicada só na soma da história, e não no v^(n-1) da equação (4). O critério (b) deve detectá-lo.
- C5: contar as multiplicações-somas da soma da história e verificar o expoente 2 nessa contagem. O tempo de relógio fica só como informação.
