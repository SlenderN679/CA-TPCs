function out = aula3_handson_students(parte, cfg)
% Observadores CA | Aula 3 | Escolha dos polos e principio da separacao.
% Completar os TODOs (linhas marcadas com SUBSTITUIR). Requer Control System Toolbox. MATLAB R2020b+.
%
%   aula3_handson_students('A')   -> Ex 1 / Parte A: rapidez vs ruido (slides 11-30)
%   aula3_handson_students('B')   -> Ex 2 / Parte B: principio da separacao (slides 31-50)
%   aula3_handson_students('C')   -> Ex 3 / Parte C: compensador e exemplo de Ogata (slides 51-75)
%   aula3_handson_students('D')   -> Ex 4 / Parte D: encoder do Pioneer, o mesmo que o Webots (slides 76-84)
%   aula3_handson_students       -> as quatro partes
%   r = aula3_handson_students('tudo', struct('plots',false));   % sem janelas
%
% Opcoes (cfg): sigma (ruido de medicao, Parte A), seed, fatorL (Parte B: polos
% do observador = fatorL * polos do controlador), polosL_C (Parte C),
% sigmaEnc e contagens (ruido e resolucao do encoder, Parte D).
if nargin < 1 || isempty(parte), parte = 'tudo'; end
if nargin < 2, cfg = struct; end
cfg = defaults(cfg, struct('plots', true, 'sigma', 0.05, 'seed', 7, ...
    'fatorL', 3, 'polosL_C', [-8 -8], 'sigmaEnc', 0.02, 'contagens', 500));
parte = upper(parte); 
assert(any(strcmp(parte, {'A', 'B', 'C', 'D', 'TUDO'})), 'Usar A, B, C, D ou tudo.');
out = struct;
if any(strcmp(parte, {'A', 'TUDO'})), out.A = parteA(cfg); end
if any(strcmp(parte, {'B', 'TUDO'})), out.B = parteB(cfg); end
if any(strcmp(parte, {'C', 'TUDO'})), out.C = parteC(cfg); end
if any(strcmp(parte, {'D', 'TUDO'})), out.D = parteD(cfg); end
end

%% ======================================================================
function r = parteA(cfg) 
% Sistema do slide 24: polos da planta em -1 e -2. So se mede x1, com ruido.
fprintf('\n===== PARTE A: rapidez vs ruido =====\n');
% ---- Pense nisto (Ex 1) - responder nas linhas % R:
%% Q1.1 Antes de executar: qual dos quatro observadores converge primeiro? E qual da a estimativa mais ruidosa?
    % R: O observador com pólos [-20 -40] converge mais rápido, mas é o que apresenta mais ruído na estimativa, pois segundo L(y-Cx^}), quando maior for o ganho L, mais sensível será ao ruído y.
%% Q1.2 Com polos iguais aos da planta, L = 0. Porque? Que estimador se obtem?
    % R: Como L = T(p_d-p_c), quando os polos do observador são iguais aos da planta, o ganho L se torna zero, resultando em um estimador que não corrige a estimativa com base na medição.
%% Q1.3 Porque e que a velocidade xh2 (nao medida) sofre muito mais com o ruido do que xh1?
    % R: x2^ é mais sensível ao ruído porque não é diretamente medido, e sua estimativa depende da correção feita com base em x1, que está sujeita a ruído y.
%% Q1.4 Qual dos quatro escolherias? Relaciona com a regra dos 2 a 5x.
    % R: Escolheria o observador com polos [-2 -4], pois oferece um bom compromisso entre rapidez de convergência e robustez ao ruído, alinhando-se à regra dos 2 a 5x.
A = [0 1; -2 -3]; B = [0; 1]; C = [1 0];
t = (0:0.01:10)';
u = double(t >= 1 & t < 6);            % degrau de 1 a 6 s: x1 sobe para 0.5
x0 = [0; 0]; xh0 = [0.5; 0];            % o observador comeca errado
rng(cfg.seed);
v = cfg.sigma * randn(size(t));         % ruido de medicao
x = lsim(ss(A, B, eye(2), 0), u, t, x0);
y = x(:, 1) + v;                        % unica medida disponivel
nomes = {'1x (igual a planta)', '2x', '5x', '20x (demasiado rapido)'};
P = {[-1 -2], [-2 -4], [-5 -10], [-20 -40]};
fprintf('eig(A) = %s\n', mat2str(eig(A).', 4));
res = zeros(numel(P), 5); XH = cell(1, numel(P));
for k = 1:numel(P)
    %% ---- TODO A1: ganho do observador por dualidade
    L = place(A.', C.', P{k}).';      % SUBSTITUIR: usar place (dualidade)    
    %% ---- TODO A2: observador xh' = (A-LC)xh + B u + L y  (entradas [u y])
    Aobs = A - L*C;  Bobs = [B L];    % SUBSTITUIR: matrizes do observador
    obs = ss(Aobs, Bobs, eye(2), 0);
    xh  = lsim(obs, [u y], t, xh0);                  % com ruido
    xh0r = lsim(obs, [u x(:,1)], t, xh0);            % sem ruido (para o tempo)
    e0 = vecnorm(x - xh0r, 2, 2);
    idx = find(e0 > 0.02*e0(1), 1, 'last');          % erro abaixo de 2 % do inicial
    if isempty(idx), ts = 0; elseif idx == numel(t), ts = Inf; else, ts = t(idx+1); end
    m = t >= 2;
    rm = sqrt(mean((x(m,:) - xh(m,:)).^2, 1));
    res(k, :) = [L.' ts rm];
    XH{k} = xh;
end
T = array2table(res, 'VariableNames', {'L1', 'L2', 'ts_2pc', 'RMSE_x1', 'RMSE_x2'}, ...
    'RowNames', nomes);
disp(T);
if cfg.plots
    figure('Name', 'Parte A: rapidez vs ruido', 'Color', 'k');
    for k = 1:numel(P)
        subplot(2, 2, k);
        plot(t, y, 'Color', [.75 .75 .75]); hold on;
        plot(t, x(:,1), 'r', 'LineWidth', 2.5); plot(t, XH{k}(:,1), 'b', 'LineWidth', 2);
        grid on; title(sprintf('polos %s: %s', mat2str(P{k}), nomes{k}));
        xlabel('tempo [s]'); ylabel('x_1');
        if k == 1, legend('medida y', 'x_1 real', 'x_1 estimado', 'Location', 'best'); end
    end
    figure('Name', 'Parte A: velocidade estimada', 'Color', 'k');
    for k = 1:numel(P)
        subplot(2, 2, k);
        plot(t, x(:,2), 'b', 'LineWidth', 2.5); hold on; plot(t, XH{k}(:,2), 'r', 'LineWidth', 2);
        grid on; title(sprintf('x_2 (nao medido): %s', nomes{k})); xlabel('tempo [s]');
    end
end
r = struct('A', A, 'C', C, 'P', {P}, 'tabela', T, 't', t, 'x', x, 'y', y, 'XH', {XH});
end

%% ======================================================================
function r = parteB(cfg)
% Exercicio do slide 45: controlador com polos {-10, -2 +- 2j}.
fprintf('\n===== PARTE B: principio da separacao =====\n');
% ---- Pense nisto (Ex 2) - responder nas linhas % R:
%% Q2.1 Qual a ordem do sistema completo? Onde ficam os seus polos?
    % R: O sistema completo tem ordem 6, com 3 polos do controlador e 3 do observador.
%% Q2.2 Com fatorL = 1 e fatorL = 10, o que esperas que aconteca a x1 e a u?
    % R: Com o fatorL = 1, o observador é tão lento quanto o controlador, resultando em uma resposta mais lenta e menos precisa. 
    %    Com o fatorL = 10, o observador é muito mais rápido, mas o L fica muito maior, o que amplifica o erro inicial (peaking) e o ruído.
%% Q2.3 O principio da separacao garante os polos. Garante tambem um bom transitorio?
    % R: O princípio da separação não garante um bom transiente, pois a escolha dos polos do observador influencia a dinâmica do sistema.
A = [1 2 0; 3 4 1; 1 2 0]; B = [1; -1; 0]; C = [0 1 1];
n = size(A, 1);
pK = [-10, -2+2i, -2-2i];
%% ---- TODO B1: controlabilidade e observabilidade
% SUBSTITUIR: verificar com rank, ctrb e obsv (usar assert)
assert(rank(ctrb(A, B)) == n, 'O sistema nao e controlavel.');
assert(rank(obsv(A, C)) == n, 'O sistema nao e observavel.');
%% ---- TODO B2: K pela formula de Ackermann
K = acker(A, B, pK);                 % SUBSTITUIR: formula de Ackermann (acker)
%% ---- TODO B3: polos do observador = fatorL x polos do controlador; L por dualidade
pL = cfg.fatorL * pK;                % SUBSTITUIR: usar cfg.fatorL
L = acker(A', C', pL)';              % SUBSTITUIR: Ackermann por dualidade
%% ---- TODO B4: sistema aumentado [x; xh] com u = -K*xh
Acl = [A, -B*K; L*C, A-B*K-L*C];     % SUBSTITUIR: matriz do slide 36
if ~any(K) || ~any(L), warning('Parte B: completar os TODOs B2-B4.'); end
% Verificacao do principio da separacao
ev = sort_ev(eig(Acl)); evu = sort_ev([eig(A - B*K); eig(A - L*C)]);
assert(max(abs(ev - evu)) < 1e-6 * max(abs(evu)), 'Os polos nao sao a uniao.');
% Mudanca de coordenadas [x; e] = M [x; xh], com e = x - xh
M = [eye(n) zeros(n); eye(n) -eye(n)];
Axe = M * Acl / M;
assert(norm(Axe(n+1:end, 1:n)) < 1e-8 * norm(Acl), 'Bloco inferior esquerdo devia ser 0.');
fprintf('eig(A) = %s  (planta instavel)\n', mat2str(eig(A).', 4));
fprintf('K = %s\nL = %s\n', mat2str(K, 5), mat2str(L.', 6));
fprintf('eig(Acl) = %s\n', mat2str(ev.', 4));
fprintf('Em coordenadas [x; e]:\n'); disp(round(Axe, 6));
% Simulacao: realimentacao ideal (x medido) vs realimentacao com observador
t = (0:0.001:4)'; x0 = [0.2; 0; -0.1]; xh0 = zeros(n, 1);
[~, ~, Xi] = initial(ss(A - B*K, zeros(n,1), eye(n), 0), x0, t);
[~, ~, Z]  = initial(ss(Acl, zeros(2*n,1), eye(2*n), 0), [x0; xh0], t);
ui = -(K * Xi.').'; uo = -(K * Z(:, n+1:end).').';
fprintf('max|u|: ideal = %.3g ; com observador = %.3g ; max|x1|: %.3g vs %.3g\n', ...
    max(abs(ui)), max(abs(uo)), max(abs(Xi(:,1))), max(abs(Z(:,1))));
if cfg.plots
    figure('Name', 'Parte B: separacao', 'Color', 'k');
    subplot(2,1,1); plot(t, Xi(:,1), 'r', t, Z(:,1), 'b--', 'LineWidth', 2); grid on;
    ylabel('x_1'); legend('u = -Kx (ideal)', sprintf('u = -K x_{hat} (polos L = %g x)', cfg.fatorL));
    subplot(2,1,2); plot(t, ui, 'r', t, uo, 'b--', 'LineWidth', 2); grid on;
    ylabel('u'); xlabel('tempo [s]');
end
r = struct('A', A, 'B', B, 'C', C, 'K', K, 'L', L, 'Acl', Acl, 'Axe', Axe, 'eig', ev, ...
    't', t, 'Xideal', Xi, 'Z', Z, 'u_ideal', ui, 'u_obs', uo);
end

%% ======================================================================
function r = parteC(cfg)
% Exercicios 1-3 (Ogata): A = [0 1; 20.6 0], polos {-1.8 +- 2.4j}, observador {-8,-8}.
fprintf('\n===== PARTE C: compensador =====\n');
% ---- Pense nisto (Ex 3) - responder nas linhas % R:
%% Q3.1 Porque e que, para L, e preciso usar acker e nao place?
    % R: Pois os polos do observador são repetidos. 
%% Q3.2 Qual a ordem do sistema completo e o polinomio caracteristico?
    % R: O sistema completo tem ordem 4, 2 polos do controlador e 2 polos do observador. 
    %    O polinômio característico é dado por (s^2 + 3.6s + 9)(s^2 + 16s + 64) = s^4 + 19.6 s^3 + 130.6 s^2 + 374.4 s + 576.
%% Q3.3 Com polos do observador em -3, -3, o que muda na resposta do exercicio 3?
    % R: O observador é mais lento, resultando em uma resposta mais lenta e menos precisa, com maior erro de estimativa.
A = [0 1; 20.6 0]; B = [0; 1]; C = [1 0]; D = 0;
%% ---- TODO C1: K e L (polos repetidos no observador -> acker)
K = acker(A, B, [-1.8 + 2.4j, -1.8 - 2.4j]);         % SUBSTITUIR: polos {-1.8 +- 2.4j}
L = acker(A', C', cfg.polosL_C)';                     % SUBSTITUIR: polos cfg.polosL_C (repetidos)
%% ---- TODO C2: compensador U(s)/(-Y(s)) = K (sI - A + BK + LC)^-1 L
Gc = tf(ss(A - B*K - L*C, L, K, 0));                 % SUBSTITUIR: Gc = K (sI - A + BK + LC)^-1 L
%% ---- TODO C3: malha fechada com u = -Gc*y (realimentacao negativa unitaria)
Gp = tf(ss(A, B, C, D));
Tcl = feedback(Gp, Gc);                              % SUBSTITUIR: malha fechada com feedback
pcl = sort_ev(pole(Tcl)); pu = sort_ev([eig(A - B*K); eig(A - L*C)]);
if any(K) && any(L)
    assert(numel(pcl) == numel(pu) && max(abs(pcl - pu)) < 1e-3 * max(abs(pu)), 'Polos da malha fechada != uniao: rever C1-C3.');
else
    warning('Parte C: completar os TODOs C1-C3.');
end
fprintf('K = %s ; L = %s\n', mat2str(K, 5), mat2str(L.', 5));
fprintf('Compensador:'); Gc %#ok<NOPRT>
fprintf('Polinomio caracteristico da malha fechada: %s\n', mat2str(poly(pcl), 6));
% Exercicio 3: resposta a condicoes iniciais x(0) = [1;0], e(0) = [0.5;0]
Axe = [A - B*K, B*K; zeros(2), A - L*C];
t = (0:0.01:4)';
[~, ~, Z] = initial(ss(Axe, zeros(4,1), eye(4), 0), [1; 0; 0.5; 0], t);
if cfg.plots
    figure('Name', 'Parte C: resposta a condicoes iniciais', 'Color', 'k');
    tit = {'x_1', 'x_2', 'e_1', 'e_2'};
    for k = 1:4
        subplot(2, 2, k); plot(t, Z(:,k), 'LineWidth', 2.5); grid on; title(tit{k});
        xlabel('tempo [s]');
    end
    figure('Name', 'Parte C: polos', 'Color', 'k'); pzmap(Tcl); grid on;
    
end
r = struct('K', K, 'L', L, 'Gc', Gc, 'Tcl', Tcl, 'polos', pcl, 't', t, 'Z', Z);
end

%% ======================================================================
function r = parteD(cfg)
% Mesmo problema do Webots (Pioneer 3-DX), simulado em MATLAB: estimar a
% velocidade de uma roda a partir do encoder (angulo com ruido e quantizado).
% Modelo do observador: velocidade constante, x = [theta; omega].
fprintf('\n===== PARTE D: velocidade das rodas a partir do encoder =====\n');
% ---- Pense nisto (Ex 4) - responder nas linhas % R:
%% Q4.1 Com os polos 'da planta' em z = 1 (s = 0), o que deve ditar a rapidez do observador?
    % R: A rapidez do observador não pode ser ditada pela regra de 2 a 5x os polos da planta, pois estes são nulos.
    %    Deve-se gerir a rapidez do observador com base nas mudanças de velocidade do sistema.
%% Q4.2 Porque erra o lento nas mudancas de velocidade e o demasiado rapido 'treme'?
    % R: O lento erra nas mudanças de velocidade porque não consegue acompanhar as variações rápidas, resultando em um atraso na estimativa. 
    %    O demasiado rápido "treme" porque é muito sensível ao ruído da medição, amplificando pequenas flutuações e causando instabilidade na estimativa.
%% Q4.3 Porque e que o observador estima melhor do que derivar a medida?
    % R: Pois a derivada da medida amplifica o ruído, enquanto o observador filtra o ruído.
%% Q4.4 No Webots, o que ves com as teclas 1-4 e R confirma a tabela?
    % R: Sim. O RMSE no Webots segue a ordem da tabela (lento 1.71, medio 0.99, rapido 0.53,
    %    demasiado rapido 0.83 rad/s): o 1 atrasa-se, o 4 treme e o 3 e o melhor.
T = 0.032;                               % passo do Webots (basicTimeStep = 32 ms)
t = (0:T:24)'; N = numel(t);
tau = 0.05;                              % atraso do motor (so na "planta")
w = zeros(N, 1); th = zeros(N, 1);
for k = 2:N
    wc = perfil(t(k-1));
    w(k) = w(k-1) + (wc(1) - w(k-1)) * (1 - exp(-T/tau));
    th(k) = th(k-1) + T * (w(k-1) + w(k)) / 2;
end
wver = [0; diff(th) / T];                % velocidade "verdadeira"
rng(cfg.seed);
q = 2*pi / cfg.contagens;                % resolucao do encoder
y = round((th + cfg.sigmaEnc * randn(N, 1)) / q) * q;   % medida
wdif = [0; diff(y) / T];                 % derivada direta da medida
Ad = [1 T; 0 1]; Cd = [1 0];             % modelo discreto: theta(k+1) = theta(k) + T*omega(k)
nomes = {'lento', 'medio', 'rapido', 'demasiado rapido'};
P = {[-2 -3], [-6 -8], [-20 -25], [-80 -90]};
cruz = mod(t, 8) > 3 & mod(t, 8) < 3.95;  % troco a velocidade constante
res = zeros(numel(P) + 1, 4); W = zeros(N, numel(P));
for k = 1:numel(P)
    %% ---- TODO D1: polos discretos e ganho do observador
    L = place(Ad', Cd', exp(P{k}*T))';                % SUBSTITUIR: mapear P{k} para z e usar place
    xh = [0; 0];
    for j = 1:N
        W(j, k) = xh(2);                 % estimativa da amostra j
        %% ---- TODO D2: observador preditor (so usa a medida y(j))
        xh = Ad*xh + L * (y(j) - Cd * xh);            % SUBSTITUIR: acrescentar a correcao pela inovacao
    end
    e = W(:, k) - wver;
    res(k, :) = [L.' sqrt(mean(e.^2)) std(e(cruz))];
end
e = wdif - wver;
res(end, :) = [NaN NaN sqrt(mean(e.^2)) std(e(cruz))];
Tb = array2table(res, 'VariableNames', {'L1', 'L2', 'RMSE_total', 'ruido_cruzeiro'}, ...
    'RowNames', [nomes, {'derivada direta'}]);
disp(Tb);
if cfg.plots
    figure('Name', 'Parte D: velocidade da roda', 'Color', 'k');
    for k = 1:numel(P)
        subplot(2, 2, k);
        plot(t, wdif, 'Color', [.8 .8 .8]); hold on;
        plot(t, wver, 'r', 'LineWidth', 2.5); plot(t, W(:, k), 'b', 'LineWidth', 2);
        grid on; xlim([0 16]); ylim([-4 8]);
        title(sprintf('%s: polos %s', nomes{k}, mat2str(P{k})));
        xlabel('tempo [s]'); ylabel('\omega [rad/s]');
        if k == 1, legend('derivada da medida', 'real', 'observador', 'Location', 'best'); end
    end
end
r = struct('t', t, 'wver', wver, 'wdif', wdif, 'W', W, 'tabela', Tb, 'P', {P});
end

function wc = perfil(t)
% Velocidades das rodas [esquerda direita] em rad/s (ciclo de 8 s), igual ao Webots.
c = mod(t, 8);
if c < 0.5,        wc = [0 0];
elseif c < 2.5,    wc = 5 * (c - 0.5) / 2 * [1 1];   % acelerar
elseif c < 4,      wc = [5 5];                       % cruzeiro
elseif c < 5.5,    wc = [0 0];                       % paragem brusca
elseif c < 6.83,   wc = [-2 2];                      % rodar no lugar
else,              wc = [0 0];
end
end

%% ======================================================================
function e = sort_ev(e)
e = e(:); [~, i] = sortrows([real(e) imag(e)]); e = e(i);
end

function c = defaults(c, d)
f = fieldnames(d); for j = 1:numel(f), if ~isfield(c, f{j}), c.(f{j}) = d.(f{j}); end, end
end
