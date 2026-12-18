function out = aula4_handson_students(parte, cfg)
%AULA4_HANDSON_STUDENTS  Observadores de ordem reduzida (minima) - VERSAO DOS ALUNOS (completar os TODO).
%
%   out = aula4_handson_students('A')   Ex 1 / Parte A: Ogata 10-8 (projeto do observador de ordem minima)
%   out = aula4_handson_students('B')   Ex 2 / Parte B: ruido no sensor - ordem reduzida vs ordem completa
%   out = aula4_handson_students('C')   Ex 3 / Parte C: Ogata 10-12 (regulador com observador de ordem minima)
%   out = aula4_handson_students('D')   Ex 4 / Parte D: bola-na-viga da aula 2 com observador de ordem reduzida
%   out = aula4_handson_students('tudo')
%   cfg (opcional): struct('plots',false), struct('polosObsC',[-4.5 -4.5]), struct('sigma',0.02), ...
%
% Notacao (slides): x = [xa; xb], xa = y medido, xb estimado. Matrizes do observador: Atil, Btil, Ftil (A~, B~, F~);
%   chapeu (_hat) so para estimativas; compensador do Ex 3: Ac, Bc, Cc, Dc.
%   xb_hat = eta + L*y,   eta' = Atil*eta + Btil*y + Ftil*u
%   Atil = Abb - L*Aab,   Btil = Atil*L + Aba - L*Aaa,   Ftil = Bb - L*Ba
% Requer Control System Toolbox. MATLAB R2020b ou mais recente.

if nargin < 1, parte = 'tudo'; end
if nargin < 2, cfg = struct; end
cfg = defaults(cfg, struct('plots', true, 'sigma', 0.01, 'seed', 1, ...
    'polosObsA', [-10 -10], 'polosObsC', [-10 -10], 'polosObsD', [-5 -5 -5]));
parte = upper(char(parte));
out = struct('cfg', cfg);
if any(strcmp(parte, {'A', 'TUDO'})), out.A = parteA(cfg); end
if any(strcmp(parte, {'B', 'TUDO'})), out.B = parteB(cfg); end
if any(strcmp(parte, {'C', 'TUDO'})), out.C = parteC(cfg); end
if any(strcmp(parte, {'D', 'TUDO'})), out.D = parteD(cfg); end
end

%% =========================================================================
function r = parteA(cfg)
% Ex 1 (slides do Exercicio Ogata 10-8): sistema de 3.a ordem, mede-se y = x1.
fprintf('\n===== PARTE A: observador de ordem minima (Ogata 10-8) =====\n');
A = [0 1 0; 0 0 1; -6 -11 -6];  B = [0; 0; 1];  C = [1 0 0];
K = [90 29 4];                               % do enunciado: polos -2 +- j2*sqrt(3), -6
%% ---- TODO A1 (a mao e aqui): particao do sistema
Aaa = [A(1,1)];  Aab = [A(1,2) A(1,3)];   % TODO A1: complete com os blocos da particao (feita a mao)
Aba = [A(2,1); A(3,1)];  Abb = [A(2,2) A(2,3); A(3,2) A(3,3)];
Ba  = [B(1)];  Bb  = [B(2); B(3)];
if isempty(Aaa) || isempty(Aab) || isempty(Abb) || isempty(Bb), error('Complete o TODO A1 (particao).'); end
%% ---- TODO A2: observabilidade do par (Abb, Aab) e ganho L por dualidade
assert(rank(obsv(Abb, Aab)) == 2, 'O par (Abb, Aab) nao e observavel.');
L = acker(Abb', Aab', cfg.polosObsA)';                                      % TODO A2: use acker por dualidade e compare com o valor a mao
if isempty(L), error('Complete o TODO A2 (L).'); end
%% ---- TODO A3: matrizes do observador na variavel eta
Atil = Abb - L*Aab;          % TODO A3: matrizes do observador em eta
Btil = Atil*L + Aba - L*Aaa;  
Ftil = Bb - L*Ba;         
fprintf('L = %s\nAtil = %s\nBtil = %s\nFtil = %s\n', mat2str(L.', 5), mat2str(Atil, 5), ...
    mat2str(Btil.', 5), mat2str(Ftil.', 5));
if isempty(Atil), error('Complete os TODO A1-A3 primeiro.'); end
assert(norm(poly(Atil) - poly(cfg.polosObsA)) < 1e-8, 'Os polos de Atil nao sao os pedidos.');

% Simulacao: regulador u = -K*xest com o observador de ordem minima.
% Estado aumentado z = [x; eta];  xest = [y; eta + L*y]
Ka = K(1); Kb = K(2:3);
Az = [A - B*(Ka + Kb*L)*C,  -B*Kb;
      (Btil - Ftil*(Ka + Kb*L))*C,  Atil - Ftil*Kb];
x0 = [1; 0.5; -0.5];
eta0 = -L*C*x0;                              % para que xb_hat(0) = 0
t = (0:0.005:4)';
% Comparacao: observador de ordem completa (polos -10, -10, -10) a observar a MESMA planta
% (corre em paralelo, nao entra na malha): w = [x; eta; xh]
Lf = acker(A', C', [-10 -10 -10])';
Aw = [Az, zeros(5,3); Lf*C - B*(Ka + Kb*L)*C, -B*Kb, A - Lf*C];
W = lsim(ss(Aw, zeros(8,1), eye(8), 0), zeros(size(t)), t, [x0; eta0; zeros(3,1)]);
X = W(:,1:3); y = X(:,1); XbH = W(:,4:5) + y*L.';
Xred = [y XbH];
Xfull = W(:,6:8);
% Para comparar o esforco de controlo: malha fechada com o observador completo
Af = [A, -B*K; Lf*C, A - B*K - Lf*C];
Zf = lsim(ss(Af, zeros(6,1), eye(6), 0), zeros(size(t)), t, [x0; zeros(3,1)]);
fprintf('Ordem completa: Lf = %s (3 polos, 3 integradores)\n', mat2str(Lf.', 5));
fprintf('max|u| (cada observador na sua malha): ordem minima = %.1f ; ordem completa = %.1f\n', ...
    max(abs(-(K*Xred.').')), max(abs(-(K*Zf(:,4:6).').')));
fprintf('Polos da malha fechada (ordem minima): %s\n', mat2str(sort_ev(eig(Az)).', 4));
if cfg.plots
    f = figure('Name', 'Parte A: ordem minima vs ordem completa', 'Color', 'k');
    nomes = {'x_1 = y (medido)', 'x_2', 'x_3'};
    for k = 1:3
        subplot(3,1,k); plot(t, X(:,k), 'g', t, Xred(:,k), 'c--', t, Xfull(:,k), 'r:', 'LineWidth', 2.5);
        grid on; ylabel(nomes{k});
        if k == 1, legend('real', 'ordem minima', 'ordem completa', 'Location', 'best'); end
    end
    xlabel('tempo [s]'); sgtitle(f, 'Parte A: os dois observadores a estimar a mesma planta (x_{hat}(0) = 0)');
end
r = struct('A', A, 'B', B, 'C', C, 'K', K, 'L', L, 'Atil', Atil, 'Btil', Btil, 'Ftil', Ftil, ...
    'Lf', Lf, 't', t, 'X', X, 'Xred', Xred, 'Xfull', Xfull, 'Az', Az, 'Af', Af, 'Aw', Aw);

%% ---- Pense nisto (Ex 1)
%% Q1.1 Porque e que o observador e de 2.a ordem se o sistema e de 3.a ordem?
% R: Pois é possível medir uma das variáveis de estado (x1), logo só é necessário estimar as outras duas (x2 e x3).
%% Q1.2 (a mao) Quanto vale L? E Atil, Btil, Ftil?
% R: L = [14 5]; Atil = [-14 1; -16 -6]; Btil = [-191 -260]; Ftil = [0 1].
%% Q1.3 Na figura, o que distingue logo de inicio a ordem minima da ordem completa?
% R: Na ordem mínima x1_hat = y desde o início, mas na ordem completa x1_hat parte de 0 e esse erro
%    passa para x2_hat e x3_hat, causando um pico inicial.
end

%% =========================================================================
function r = parteB(cfg)
% Ex 2: o mesmo sistema da Parte A, agora com ruido no sensor: y = x1 + v.
fprintf('\n===== PARTE B: ruido no sensor - ordem minima vs ordem completa =====\n');
A = [0 1 0; 0 0 1; -6 -11 -6];  B = [0; 0; 1];  C = [1 0 0];  K = [90 29 4];
Aaa = A(1,1); Aab = A(1,2:3); Aba = A(2:3,1); Abb = A(2:3,2:3); Ba = B(1); Bb = B(2:3);
casos = {'ordem completa (-10,-10,-10)', 'ordem minima (-10,-10)', 'ordem minima (-4,-4)'};
dt = 1e-3; t = (0:dt:6)'; N = numel(t);
rng(cfg.seed); v = cfg.sigma*randn(N,1);
x0 = [1; 0.5; -0.5];
Ad = expm(A*dt); Bd = (Ad - eye(3))/A*B;     % ZOH da planta (A invertivel)
res = cell(3,1);
for c = 1:3
    x = x0; X = zeros(N,3); XT = zeros(N,3); U = zeros(N,1);
    if c == 1
        Lf = acker(A', C', [-10 -10 -10])'; xh = zeros(3,1);
    else
        pl = [-10 -10]; if c == 3, pl = [-4 -4]; end
        L = acker(Abb', Aab', pl)'; Atil = Abb - L*Aab; Btil = Atil*L + Aba - L*Aaa; Ftil = Bb - L*Ba;
        eta = -L*(C*x0);
    end
    for k = 1:N
        y = C*x + v(k);
        if c == 1, xt = xh; else, xt = [y; eta + L*y]; end
        u = -K*xt;
        X(k,:) = x.'; XT(k,:) = xt.'; U(k) = u;
        x = Ad*x + Bd*u;
        if c == 1
            xh = xh + dt*(A*xh + B*u + Lf*(y - C*xh));
        else
            eta = eta + dt*(Atil*eta + Btil*y + Ftil*u);
        end
    end
    m = t > 1;
    res{c} = struct('nome', casos{c}, 'X', X, 'XT', XT, 'U', U, ...
        'rmse', sqrt(mean((X(m,:) - XT(m,:)).^2)), 'stdu', std(U(m)));
end
tab = table(cellfun(@(s) s.rmse(1), res), cellfun(@(s) s.rmse(2), res), cellfun(@(s) s.rmse(3), res), ...
    cellfun(@(s) s.stdu, res), 'VariableNames', {'RMSE_x1', 'RMSE_x2', 'RMSE_x3', 'std_u'}, 'RowNames', casos);
disp(tab);
if cfg.plots
    f = figure('Name', 'Parte B: ruido no sensor', 'Color', 'k');
    cores = {'r', 'c', [0 0.6 0]};
    subplot(2,1,1); hold on; grid on;
    for c = 1:3, plot(t, res{c}.XT(:,2) - res{c}.X(:,2), 'Color', cores{c}, 'LineWidth', 2.5); end
    ylabel('erro de x_2: x_{2,hat} - x_2'); ylim([-1.5 1.5]);
    legend(casos, 'Location', 'best');
    subplot(2,1,2); hold on; grid on;
    for c = 1:3, plot(t, res{c}.U, 'Color', cores{c}); end
    ylabel('u'); xlabel('tempo [s]');
    sgtitle(f, sprintf('Parte B: y = x_1 + ruido (\\sigma = %g)', cfg.sigma));
end
r = struct('t', t, 'v', v, 'res', {res}, 'tabela', tab);

%% ---- Pense nisto (Ex 2)
%% Q2.1 Antes de executar: qual dos dois observadores (completo ou minimo) sera mais afetado pelo ruido?
% R: O observador de ordem mínima será mais afetado pelo ruído, pois ele depende da saída medida diretamente.
%% Q2.2 Porque e que, com polos em -4, -4, o observador de ordem minima fica menos ruidoso?
% R: Com os polos mais próximos da origem, o observador de ordem mínima tem uma resposta mais lenta, o que ajuda a filtrar o ruído.
%% Q2.3 Quando escolher o de ordem completa?
% R: O observador de ordem completa deve ser escolhido quando a medida tem ruído significativo, pois na ordem completa todas as estimativas são filtradas por integradores.
end

%% =========================================================================
function r = parteC(cfg)
% Ex 3: regulador com observador de ordem minima (Ogata 10-12, G(s) = 10(s+2)/(s(s+4)(s+6))).
fprintf('\n===== PARTE C: regulador com observador de ordem minima (Ogata 10-12) =====\n');
A = [0 1 0; 0 0 1; 0 -24 -10];  B = [0; 10; -80];  C = [1 0 0];
Aaa = A(1,1); Aab = A(1,2:3); Aba = A(2:3,1); Abb = A(2:3,2:3); Ba = B(1); Bb = B(2:3);
%% ---- TODO C1: K por colocacao de polos e L do observador de ordem minima
K = acker(A, B, [-1+2i -1-2i -5]);      % TODO C1: polos -1+-j2 e -5
if isempty(K), error('Complete o TODO C1 (K).'); end
Ka = K(1); Kb = K(2:3);
casos = {cfg.polosObsC, [-4.5 -4.5]};
if isequal(cfg.polosObsC, [-4.5 -4.5]), casos = {[-10 -10], [-4.5 -4.5]}; end
t = (0:0.01:8)'; R = cell(2,1);
for c = 1:2
    L = acker(Abb', Aab', casos{c})';                                 % TODO C1: L para os polos casos{c}
    if isempty(L), error('Complete o TODO C1 (L).'); end
    Atil = Abb - L*Aab; 
    Btil = Atil*L + Aba - L*Aaa; 
    Ftil = Bb - L*Ba;
    %% ---- TODO C2: o observador-controlador como funcao de transferencia U(s)/(-Y(s))
    Ac = Atil - Ftil*Kb; 
    Bc = Btil - Ftil*(Ka+Kb*L); 
    Cc = -Kb; 
    Dc = -(Ka+Kb*L);      % TODO C2: Ac, Bc, Cc, Dc (matrizes do observador-controlador, slide 40)
    if isempty(Ac), error('Complete o TODO C2 (Ac, Bc, Cc, Dc).'); end
    Gc = tf(ss(Ac, Bc, -Cc, -Dc));
    pGc = pole(Gc);
    %% Malha fechada: [x; e] com e = xb - xb_hat  ->  [A-BK  B*Kb; 0  Abb-L*Aab]
    AA = [A-B*K  B*Kb; zeros(2,3)  Abb-L*Aab];                                 % TODO C3: matriz da dinamica [x; e]
    if isempty(AA), error('Complete o TODO C3 (matriz [x; e]).'); end
    Z = initial(ss(AA, zeros(5,1), eye(5), 0), [1; 0; 0; 1; 0], t);
    fprintf('Polos do observador %s: L = %s\n   Gc(s) = %s\n   polos de Gc: %s  %s\n', ...
        mat2str(casos{c}), mat2str(L.', 5), tfstr(Gc), mat2str(pGc.', 4), ...
        ternario(any(real(pGc) > 0), '<-- controlador INSTAVEL', '(controlador estavel)'));
    fprintf('   polos da malha fechada: %s\n', mat2str(sort_ev(eig(AA)).', 4));
    R{c} = struct('polos', casos{c}, 'L', L, 'Gc', Gc, 'polosGc', pGc, 'Z', Z, 'AA', AA);
end
fprintf('K = %s\n', mat2str(K, 5));
if cfg.plots
    f = figure('Name', 'Parte C: resposta a condicoes iniciais', 'Color', 'k');
    nomes = {'x_1 = y', 'x_2', 'x_3', 'e_1', 'e_2'};
    for k = 1:5
        subplot(3,2,k); plot(t, R{1}.Z(:,k), 'c', t, R{2}.Z(:,k), 'r--', 'LineWidth', 2.5); grid on;
        ylabel(nomes{k}); if k >= 4, xlabel('tempo [s]'); end
        if k == 1, legend(sprintf('obs. %s', mat2str(R{1}.polos)), sprintf('obs. %s', mat2str(R{2}.polos))); end
    end
    sgtitle(f, 'Parte C: x(0) = [1; 0; 0], e(0) = [1; 0]');
end
r = struct('A', A, 'B', B, 'K', K, 't', t, 'R', {R});

%% ---- Pense nisto (Ex 3)
%% Q3.1 (a mao) Qual a equacao caracteristica da malha fechada? Quantos polos tem?
% R: s^5 + 27s^4 + 255s^3 + 1025s^2 + 2000s + 2500 = 0: tem 5 polos.
%% Q3.2 Com o observador em -10, -10 o compensador Gc(s) tem um polo em +1.61. A malha fechada e estavel?
% R: Sim, pois o polo instável do compensador não afeta a estabilidade da malha fechada.
%% Q3.3 O que se perde ao passar para -4.5, -4.5?
% R: A resposta do sistema passa a ser mais lenta, mas o compensador fica estável.
end

%% =========================================================================
function r = parteD(cfg)
% Ex 4: bola-na-viga da aula 2. Mede-se so x1 (posicao da bola).
fprintf('\n===== PARTE D: bola-na-viga com observador de ordem reduzida =====\n');
p = struct('m', 0.2, 'r', 0.05, 'g', 9.81, 'I', 2e-4, 'J', 2);
den = p.J + p.I + p.m*p.r^2;
A = [0 1 0 0; 0 0 p.g 0; 0 0 0 1; p.m*p.g/den 0 p.m*p.g*p.r/den 0];
B = [0; 0; 0; -1/den];  C = [1 0 0 0];
K = acker(A, B, [-2+1j, -2-1j, -2, -2]);
%% ---- TODO D1: particao (xa = x1, xb = [x2; x3; x4])
Aaa = [A(1,1)]; Aab = [A(1,2), A(1,3), A(1,4)]; 
Aba = [A(2,1); A(3,1); A(4,1)]; Abb = [A(2,2) A(2,3) A(2,4); A(3,2) A(3,3) A(3,4); A(4,2) A(4,3) A(4,4)]; 
Ba = [B(1)]; Bb = [B(2); B(3); B(4)];
if isempty(Aab) || isempty(Abb), error('Complete o TODO D1 (particao).'); end
%% ---- TODO D2: ganho do observador de ordem reduzida (3 polos em -5)
assert(rank(obsv(Abb, Aab)) == 3);
Lr = acker(Abb', Aab', cfg.polosObsD)';
if isempty(Lr), error('Complete o TODO D2 (Lr).'); end
%% ---- TODO D3: matrizes do observador em eta
Atil = Abb - Lr*Aab;
Btil = Atil*Lr + Aba - Lr*Aaa; 
Ftil = Bb - Lr*Ba;
if isempty(Atil), error('Complete o TODO D3 (Atil, Btil, Ftil).'); end
fprintf('K = %s\nLr = %s\n', mat2str(K, 5), mat2str(Lr.', 5));
Ka = K(1); Kb = K(2:4);
Az = [A - B*(Ka + Kb*Lr)*C, -B*Kb; (Btil - Ftil*(Ka + Kb*Lr))*C, Atil - Ftil*Kb];
x0 = [0.1; 0.5; deg2rad(-5); deg2rad(2)];
t = (0:0.01:8)';
% Comparacao com a aula 2 (ordem completa, polos -5 -5 -5 -5) a observar a MESMA planta
Lf = acker(A', C', [-5 -5 -5 -5])';
Aw = [Az, zeros(7,4); Lf*C - B*(Ka + Kb*Lr)*C, -B*Kb, A - Lf*C];
W = lsim(ss(Aw, zeros(11,1), eye(11), 0), zeros(size(t)), t, [x0; -Lr*x0(1); zeros(4,1)]);
X = W(:,1:4); Xred = [X(:,1), W(:,5:7) + X(:,1)*Lr.'];
Xfull = W(:,8:11);
% Esforco de controlo com o observador completo na malha (aula 2)
Af = [A, -B*K; Lf*C, A - B*K - Lf*C];
Zf = lsim(ss(Af, zeros(8,1), eye(8), 0), zeros(size(t)), t, [x0; zeros(4,1)]);
ur = -(K*Xred.').'; uf = -(K*Zf(:,5:8).').';
fprintf('max|u|: ordem reduzida = %.2f N.m ; ordem completa (aula 2) = %.2f N.m\n', max(abs(ur)), max(abs(uf)));
fprintf('Integradores do observador: ordem reduzida = 3 ; ordem completa = 4\n');
if cfg.plots
    f = figure('Name', 'Parte D: bola-na-viga', 'Color', 'k');
    nomes = {'x [m]', 'x'' [m/s]', '\theta [graus]', '\theta'' [graus/s]'}; esc = [1 1 180/pi 180/pi];
    Xf4 = Zf(:,1:4);
    for k = 1:4
        subplot(2,2,k); plot(t, esc(k)*X(:,k), 'g', t, esc(k)*Xred(:,k), 'c--', t, esc(k)*Xfull(:,k), 'r:', 'LineWidth', 2.5);
        grid on; ylabel(nomes{k}); xlabel('tempo [s]');
        if k == 1, legend('real', 'ordem reduzida', 'ordem completa (aula 2)', 'Location', 'best'); end
    end
    sgtitle(f, 'Parte D: os dois observadores a estimar a mesma bola-na-viga'); %#ok<NASGU>
end
r = struct('A', A, 'B', B, 'K', K, 'Lr', Lr, 'Lf', Lf, 'Atil', Atil, 'Btil', Btil, 'Ftil', Ftil, ...
    't', t, 'X', X, 'Xred', Xred, 'Xfull', Xfull, 'Xf', Zf(:,1:4), 'ur', ur, 'uf', uf);

%% ---- Pense nisto (Ex 4)
%% Q4.1 Porque e que o observador da bola-na-viga tem ordem 3?
% R: O observador tem ordem 3 porque estamos a medir apenas a posição da bola (x1), logo é necessário estimar as outras três variáveis de estado (x2, x3 e x4).     
%% Q4.2 No codigo do ano passado o observador usava Lr*(Aab*xb - Aab*xb_hat). Porque e que isso nao se pode
%      implementar num sistema real?
% R: Porque em um sistema real, não temos acesso direto ao estado real (xb) para calcular a diferença com o estado estimado (xb_hat). 
%% Q4.3 Comparado com a aula 2, o que ganhamos e o que perdemos?
% R: Ganhamos uma redução na ordem do observador, o que pode levar a um menor esforço de controle e menos complexidade computacional. 
%    Perdemos a filtragem do ruído por integradores.
end

%% =========================================================================
function e = sort_ev(e)
e = e(:); [~, i] = sortrows([real(e) imag(e)]); e = e(i);
end
function s = tfstr(G)
[n, d] = tfdata(G, 'v');
s = sprintf('(%s) / (%s)', poly2str(n, 's'), poly2str(d, 's'));
s = regexprep(strtrim(s), '\s+', ' ');
end
function s = ternario(c, a, b)
if c, s = a; else, s = b; end
end
function c = defaults(c, d)
f = fieldnames(d);
for j = 1:numel(f), if ~isfield(c, f{j}), c.(f{j}) = d.(f{j}); end, end
end
