function out = kalman_aula2_students(parte, cfg)
%KALMAN_AULA2_STUDENTS  Filtro de Kalman - Aula 2 (sintonizacao, matrizes, LQG).  VERSAO DOS ALUNOS (completar os TODO).
%
%   out = kalman_aula2_students('A')   Ex 4 - tensao constante: efeito de Q, R e P0 (100 medidas)
%   out = kalman_aula2_students('B')   Ex 5 - robo com GPS: posicao + velocidade (matrizes 2x2)
%   out = kalman_aula2_students('C')   Ex 6 - ganho estacionario L_inf: o Kalman e um observador
%   out = kalman_aula2_students('D')   Ex 7 - LQG: pendulo invertido num carrinho, u = -K*x^
%
%   Notacao (a mesma dos observadores):
%       x_k = A_d*x_{k-1} + B_d*u_{k-1} + w_{k-1},   w ~ N(0, Q)
%       y_k = C*x_k + v_k,                           v ~ N(0, R)
%   Previsao:  xm = A_d*x + B_d*u          Pm = A_d*P*A_d' + Q
%   Ganho:     L  = Pm*C' / (C*Pm*C' + R)
%   Correcao:  x  = xm + L*(y - C*xm)      P  = (I - L*C)*Pm
%   K fica reservado para o regulador (u = -K*x^).
%
%   Controlo Avancado 2026/27 - Cristina P. Santos

if nargin < 1, parte = 'A'; end
if nargin < 2, cfg = struct(); end
switch upper(parte)
    case 'A', out = parteA(cfg);
    case 'B', out = parteB(cfg);
    case 'C', out = parteC(cfg);
    case 'D', out = parteD(cfg);
    otherwise, error('Parte desconhecida: use ''A'', ''B'', ''C'' ou ''D''.');
end
end

% =====================================================================================
function out = parteA(cfg)
% Ex 4: tensao constante -0.37727 V, ruido do sensor com desvio-padrao 0.1 V.
rng(opt(cfg, 'seed', 1));
N = 100; xv = -0.37727; y = xv + 0.1*randn(1, N);       % randn: ruido GAUSSIANO
% casos [Q R P0] (x0 = 0 em todos)
casos = opt(cfg, 'casos', [1e-5 0.01 1;      % 1 referencia: R = sigma^2 (o valor certo)
                           1e-5 1    1;      % 2 R grande: confia pouco no sensor
                           1e-5 1e-4 1;      % 3 R pequeno: confia demais no sensor
                           1e-2 0.01 1;      % 4 Q grande: confia pouco no modelo
                           1e-5 0.01 0]);    % 5 P0 = 0: "tenho a certeza que x0 = 0"
nomes = {'1 referencia', '2 R grande', '3 R pequeno', '4 Q grande', '5 P0 = 0'};
nc = size(casos, 1);
X = zeros(nc, N); PP = zeros(nc, N); LL = zeros(nc, N);
for c = 1:nc
    Q = casos(c,1); R = casos(c,2); P = casos(c,3); x = 0;
    for k = 1:N
        xm = x;  Pm = P + Q;                  % A_d = 1, sem u
        L  = Pm/(Pm + R);
        x  = xm + L*(y(k) - xm);
        P  = (1 - L)*Pm;
        X(c,k) = x; PP(c,k) = P; LL(c,k) = L;
    end
end
fprintf('\nEx 4 - tensao constante: efeito de Q, R e P0 (x0 = 0, valor real %.5f V)\n', xv);
fprintf('  caso            Q        R       P0   | erro k=10   RMSE k>20   P_100      L_100\n');
for c = 1:nc
    fprintf('  %-13s %7.0e  %7.0e  %5g  |  %7.3f    %7.4f    %8.2e   %6.3f\n', nomes{c}, casos(c,:), ...
        X(c,10) - xv, sqrt(mean((X(c,21:end) - xv).^2)), PP(c,end), LL(c,end));
end
cores = lines(nc);
figure('Name', 'Ex 4 - Q, R e P0', 'Color', 'w');
subplot(2,2,[1 2]); plot(1:N, y, 'r+'); hold on; grid on; yline(xv, 'k--', 'LineWidth', 1.5);
for c = 1:nc, plot(1:N, X(c,:), 'Color', cores(c,:), 'LineWidth', 2); end
legend(['medidas', 'valor real', nomes], 'Location', 'eastoutside'); ylabel('tensao [V]');
title('Ex 4: mesmas medidas, cinco sintonizacoes');
subplot(2,2,3); for c = 1:nc, semilogy(1:N, max(PP(c,:), 1e-8), 'Color', cores(c,:), 'LineWidth', 2); hold on; end
grid on; ylabel('P_k'); xlabel('k'); title('covariancia do erro P_k');
subplot(2,2,4); for c = 1:nc, plot(1:N, LL(c,:), 'Color', cores(c,:), 'LineWidth', 2); hold on; end
grid on; ylabel('L_k'); xlabel('k'); title('ganho de Kalman L_k'); ylim([0 1]);
out = struct('X', X, 'P', PP, 'L', LL, 'y', y, 'casos', casos);
end

% =====================================================================================
function out = parteB(cfg)
% Ex 5: robo numa linha; o GPS mede so a posicao. Estado x = [posicao; velocidade].
% ---- parte 1: as 2 iteracoes feitas a mao (T = 1 s) ----
T  = 1;
% >>> TODO B1: matrizes do modelo de velocidade constante e da medida
% (a calcular aqui: Ad, C, Q, R)
error('Complete o TODO B1 (matrizes do modelo de velocidade constante e da medida).');
% <<< TODO B1
x = [0; 0]; P = eye(2); y = opt(cfg, 'y', [2 4]);
fprintf('\nEx 5 - posicao + velocidade (iteracoes feitas a mao)\n');
for k = 1:numel(y)
    % >>> TODO B2: as mesmas 5 equacoes, agora com matrizes
    % (a calcular aqui: xm, Pm, L, x, P)
    error('Complete o TODO B2 (as mesmas 5 equacoes, agora com matrizes).');
    % <<< TODO B2
    fprintf('  k = %d: y = %g\n', k, y(k));
    fprintf('    x^- = [%6.3f; %6.3f]   P^- = [%6.3f %6.3f; %6.3f %6.3f]\n', xm, Pm');
    fprintf('    L   = [%6.3f; %6.3f]   x^  = [%6.3f; %6.3f]   P = [%6.3f %6.3f; %6.3f %6.3f]\n', L, x, P');
end
fprintf('  -> a velocidade NAO e medida, mas o filtro estima-a (como um observador).\n');

% ---- parte 2: 30 s simulados (T = 0.1 s, GPS com desvio-padrao 1 m) ----
rng(opt(cfg, 'seed', 3));
T = 0.1; N = 300; Ad = [1 T; 0 1]; C = [1 0];
q = opt(cfg, 'q', 0.05);  Q = [0 0; 0 q];  R = opt(cfg, 'R', 1);
t = (1:N)*T;
vr = 1.0*(t <= 10) + 0.3*(t > 10 & t <= 20) + 1.5*(t > 20);    % velocidade real (muda!)
pr = cumsum(vr)*T;                                           % posicao real
yk = pr + sqrt(1)*randn(1, N);                               % GPS
x = [0; 0]; P = diag([10 10]); S = zeros(N, 5);
for k = 1:N
    xm = Ad*x;  Pm = Ad*P*Ad' + Q;
    L  = Pm*C'/(C*Pm*C' + R);
    x  = xm + L*(yk(k) - C*xm);  P = (eye(2) - L*C)*Pm;
    S(k, :) = [x' P(1,1) P(2,2) L(2)];
end
vder = [0 diff(yk)/T];                                       % "derivar o GPS" (como na aula 4)
figure('Name', 'Ex 5 - posicao e velocidade', 'Color', 'w');
subplot(3,1,1); plot(t, yk, 'r.', t, pr, 'k', t, S(:,1), 'b', 'LineWidth', 1.5); grid on
ylabel('posicao [m]'); legend('GPS y_k', 'real', 'Kalman', 'Location', 'northwest');
title('Ex 5: o GPS mede so a posicao');
subplot(3,1,2); plot(t, vder, 'Color', [1 0.7 0.7]); hold on; grid on
plot(t, vr, 'k', 'LineWidth', 2); plot(t, S(:,2), 'b', 'LineWidth', 2);
plot(t, S(:,2) + 2*sqrt(S(:,4)), 'b:', t, S(:,2) - 2*sqrt(S(:,4)), 'b:');
ylim([-2 4]); ylabel('velocidade [m/s]'); legend('derivada do GPS', 'real', 'Kalman', '\pm 2\sigma', 'Location', 'northwest');
subplot(3,1,3); semilogy(t, S(:,3), 'b', t, S(:,4), 'm', 'LineWidth', 1.5); grid on
ylabel('variancia'); xlabel('tempo [s]'); legend('P_{11} (posicao)', 'P_{22} (velocidade)');
fprintf('  RMSE velocidade: Kalman %.3f m/s | derivada do GPS %.2f m/s\n', ...
    sqrt(mean((S(51:end,2)' - vr(51:end)).^2)), sqrt(mean((vder(51:end) - vr(51:end)).^2)));
out = struct('S', S, 'vr', vr, 'pr', pr, 'y', yk);
end

% =====================================================================================
function out = parteC(cfg)
% Ex 6: A_d = 1, C = 1. Iterar P ate convergir -> ganho constante L_inf.
R = opt(cfg, 'R', 2); Qs = opt(cfg, 'Qs', [1 0.1]); N = 15;
fprintf('\nEx 6 - ganho estacionario (A_d = 1, C = 1, R = %g, P0 = 10)\n', R);
figure('Name', 'Ex 6 - ganho estacionario', 'Color', 'w');
Linf = zeros(size(Qs));
for i = 1:numel(Qs)
    Q = Qs(i); P = 10; Lk = zeros(1, N);
    for k = 1:N
        % >>> TODO C1: so as equacoes da covariancia e do ganho (nao precisam das medidas!)
        % (a calcular aqui: Pm, L, P)
        error('Complete o TODO C1 (so as equacoes da covariancia e do ganho (nao precisam das medidas!)).');
        % <<< TODO C1
        Lk(k) = L;
    end
    Linf(i) = L;
    Pm_formula = (Q + sqrt(Q^2 + 4*Q*R))/2;          % solucao de Pm^2 - Q*Pm - Q*R = 0
    fprintf('  Q = %-4g: L_%d = %.4f | formula: P^- = %.3f, L_inf = %.4f | polo do observador 1 - L_inf = %.3f\n', ...
        Q, N, L, Pm_formula, Pm_formula/(Pm_formula + R), 1 - L);
    subplot(1,2,1); plot(1:N, Lk, '-o', 'LineWidth', 2); hold on; grid on
end
subplot(1,2,1); xlabel('k'); ylabel('L_k'); legend(compose('Q = %g', Qs)); title('L_k converge para L_\infty');
try
    M = dlqe(1, 1, 1, Qs(1), R);                     % Control System Toolbox (opcional)
    fprintf('  dlqe(1,1,1,%g,%g) = %.4f  (o mesmo L_inf)\n', Qs(1), R, M);
catch
    fprintf('  (dlqe nao disponivel - nao faz mal, a iteracao chega)\n');
end
% observador com L constante = Kalman em regime estacionario
subplot(1,2,2); polos = 1 - Linf; plot(real(polos), imag(polos), 'bx', 'MarkerSize', 14, 'LineWidth', 3); hold on
th = linspace(0, 2*pi, 200); plot(cos(th), sin(th), 'k:'); axis equal; grid on; xlim([-1.1 1.1]); ylim([-1.1 1.1]);
for i = 1:numel(Qs), text(polos(i), 0.12, sprintf('Q = %g: z = %.2f', Qs(i), polos(i)), 'HorizontalAlignment', 'center'); end
title('polo do observador x^_k = (1-L)x^_{k-1} + L y_k'); xlabel('Re(z)'); ylabel('Im(z)');
out = struct('Linf', Linf, 'polos', 1 - Linf);
end

% =====================================================================================
function out = parteD(cfg)
% Ex 7: pendulo invertido num carrinho (o mesmo da aula 4). z = [theta; x; theta'; x'].
% Mede-se theta e x com ruido; o regulador u = -K*x^ precisa dos 4 estados.
M = 2; m = 0.1; l = 0.5; g = 9.81;
A = zeros(4); A(1,3) = 1; A(2,4) = 1; A(3,1) = (M+m)*g/(M*l); A(4,1) = -m*g/M;
B = [0; 0; -1/(M*l); 1/M];
C = [1 0 0 0; 0 1 0 0];
K = place(A, B, [-2+2j, -2-2j, -3, -3.5]);            % regulador (dado, aula 4)
T = 0.01;                                             % periodo de amostragem [s]
sig = opt(cfg, 'sig', [0.02 0.02]);                   % desvio-padrao dos sensores: theta [rad], x [m]
R = diag(sig.^2);

% >>> TODO D1: modelo discreto (ZOH)
% (a calcular aqui: sysd, Ad, Bd)
error('Complete o TODO D1 (modelo discreto (ZOH)).');
% <<< TODO D1

% Estimadores a comparar: um Luenberger "rapido" e o Kalman com tres valores de q
qs = opt(cfg, 'qs', [2e-4 1e-2 1e-3]);       % pequeno, grande, medio
Ls = {place(Ad', (C*Ad)', exp([-40 -41 -42 -43]*T))'};   % polos de (I-LC)A_d em exp(-40T)...
nomes = {'Luenberger polos -40'};
for i = 1:numel(qs)
    Qn = diag([0 0 qs(i) qs(i)/10]);                  % incerteza nas aceleracoes
    % >>> TODO D2: ganho estacionario do Kalman (iterar as equacoes de P e L)
    % (a calcular aqui: Pm, L, P)
    error('Complete o TODO D2 (ganho estacionario do Kalman (iterar as equacoes de P e L)).');
    % <<< TODO D2
    Ls{end+1} = L; %#ok<AGROW>
    nomes{end+1} = sprintf('Kalman q = %g', qs(i)); %#ok<AGROW>
end

fprintf('\nEx 7 - LQG no carrinho-pendulo (ruido: sigma_theta = %g rad, sigma_x = %g m)\n', sig);
fprintf('  estimador               |polos de (I-LC)A_d|      RMSE theta''  desvio u   max theta empurrao\n');
res = zeros(numel(Ls), 3); figure('Name', 'Ex 7 - LQG', 'Color', 'w');
cores = [0.85 0.2 0.2; 0.2 0.6 0.2; 0.1 0.4 0.85; 0.95 0.6 0.1];
for i = 1:numel(Ls)
    [lg, ok] = simula(Ls{i}, Ad, Bd, C, K, sig, T, opt(cfg, 'seed', 3));
    e = lg(:,8) - lg(:,4); sel = lg(:,1) > 1 & (lg(:,1) < 4 | lg(:,1) > 5);
    res(i, :) = [sqrt(mean(e(sel).^2)), std(lg(sel,10)), max(abs(lg(lg(:,1) > 4, 2)))*180/pi];
    fprintf('  %-22s  %-24s  %6.3f      %5.2f N     %5.1f graus %s\n', nomes{i}, ...
        mat2str(round(abs(eig(Ad - Ls{i}*C*Ad))', 3)), res(i,:), tern(ok, '', '(CAIU!)'));
    subplot(2,1,1); plot(lg(:,1), lg(:,8), 'Color', cores(i,:)); hold on
    subplot(2,1,2); plot(lg(:,1), lg(:,10), 'Color', cores(i,:)); hold on
end
subplot(2,1,1); plot(lg(:,1), lg(:,4), 'k', 'LineWidth', 2); grid on; ylim([-2 2]);
ylabel('\theta'' [rad/s]'); legend([nomes, {'real'}], 'Location', 'eastoutside'); title('Ex 7: empurrao em t = 4 s');
subplot(2,1,2); grid on; ylabel('u [N]'); xlabel('tempo [s]'); ylim([-30 30]);
legend(nomes, 'Location', 'eastoutside');
out = struct('L', {Ls}, 'nomes', {nomes}, 'res', res, 'Ad', Ad, 'Bd', Bd, 'K', K);
end

function [lg, ok] = simula(L, Ad, Bd, C, K, sig, T, seed)
% Pendulo nao linear (Euler, dt = 1 ms). Empurrao de 1 N no pendulo em t = 4 s durante 0.1 s.
rng(seed); M = 2; m = 0.1; l = 0.5; g = 9.81;
s = [0.1; 0; 0; 0]; N = round(8/T); lg = zeros(N, 10); xm = [];
for k = 1:N
    t = (k-1)*T;
    y = s(1:2) + sig(:).*randn(2,1);
    if isempty(xm), xm = [y; 0; 0]; end
    % >>> TODO D3: correcao (com y_k), regulador, previsao para k+1
    % (a calcular aqui: xh, u, xm)
    error('Complete o TODO D3 (correcao (com y_k), regulador, previsao para k+1).');
    % <<< TODO D3
    lg(k, :) = [t s' xh' u];
    Fp = 1.0*(t >= 4 && t < 4.1);
    for j = 1:10
        th = s(1); thd = s(3); den = M + m*sin(th)^2;
        xdd  = (u + m*sin(th)*(l*thd^2 - g*cos(th)))/den;
        thdd = (-u*cos(th) - m*l*thd^2*sin(th)*cos(th) + (M+m)*g*sin(th))/(l*den) + Fp*cos(th)/(m*l);
        s = s + 1e-3*[s(3); s(4); thdd; xdd];
    end
    if abs(s(1)) > pi/2, lg = lg(1:k, :); ok = false; return, end
end
ok = true;
end

% =====================================================================================
function v = opt(cfg, nome, def)
if isfield(cfg, nome), v = cfg.(nome); else, v = def; end
end
function r = tern(c, a, b)
if c, r = a; else, r = b; end
end
