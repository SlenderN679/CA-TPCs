function out = kalman_aula1_students(parte, cfg)
%KALMAN_AULA1_STUDENTS  Filtro de Kalman - Aula 1 (escalar).  VERSAO DOS ALUNOS (completar os TODO).
%
%   A mesma sala ao longo da aula:
%   out = kalman_aula1_students('A')   Ex 1 - sala fechada: temperatura constante, um termometro (media recursiva)
%   out = kalman_aula1_students('B')   Ex 2 - fusao de dois sensores (uma so medida de cada)
%   out = kalman_aula1_students('C')   Ex 3 - sala com aquecedor (A_d, B_d, u) e janela aberta aos 30 min
%
%   cfg (opcional) muda os parametros, por exemplo:
%       kalman_aula1_students('C', struct('Q', 0.01))    % confia demais no modelo
%       kalman_aula1_students('C', struct('R', 0.1))     % confia demais no termometro
%
%   Notacao (a mesma dos observadores):
%       x_k = A_d*x_{k-1} + B_d*u_{k-1} + w_{k-1},   w ~ N(0, Q)
%       y_k = C*x_k + v_k,                           v ~ N(0, R)
%   Previsao:  xm = A_d*x + B_d*u          Pm = A_d*P*A_d' + Q        (xm = x^-_k, Pm = P^-_k)
%   Ganho:     L  = Pm*C' / (C*Pm*C' + R)                             (ganho de Kalman L_k)
%   Correcao:  x  = xm + L*(y - C*xm)      P  = (1 - L*C)*Pm
%
%   Controlo Avancado 2026/27 - Cristina P. Santos
if nargin < 1, parte = 'A'; end
if nargin < 2, cfg = struct(); end
switch upper(parte)
    case 'A', out = parteA(cfg);
    case 'B', out = parteB(cfg);
    case 'C', out = parteC(cfg);
    otherwise, error('Parte desconhecida: use ''A'', ''B'' ou ''C''.');
end
end

% =====================================================================================
function out = parteA(cfg)
% Ex 1: sala fechada, sem aquecimento: a temperatura e constante.
% Um termometro barato (desvio-padrao 2 graus) mede-a uma vez por minuto. Qual e a temperatura?
y = opt(cfg, 'y', [16.2 13.9 15.6 17.1 12.8 14.6 15.9 13.5 16.4 14.8]);
s = opt(cfg, 's', 2);  R = s^2;              % variancia do ruido do termometro: R = sigma^2 = 4

N = numel(y);
reg = zeros(N, 5);                           % [k L x P peso]
x = 0;                                       % (com L_1 = 1, o valor inicial nao interessa: x_1 = y_1)
for k = 1:N
    % >>> TODO A1: media recursiva (o ganho L e o peso da medida nova)
    % (a calcular aqui: L, x, P)
    L = 1/k;  
    x = x + L*(y(k) - x);
    P = R/k;  
    % <<< TODO A1
    if k == 1, peso = 1; else, peso = (R/(k-1)) / (R/(k-1) + R); end   % = P_{k-1}/(P_{k-1} + R)
    reg(k, :) = [k L x P peso];
end

fprintf('\nEx 1 - sala fechada, um termometro (sigma = %g -> R = %g)\n', s, R);
fprintf('   k    y_k      L_k     x^_k      P_k   P_{k-1}/(P_{k-1}+R)\n');
for k = 1:N
    fprintf('  %2d  %5.1f   %6.4f  %7.3f  %7.3f   %6.4f\n', k, y(k), reg(k,2), reg(k,3), reg(k,4), reg(k,5));
end
fprintf('  Media das %d medidas = %.3f  (a media recursiva da o mesmo)\n', N, mean(y));
fprintf('  L_k = 1/k = P_{k-1}/(P_{k-1}+R): a estimativa fica mais certa, a medida nova pesa menos.\n');

figure('Name', 'Ex 1 - termometro', 'Color', 'w');
subplot(2,1,1); plot(1:N, y, 'r+', 'MarkerSize', 9, 'LineWidth', 3); hold on; grid on
plot(1:N, reg(:,3), 'b-o', 'LineWidth', 4);
plot(1:N, reg(:,3) + 2*sqrt(reg(:,4)), 'b:', 1:N, reg(:,3) - 2*sqrt(reg(:,4)), 'b:', 'LineWidth', 4);
ylabel('temperatura [graus]'); legend('medida y_k', 'estimativa x^_k', '\pm 2\sigma', 'Location', 'southeast');
title('Ex 1: media recursiva das medidas do termometro');
subplot(2,1,2); stem(1:N, reg(:,2), 'filled', 'LineWidth', 3); grid on; ylabel('ganho L_k = 1/k'); xlabel('k'); ylim([0 1.05]);
out = struct('reg', reg, 'media', mean(y));
end

% =====================================================================================
function out = parteB(cfg)
% Ex 2: dois sensores medem a mesma distancia.
y1 = opt(cfg, 'y1', 2.10);  s1 = opt(cfg, 's1', 0.10);   % ultrassons: 2.10 m, desvio-padrao 0.10 m
y2 = opt(cfg, 'y2', 2.00);  s2 = opt(cfg, 's2', 0.05);   % infravermelho: 2.00 m, desvio-padrao 0.05 m
R1 = s1^2;  R2 = s2^2;          % variancias sigma1^2 e sigma2^2 (no filtro chama-se R: R1 = sigma1^2, R2 = sigma2^2)

% A primeira medida e a melhor estimativa que temos: x = y1, P = R1.
% A segunda medida corrige-a (correcao do Kalman com C = 1):
% >>> TODO B1: ganho L, estimativa x e variancia P depois de juntar y2
% (a calcular aqui: L, x, P)
x = y1; P = R1;
L = R1/(R1 + R2);
x = x + L*(y2 - y1);
P = (1 - L)*P;
% <<< TODO B1

fprintf('\nEx 2 - fusao de dois sensores\n');
fprintf('  sigma1^2 = R1 = %.4f   sigma2^2 = R2 = %.4f\n', R1, R2);
fprintf('  L = peso da medida nova (y2) = ganho de Kalman\n');
fprintf('  L = %.3f   x = %.3f m   P = %.4f m^2   (desvio-padrao %.3f m)\n', L, x, P, sqrt(P));
fprintf('  Verificacao: 1/P = 1/R1 + 1/R2 -> %.1f = %.1f\n', 1/P, 1/R1 + 1/R2);

xs = linspace(1.6, 2.5, 600);
g  = @(m, v) exp(-(xs - m).^2/(2*v)) / sqrt(2*pi*v);
figure('Name', 'Ex 2 - fusao', 'Color', 'w');
plot(xs, g(y1, R1), 'b', xs, g(y2, R2), 'r', xs, g(x, P), 'k', 'LineWidth', 4); grid on
legend(sprintf('ultrassons %.2f m (\\sigma = %.2f)', y1, s1), sprintf('infravermelho %.2f m (\\sigma = %.2f)', y2, s2), ...
       sprintf('fusao %.3f m (\\sigma = %.3f)', x, sqrt(P)), 'Location', 'northwest');
xlabel('distancia [m]'); ylabel('densidade de probabilidade');
title('Ex 2: a fusao e mais estreita (mais certa) do que cada sensor');
out = struct('L', L, 'x', x, 'P', P);
end

% =====================================================================================
function out = parteC(cfg)
% Ex 3: temperatura de uma sala (amostragem de 1 min) com um aquecedor ligado (u = 1).
%   x_k = 0.9*x_{k-1} + 2*u_{k-1} + w,  y_k = x_k + v   (equilibrio: x = 2/(1-0.9) = 20 graus)
Ad = 0.9; Bd = 2; C = 1; u = 1;
Q  = opt(cfg, 'Q', 0.5);        % incerteza do modelo (graus^2 por minuto)
R  = opt(cfg, 'R', 4);          % termometro barato: sigma = 2 graus
x  = opt(cfg, 'x0', 15);  P = opt(cfg, 'P0', 10);

% ---- parte 1: as 3 medidas do exercicio feito a mao ----
y = opt(cfg, 'y', [17.0 18.5 19.6]);
fprintf('\nEx 3 - sala com aquecedor (A_d = %.1f, B_d = %g, u = %g, Q = %g, R = %g)\n', Ad, Bd, u, Q, R);
fprintf('   k    y_k     x^-_k    P^-_k     L_k     x^_k     P_k\n');
reg = zeros(numel(y), 6);
for k = 1:numel(y)
    % >>> TODO C1: previsao com A_d, B_d e u (repare que A_d aparece ao quadrado em P)
    % (a calcular aqui: xm, Pm)
    xm = Ad*x + Bd*u;
    Pm = Ad*P*Ad' + Q;
    % <<< TODO C1
    L = Pm*C' / (C*Pm*C' + R);
    x = xm + L*(y(k) - C*xm);
    P = (1 - L*C)*Pm;
    reg(k, :) = [k xm Pm L x P];
    fprintf('  %2d  %5.1f  %7.3f  %7.3f  %6.4f  %7.3f  %7.3f\n', k, y(k), xm, Pm, L, x, P);
end

% ---- parte 2: 60 minutos simulados (a sala real tem uma janela aberta aos 30 min) ----
rng(opt(cfg, 'seed', 2));
N = 60; xr = 15; xh = opt(cfg, 'x0', 15); Ph = opt(cfg, 'P0', 10);
S = zeros(N, 5);                               % [real medida estimativa P apenasModelo]
xo = xh;
for k = 1:N
    perda = 0.5*(k > 30);                      % janela aberta: perde 0.5 graus/min (o modelo nao sabe!)
    xr = Ad*xr + Bd*u - perda + sqrt(Q)*randn;
    yk = xr + sqrt(R)*randn;
    xm = Ad*xh + Bd*u;  Pm = Ad*Ph*Ad' + Q;
    L  = Pm*C'/(C*Pm*C' + R);
    xh = xm + L*(yk - C*xm);  Ph = (1 - L*C)*Pm;
    xo = Ad*xo + Bd*u;                         % so o modelo (sem medidas)
    S(k, :) = [xr yk xh Ph xo];
end
figure('Name', 'Ex 3 - sala', 'Color', 'w');
t = 1:N;
subplot(2,1,1); plot(t, S(:,1), 'k', 'LineWidth', 4); hold on; grid on
plot(t, S(:,2), 'r.', 'MarkerSize', 12); plot(t, S(:,5), '--', 'Color', [0.5 0.5 0.5], 'LineWidth', 3);
plot(t, S(:,3), 'b', 'LineWidth', 4);
plot(t, S(:,3) + 2*sqrt(S(:,4)), 'b:', t, S(:,3) - 2*sqrt(S(:,4)), 'b:', 'LineWidth', 2);
xline(30, ':', 'janela aberta'); ylabel('temperatura [graus]');
legend('real', 'termometro y_k', 'so o modelo', 'Kalman x^_k', '\pm 2\sigma', 'Location', 'southeast');
title('Ex 3: o Kalman segue a sala real; so o modelo nao ve a janela aberta');
subplot(2,1,2); plot(t, abs(S(:,2) - S(:,1)), 'r.', t, abs(S(:,3) - S(:,1)), 'b', 'LineWidth', 3); grid on
ylabel('|erro| [graus]'); xlabel('tempo [min]'); legend('termometro', 'Kalman');
fprintf('  RMSE termometro = %.2f graus | RMSE Kalman = %.2f graus\n', ...
    sqrt(mean((S(:,2) - S(:,1)).^2)), sqrt(mean((S(:,3) - S(:,1)).^2)));
out = struct('reg', reg, 'sim', S);
end

% =====================================================================================
function v = opt(cfg, nome, def)
if isfield(cfg, nome), v = cfg.(nome); else, v = def; end
end
