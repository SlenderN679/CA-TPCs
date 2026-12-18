function kalman_carrinho
% KALMAN_CARRINHO  Controlador MATLAB do Webots: LQG no pendulo invertido num carrinho.
% Filtro de Kalman | Aula 2 | VERSAO DOS ALUNOS (completar os TODO).
%
% Mede-se theta e x com ruido (desvio-padrao 0.02 rad e 0.02 m). O regulador u = -K*x^
% precisa de x^ = [theta; x; theta'; x'], dado por um estimador DISCRETO (T = 10 ms):
%   correcao:  x^_k   = x^-_k + L*(y_k - C*x^-_k)
%   regulador: u_k    = -K*x^_k
%   previsao:  x^-_k+1 = A_d*x^_k + B_d*u_k
% Teclas (clicar primeiro na vista 3D):
%   1 -> Luenberger "rapido" (polos em -40: L escolhido a mao)
%   2 -> Kalman, q pequeno (2e-4): confia muito no modelo
%   3 -> Kalman, q grande  (1e-2): confia muito nos sensores
%   4 -> Kalman, q medio   (1e-3)                                [por omissao]
%   D -> empurrao no pendulo (1 N durante 0.1 s)
%
% Modo demo (gera_media_kalman.m): se a variavel de ambiente KALMAN2_DEMO tiver uma pasta,
% percorre 4 fases de 6 s, grava kalman2_carrinho.mp4 e kalman2_demo.mat e fecha o Webots.

TIME_STEP = wb_robot_get_basic_time_step();
T = TIME_STEP/1000;
motor = wb_robot_get_device('cart motor');
sx    = wb_robot_get_device('cart sensor');
sth   = wb_robot_get_device('pole sensor');
wb_position_sensor_enable(sx, TIME_STEP);
wb_position_sensor_enable(sth, TIME_STEP);
wb_keyboard_enable(TIME_STEP);
cart = wb_supervisor_node_get_from_def('CART');
pole = wb_supervisor_node_get_from_def('POLE');

% ----- Modelo linearizado (o mesmo da aula 4), z = [theta; x; theta'; x'] -----
M = 2; m = 0.1; l = 0.5; g = 9.81; FMAX = 60;
A = zeros(4); A(1,3) = 1; A(2,4) = 1; A(3,1) = (M+m)*g/(M*l); A(4,1) = -m*g/M;
B = [0; 0; -1/(M*l); 1/M];
C = [1 0 0 0; 0 1 0 0];
K = place(A, B, [-2+2j, -2-2j, -3, -3.5]);              % regulador (dado)
SIGMA = [0.02 0.02];  R = diag(SIGMA.^2);               % ruido dos sensores

% >>> TODO W1: modelo discreto (ZOH)
% (a calcular aqui: sysd, Ad, Bd)
error('Complete o TODO W1 (modelo discreto (ZOH)).');
% <<< TODO W1

% ----- os 4 estimadores -----
Ls = cell(1, 4);
Ls{1} = place(Ad', (C*Ad)', exp([-40 -41 -42 -43]*T))';  % Luenberger: polos escolhidos a mao
qs = [NaN 2e-4 1e-2 1e-3];
for i = 2:4
    Ls{i} = ganhoKalman(Ad, C, diag([0 0 qs(i) qs(i)/10]), R);
end
NOMES = {'LUENBERGER rapido (polos -40)', 'KALMAN q = 2e-4 (confia no modelo)', ...
         'KALMAN q = 1e-2 (confia nos sensores)', 'KALMAN q = 1e-3 (meio-termo)'};
CORES = {[1 0.45 0.45], [0.4 0.9 0.4], [0.35 0.75 1], [1 0.8 0.2]};
modo = 4; tPush = -inf;

demoDir = getenv('KALMAN2_DEMO'); demo = ~isempty(demoDir) && isfolder(demoDir);
fases = {0  6 '1) Luenberger rapido (polos -40)' 1;
         6 12 '2) Kalman q pequeno (2e-4)'       2;
        12 18 '3) Kalman q grande (1e-2)'        3;
        18 24 '4) Kalman q medio (1e-3)'         4};
if demo
    wb_supervisor_movie_start_recording(fullfile(demoDir, 'kalman2_carrinho.mp4'), 1280, 720, 0, 90, 1, false);
end

NJ = round(6/T); buf = nan(NJ, 5);                      % [t thd_real thd_est u theta]
fig = [];
if usejava('awt')
    fig = figure('Name', 'LQG: estimativa de theta'' e forca u', 'Color', 'w');
    ax1 = subplot(3,1,1); hold(ax1, 'on'); grid(ax1, 'on');
    hR = plot(ax1, nan, nan, 'k', 'LineWidth', 1.5); hE = plot(ax1, nan, nan, 'b');
    ylabel(ax1, '\theta'' [rad/s]'); legend(ax1, 'real', 'estimada', 'Location', 'northwest');
    ax2 = subplot(3,1,2); grid(ax2, 'on'); hT = plot(ax2, nan, nan, 'm'); ylabel(ax2, '\theta [graus]');
    ax3 = subplot(3,1,3); grid(ax3, 'on'); hU = plot(ax3, nan, nan, 'r'); ylabel(ax3, 'u [N]'); xlabel(ax3, 'tempo [s]');
end

xm = []; reg = []; k = 0; j = 1; rng(3);
while wb_robot_step(TIME_STEP) ~= -1
    t = wb_robot_get_time();
    yr = [wb_position_sensor_get_value(sth); wb_position_sensor_get_value(sx)];
    if any(isnan(yr)), continue, end
    if demo
        j = find(t >= [fases{:,1}] & t < [fases{:,2}], 1);
        if isempty(j)
            wb_supervisor_movie_stop_recording();
            while ~wb_supervisor_movie_is_ready() && ~wb_supervisor_movie_failed()
                wb_robot_step(TIME_STEP);
            end
            falhou = wb_supervisor_movie_failed(); %#ok<NASGU>
            save(fullfile(demoDir, 'kalman2_demo.mat'), 'reg', 'fases', 'K', 'Ls', 'SIGMA', 'T', 'falhou');
            wb_supervisor_simulation_quit(0); break
        end
        modo = fases{j,4};
        if abs(t - (fases{j,1} + 3)) < T/2, tPush = t; end
    end
    y = yr + SIGMA(:).*randn(2,1);                      % sensores com ruido
    if isempty(xm), xm = [y; 0; 0]; end
    L = Ls{modo};

    % >>> TODO W3: correcao, regulador e previsao
    % (a calcular aqui: xh, u, xm)
    error('Complete o TODO W3 (correcao, regulador e previsao).');
    % <<< TODO W3
    wb_motor_set_force(motor, u);

    if t - tPush < 0.1, wb_supervisor_node_add_force(pole, [1 0 0], false); end
    key = wb_keyboard_get_key();
    while key > 0
        if any(key == double('1234')), modo = key - double('0'); fprintf('t = %5.1f s | %s\n', t, NOMES{modo});
        elseif key == double('D'), tPush = t; fprintf('t = %5.1f s | empurrao\n', t);
        end
        key = wb_keyboard_get_key();
    end

    vc = wb_supervisor_node_get_velocity(cart); vp = wb_supervisor_node_get_velocity(pole);
    zr = [yr; vp(5); vc(1)];
    reg(end+1, :) = [t modo 1 zr.' xh.' u]; %#ok<AGROW>
    buf = [buf(2:end,:); t zr(3) xh(3) u rad2deg(yr(1))];
    k = k + 1;
    if mod(k, 5) == 0
        ok = ~isnan(buf(:,1)); e = buf(ok,3) - buf(ok,2);
        wb_supervisor_set_label(0, NOMES{modo}, 0.01, 0.01, 0.12, CORES{modo}, 0, 'Arial');
        wb_supervisor_set_label(1, sprintf('theta'' real %5.2f | estimada %5.2f rad/s | u = %5.1f N', zr(3), xh(3), u), ...
            0.01, 0.09, 0.085, [1 1 1], 0, 'Arial');
        wb_supervisor_set_label(2, sprintf('ultimos 6 s: RMSE theta'' = %.3f rad/s  |  desvio-padrao de u = %.1f N', ...
            sqrt(mean(e.^2)), std(buf(ok,4))), 0.01, 0.15, 0.085, [1 1 1], 0, 'Arial');
        wb_supervisor_set_label(3, 'teclas: 1 Luenberger | 2 Kalman q pequeno | 3 q grande | 4 q medio | D empurrao', ...
            0.01, 0.93, 0.075, [1 1 1], 0, 'Arial');
        if demo, wb_supervisor_set_label(4, ['DEMO ' fases{j,3}], 0.01, 0.22, 0.1, [1 0.6 0.2], 0, 'Arial'); end
    end
    if mod(k, 10) == 0 && ~isempty(fig) && isgraphics(fig)
        set(hR, 'XData', buf(:,1), 'YData', buf(:,2)); set(hE, 'XData', buf(:,1), 'YData', buf(:,3));
        set(hT, 'XData', buf(:,1), 'YData', buf(:,5)); set(hU, 'XData', buf(:,1), 'YData', buf(:,4));
        ok = ~isnan(buf(:,1));
        if any(ok)
            xl = [buf(find(ok,1),1), t + 0.01]; xlim(ax1, xl); xlim(ax2, xl); xlim(ax3, xl);
            title(ax1, NOMES{modo});
        end
        drawnow limitrate;
    end
    if mod(k, 1000) == 0, save('resultados_carrinho_kalman.mat', 'reg', 'K', 'Ls', 'SIGMA', 'T'); end
end
end

function L = ganhoKalman(Ad, C, Q, R)
% Ganho estacionario: iterar as equacoes de P e L ate convergir.
% >>> TODO W2: iterar Pm -> L -> P -> Pm
% (a calcular aqui: n, Pm, L, P)
error('Complete o TODO W2 (iterar Pm -> L -> P -> Pm).');
% <<< TODO W2
end
