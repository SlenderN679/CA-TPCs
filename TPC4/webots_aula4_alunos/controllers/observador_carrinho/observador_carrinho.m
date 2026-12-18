function observador_carrinho
% OBSERVADOR_CARRINHO  Controlador MATLAB do Webots (pendulo invertido num carrinho).
% Observadores CA | Aula 4 | VERSAO DOS ALUNOS (completar os TODO W1-W3).
%
% Mede-se a posicao do carrinho x e o angulo do pendulo theta (2 sensores).
% O regulador u = -K*z precisa de z = [theta; x; theta'; x'].
% As velocidades sao estimadas por um de tres metodos (teclas):
%   1 -> observador de ORDEM REDUZIDA (2.a ordem, variavel eta)   [por omissao]
%   2 -> observador de ORDEM COMPLETA (4.a ordem)
%   3 -> DERIVADA NUMERICA da medida, (y_k - y_{k-1})/T
%   N -> liga/desliga o ruido dos sensores
%   D -> empurrao no pendulo (1 N durante 0.1 s)
% (clicar primeiro na vista 3D do Webots)
%
% Modo demo (usado por gera_media_aula4.m): se a variavel de ambiente AULA4_DEMO
% tiver uma pasta, o controlador percorre 4 fases de 6 s, grava webots_carrinho.mp4
% e webots_demo.mat nessa pasta e fecha o Webots.

TIME_STEP = wb_robot_get_basic_time_step();
T = TIME_STEP / 1000;                                   % [s]

motor = wb_robot_get_device('cart motor');
sx    = wb_robot_get_device('cart sensor');
sth   = wb_robot_get_device('pole sensor');
wb_position_sensor_enable(sx, TIME_STEP);
wb_position_sensor_enable(sth, TIME_STEP);
wb_keyboard_enable(TIME_STEP);
cart = wb_supervisor_node_get_from_def('CART');
pole = wb_supervisor_node_get_from_def('POLE');

% ----- Modelo linearizado (massa pontual na ponta), z = [theta; x; theta'; x'] -----
M = 2; m = 0.1; l = 0.5; g = 9.81; FMAX = 60;
A = zeros(4); A(1,3) = 1; A(2,4) = 1; A(3,1) = (M+m)*g/(M*l); A(4,1) = -m*g/M;
B = [0; 0; -1/(M*l); 1/M];
C = [1 0 0 0; 0 1 0 0];                                 % mede-se theta e x
K = place(A, B, [-2+2j, -2-2j, -3, -3.5]);              % regulador (dado)

% ----- Observador de ordem reduzida: xa = [theta; x] (medido), xb = [theta'; x'] -----
Aaa = A(1:2,1:2); Aab = A(1:2,3:4); Aba = A(3:4,1:2); Abb = A(3:4,3:4);
Ba = B(1:2); Bb = B(3:4);
% TODO W1 (a mao): escolha L (2x2) para que Abb - L*Aab tenha os polos -10, -10.
%         Dica: Aab = eye(2) e Abb = zeros(2). Nao precisa de acker!
L    = [10 0; 0 10];
% TODO W2: matrizes do observador na variavel eta (formulas dos slides)
Atil = Abb - L*Aab;  
Btil = Atil*L + Aba - L*Aaa;  
Ftil = Bb - L*Ba;
completo = ~isempty(L) && ~isempty(Atil) && ~isempty(Btil) && ~isempty(Ftil);
if ~completo
    fprintf('*** Complete W1-W3: ate la a tecla 1 (ordem reduzida) nao funciona. ***\n');
    L = zeros(2); Atil = zeros(2); Btil = zeros(2); Ftil = zeros(2,1);
end
% ----- Observador de ordem completa (para comparar) -----
Lf = place(A', C', [-10 -10.5 -11 -11.5])';

SIGMA = [0.004 0.002];                                  % ruido: theta [rad], x [m]
NOMES = {'ordem REDUZIDA (eta)', 'ordem COMPLETA', 'DERIVADA numerica'};
modo = 1 + 2*(~completo); ruido = false; tPush = -inf;

% ----- Modo demo -----
demoDir = getenv('AULA4_DEMO'); demo = ~isempty(demoDir) && isfolder(demoDir);
fases = {0  6 '1) ordem reduzida, sem ruido'    1 false;
         6 12 '2) ordem reduzida, COM ruido'    1 true;
        12 18 '3) derivada numerica, COM ruido' 3 true;
        18 24 '4) ordem completa, COM ruido'    2 true};
if demo
    wb_supervisor_movie_start_recording(fullfile(demoDir, 'webots_carrinho.mp4'), 1280, 720, 0, 90, 1, false);
end

% ----- Grafico -----
NJ = round(6 / T); buf = nan(NJ, 5);                    % [t thd_real thd_est u theta]
fig = [];
if usejava('awt')
    fig = figure('Name', 'Carrinho-pendulo: estimativa de theta''', 'Color', 'k');
    ax1 = subplot(3,1,1); hold(ax1, 'on'); grid(ax1, 'on');
    hR = plot(ax1, nan, nan, 'w', 'LineWidth', 1.5); hE = plot(ax1, nan, nan, 'b');
    ylabel(ax1, '\theta'' [rad/s]'); legend(ax1, 'real', 'estimada', 'Location', 'northwest');
    ax2 = subplot(3,1,2); grid(ax2, 'on'); hT = plot(ax2, nan, nan, 'm'); ylabel(ax2, '\theta [graus]');
    ax3 = subplot(3,1,3); grid(ax3, 'on'); hU = plot(ax3, nan, nan, 'r'); ylabel(ax3, 'u [N]'); xlabel(ax3, 'tempo [s]');
end

eta = []; xh = []; yAnt = []; reg = []; k = 0; j = 1;
while wb_robot_step(TIME_STEP) ~= -1
    t = wb_robot_get_time();
    y = [wb_position_sensor_get_value(sth); wb_position_sensor_get_value(sx)];
    if any(isnan(y)), continue, end
    yr = y;                                             % valor real (sem ruido)
    if demo
        j = find(t >= [fases{:,1}] & t < [fases{:,2}], 1);
        if isempty(j)
            wb_supervisor_movie_stop_recording();
            while ~wb_supervisor_movie_is_ready() && ~wb_supervisor_movie_failed()
                wb_robot_step(TIME_STEP);
            end
            falhou = wb_supervisor_movie_failed(); %#ok<NASGU>
            save(fullfile(demoDir, 'webots_demo.mat'), 'reg', 'fases', 'K', 'L', 'Lf', 'SIGMA', 'T', 'falhou');
            wb_supervisor_simulation_quit(0); break
        end
        modo = fases{j,4}; ruido = fases{j,5};
        if abs(t - (fases{j,1} + 3)) < T/2, tPush = t; end      % empurrao a meio de cada fase
    end
    if ruido, y = y + SIGMA(:) .* randn(2,1); end
    if isempty(eta)                                     % inicializacao: xb_hat(0) = 0
        eta = -L*y; xh = [y; 0; 0]; yAnt = y;
    end

    % ----- Estimativa do estado -----
    switch modo
        case 1, z = [y; eta + L*y];                     % xb_hat = eta + L*y
        case 2, z = xh;
        case 3, z = [y; (y - yAnt)/T];
    end
    u = max(-FMAX, min(FMAX, -K*z));
    wb_motor_set_force(motor, u);

    % ----- Atualizar os observadores (Euler, passo T) - correm sempre os dois -----
    eta = eta + T*(Atil*eta + Btil*y + Ftil*u);   % TODO W3: eta(k+1) = eta(k) + T*(eta' do observador)                             
    xh  = xh  + T*(A*xh + B*u + Lf*(y - C*xh));
    yAnt = y;

    % ----- Empurrao -----
    if t - tPush < 0.1, wb_supervisor_node_add_force(pole, [1 0 0], false); end

    % ----- Teclado -----
    key = wb_keyboard_get_key();
    while key > 0
        if key == double('1') && ~completo, key = double('3'); end
        if any(key == double('123')), modo = key - double('0'); fprintf('t = %5.1f s | %s\n', t, NOMES{modo});
        elseif key == double('N'), ruido = ~ruido; fprintf('t = %5.1f s | ruido %d\n', t, ruido);
        elseif key == double('D'), tPush = t; fprintf('t = %5.1f s | empurrao\n', t);
        end
        key = wb_keyboard_get_key();
    end

    % ----- Valores reais (supervisor) para comparar -----
    vc = wb_supervisor_node_get_velocity(cart); vp = wb_supervisor_node_get_velocity(pole);
    zr = [yr; vp(5); vc(1)];
    reg(end+1, :) = [t modo ruido zr.' z.' u]; %#ok<AGROW>
    buf = [buf(2:end,:); t zr(3) z(3) u rad2deg(yr(1))];
    k = k + 1;
    if mod(k, 5) == 0
        ok = ~isnan(buf(:,1)); e = buf(ok,3) - buf(ok,2);
        corModo = {[0.35 0.75 1], [1 0.45 0.45], [1 0.8 0.2]};     % reduzida azul, completa vermelho, derivada amarelo
        wb_supervisor_set_label(0, sprintf('%s  |  ruido %s', upper(NOMES{modo}), onoff(ruido)), 0.01, 0.01, 0.12, corModo{modo}, 0, 'Arial');
        wb_supervisor_set_label(1, sprintf('theta'' real %5.2f | estimada %5.2f rad/s | u = %5.1f N', zr(3), z(3), u), ...
            0.01, 0.09, 0.085, [1 1 1], 0, 'Arial');
        wb_supervisor_set_label(2, sprintf('RMSE theta'' (6 s) = %.3f rad/s  |  desvio-padrao de u = %.1f N', ...
            sqrt(mean(e.^2)), std(buf(ok,4))), 0.01, 0.15, 0.085, [1 1 1], 0, 'Arial');
        wb_supervisor_set_label(3, 'teclas: 1 reduzida | 2 completa | 3 derivada | N ruido | D empurrao', ...
            0.01, 0.93, 0.075, [1 1 1], 0, 'Arial');
        if demo, wb_supervisor_set_label(4, ['DEMO ' fases{j,3}], 0.01, 0.22, 0.1, [1 0.6 0.2], 0, 'Arial'); end
    end
    if mod(k, 10) == 0 && ~isempty(fig) && isgraphics(fig)
        set(hR, 'XData', buf(:,1), 'YData', buf(:,2)); set(hE, 'XData', buf(:,1), 'YData', buf(:,3));
        set(hT, 'XData', buf(:,1), 'YData', buf(:,5)); set(hU, 'XData', buf(:,1), 'YData', buf(:,4));
        ok = ~isnan(buf(:,1));
        if any(ok)
            xl = [buf(find(ok,1),1), t + 0.01]; xlim(ax1, xl); xlim(ax2, xl); xlim(ax3, xl);
            title(ax1, sprintf('%s | ruido %s', NOMES{modo}, onoff(ruido)));
        end
        drawnow limitrate;
    end
    if mod(k, 1000) == 0, save('resultados_carrinho.mat', 'reg', 'K', 'L', 'Lf', 'SIGMA', 'T'); end
end
end

function s = onoff(b)
if b, s = 'ligado'; else, s = 'desligado'; end
end
