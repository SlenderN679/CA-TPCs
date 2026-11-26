function observador_pioneer
% OBSERVADOR_PIONEER  Controlador MATLAB do Webots (Pioneer 3-DX).
% Observadores CA | Aula 3 | Completar os TODOs 1 e 2 (procurar SUBSTITUIR).
%
% O robo percorre um ciclo de 8 s: acelera, anda a velocidade constante,
% trava a fundo, roda no lugar. So se mede o angulo de cada roda (encoder,
% com ruido e 500 contagens por volta). Um observador estima a velocidade.
%
% Teclas (clicar primeiro na janela 3D do Webots):
%   1, 2, 3, 4 -> polos do observador: lento, medio, rapido, demasiado rapido
%   R          -> liga/desliga o ruido do encoder
%
% O texto na vista 3D mostra os polos, as velocidades e o RMSE. Se o MATLAB tiver
% ecra, abre-se tambem um grafico. Resultados em resultados_pioneer.mat.

TIME_STEP = wb_robot_get_basic_time_step();
T = TIME_STEP / 1000;                                 % [s]

motor = [wb_robot_get_device('left wheel'), wb_robot_get_device('right wheel')];
enc   = [wb_robot_get_device('left wheel sensor'), wb_robot_get_device('right wheel sensor')];
for i = 1:2
    wb_motor_set_position(motor(i), inf);             % controlo em velocidade
    wb_motor_set_velocity(motor(i), 0);
    wb_position_sensor_enable(enc(i), TIME_STEP);
end
wb_keyboard_enable(TIME_STEP);

% ----- Observador: modelo de velocidade constante, x = [theta; omega] -----
Ad = [1 T; 0 1];  Cd = [1 0];
POLOS = {[-2 -3], [-6 -8], [-20 -25], [-80 -90]};
NOMES = {'lento', 'medio', 'rapido', 'demasiado rapido'};
GANHOS = cell(size(POLOS));
for k = 1:numel(POLOS)
    %% ---- TODO 1: mapear os polos continuos para z e calcular o ganho (dualidade)
    GANHOS{k} = place(Ad', Cd', exp(POLOS{k}*T))';                          % SUBSTITUIR
end
sel = 3;  L = GANHOS{sel};
SIGMA = 0.02;  q = 2*pi / 500;  ruido = true;         % ruido [rad] e resolucao do encoder

% ----- Registo e grafico (janela de 8 s) -----
NJ = round(8 / T);
buf = nan(NJ, 4);                                     % [t, omega real, derivada, estimada]
temGrafico = usejava('awt');                          % sem ecra, so o texto no Webots
fig = [];
if temGrafico
fig = figure('Name', 'Pioneer: velocidade da roda esquerda', 'Color', 'w');
ax1 = subplot(2, 1, 1); hold(ax1, 'on'); grid(ax1, 'on');
hD = plot(ax1, nan, nan, 'Color', [.8 .8 .8]);
hR = plot(ax1, nan, nan, 'k', 'LineWidth', 1.5);
hE = plot(ax1, nan, nan, 'b', 'LineWidth', 1.2);
ylabel(ax1, '\omega [rad/s]'); ylim(ax1, [-4 8]);
legend(ax1, 'derivada da medida', 'real', 'observador', 'Location', 'northwest');
ax2 = subplot(2, 1, 2); grid(ax2, 'on'); hold(ax2, 'on');
hErr = plot(ax2, nan, nan, 'r');
ylabel(ax2, 'erro [rad/s]'); xlabel(ax2, 'tempo [s]'); ylim(ax2, [-3 3]);
end

xh = zeros(2, 2);                                     % uma coluna por roda
reg = [];                                             % [t sel ruido theta_real(2) y(2) omega_real(2) omega_est(2)]
k = 0; th0 = []; thAnt = []; yAnt = [];
while wb_robot_step(TIME_STEP) ~= -1
    t = wb_robot_get_time();
    th = [wb_position_sensor_get_value(enc(1)), wb_position_sensor_get_value(enc(2))];
    if any(isnan(th)), continue, end
    if isempty(th0)
        th0 = th; thAnt = zeros(1, 2); yAnt = zeros(1, 2);
    end
    thr = th - th0;                                   % angulo real (sem ruido)
    if ruido
        y = round((thr + SIGMA * randn(1, 2)) / q) * q;   % o que o encoder mede
    else
        y = thr;
    end
    wReal = (thr - thAnt) / T;  wDif = (y - yAnt) / T;
    wEst = xh(2, :);                                  % estimativa desta amostra

    % ----- Observador preditor: so usa a medida y -----
    %% ---- TODO 2: acrescentar a correcao pela inovacao y - Cd*xh
    xh = Ad * xh + L * (y - Cd * xh);                  % SUBSTITUIR

    % ----- Teclado -----
    key = wb_keyboard_get_key();
    while key > 0
        if key >= double('1') && key <= double('4')
            sel = key - double('0'); L = GANHOS{sel};
            fprintf('t = %5.1f s | polos %s (%s) | L = %s\n', t, ...
                mat2str(POLOS{sel}), NOMES{sel}, mat2str(L.', 3));
        elseif key == double('R')
            ruido = ~ruido; fprintf('t = %5.1f s | ruido %s\n', t, mat2str(ruido));
        end
        key = wb_keyboard_get_key();
    end

    % ----- Comando das rodas -----
    wc = perfil(t);
    wb_motor_set_velocity(motor(1), wc(1));
    wb_motor_set_velocity(motor(2), wc(2));

    % ----- Registo e grafico -----
    reg(end+1, :) = [t sel ruido thr y wReal wEst]; %#ok<AGROW>
    buf = [buf(2:end, :); t wReal(1) wDif(1) wEst(1)];
    thAnt = thr; yAnt = y; k = k + 1;
    if mod(k, 4) == 0
        ok = ~isnan(buf(:,1)); e = buf(ok, 4) - buf(ok, 2);
        wb_supervisor_set_label(0, sprintf('Polos %s (%s)   |   ruido %s', mat2str(POLOS{sel}), ...
            NOMES{sel}, onoff(ruido)), 0.01, 0.01, 0.065, [1 1 1], 0, 'Arial');
        wb_supervisor_set_label(1, sprintf('roda esq.:  real %5.2f   observador %5.2f   derivada %5.2f  rad/s', ...
            wReal(1), wEst(1), wDif(1)), 0.01, 0.08, 0.055, [1 0.9 0.5], 0, 'Lucida Console');
        wb_supervisor_set_label(2, sprintf('RMSE do observador (8 s): %.2f rad/s', sqrt(mean(e.^2))), ...
            0.01, 0.14, 0.055, [0.6 0.85 1], 0, 'Lucida Console');
        wb_supervisor_set_label(3, 'teclas 1-4: polos   R: ruido   (clicar primeiro na vista 3D)', ...
            0.01, 0.94, 0.05, [1 1 1], 0, 'Arial');
    end
    if mod(k, 8) == 0 && ~isempty(fig) && isgraphics(fig)
        set(hD, 'XData', buf(:,1), 'YData', buf(:,3));
        set(hR, 'XData', buf(:,1), 'YData', buf(:,2));
        set(hE, 'XData', buf(:,1), 'YData', buf(:,4));
        set(hErr, 'XData', buf(:,1), 'YData', buf(:,4) - buf(:,2));
        ok = ~isnan(buf(:,1));
        if any(ok)
            xlim(ax1, [buf(find(ok, 1), 1), t + 0.01]); xlim(ax2, xlim(ax1));
            e = buf(ok, 4) - buf(ok, 2);
            title(ax1, sprintf('polos %s (%s) | ruido %s | RMSE (8 s) = %.3f rad/s', ...
                mat2str(POLOS{sel}), NOMES{sel}, mat2str(ruido), sqrt(mean(e.^2))));
        end
        drawnow limitrate;
    end
    if mod(k, round(10 / T)) == 0
        save('resultados_pioneer.mat', 'reg', 'POLOS', 'NOMES', 'T', 'SIGMA', 'q');
    end
end

end

function s = onoff(b)
if b, s = 'ligado'; else, s = 'desligado'; end
end

function wc = perfil(t)
% Velocidades das rodas [esquerda direita] em rad/s (ciclo de 8 s).
c = mod(t, 8);
if c < 0.5,        wc = [0 0];
elseif c < 2.5,    wc = 5 * (c - 0.5) / 2 * [1 1];   % acelerar
elseif c < 4,      wc = [5 5];                       % cruzeiro
elseif c < 5.5,    wc = [0 0];                       % paragem brusca
elseif c < 6.83,   wc = [-2 2];                      % rodar no lugar
else,              wc = [0 0];
end
end
