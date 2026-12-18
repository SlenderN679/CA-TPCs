function kalman_carro
% KALMAN_CARRO  Controlador MATLAB do Webots: carro numa linha com GPS ruidoso.
% Filtro de Kalman | Aula 1 | VERSAO DOS ALUNOS (completar os TODO).
%
% Estado (1D): x = posicao do carro [m].  Entrada: u = velocidade comandada [m/s].
%   Modelo:  x_k = x_{k-1} + T*u_{k-1} + w      (A_d = 1, B_d = T)
%   Medida:  y_k = x_k + v   (GPS, 10 Hz, desvio-padrao 0.15 m)
% A previsao corre a 100 Hz (T = 10 ms); a correcao so quando chega um GPS (de 10 em 10 passos).
% Na zona de GELO (azul) o carro anda a metade do comando: o modelo erra e o GPS corrige.
%
% Esferas na vista 3D:  vermelha = GPS | cinzenta = so o modelo (odometria) | verde = Kalman (+ barra = +-2 sigma)
% Teclas (clicar primeiro na vista 3D):
%   G -> liga/desliga o GPS (tunel)
%   R -> R usado no filtro: certo (0.15^2) / muito pequeno (/100) / muito grande (x1000)
%
% Modo demo (gera_media_kalman.m): se a variavel de ambiente KALMAN1_DEMO tiver uma pasta,
% percorre 5 fases (36 s), grava kalman1_carro.mp4 e kalman1_demo.mat nessa pasta e fecha o Webots.

TIME_STEP = wb_robot_get_basic_time_step();
T = TIME_STEP/1000;                              % [s]
motor = wb_robot_get_device('motor');
sx    = wb_robot_get_device('sensor');
wb_position_sensor_enable(sx, TIME_STEP);
wb_motor_set_position(motor, inf); wb_motor_set_velocity(motor, 0);
wb_keyboard_enable(TIME_STEP);
X0 = -2.5;                                       % posicao inicial do carro no mundo
mk.gps  = wb_supervisor_node_get_field(wb_supervisor_node_get_from_def('GPS_MARK'), 'translation');
mk.odo  = wb_supervisor_node_get_field(wb_supervisor_node_get_from_def('ODO_MARK'), 'translation');
mk.kf   = wb_supervisor_node_get_field(wb_supervisor_node_get_from_def('KF_MARK'), 'translation');
mk.band = wb_supervisor_node_get_field(wb_supervisor_node_get_from_def('KF_BAND'), 'translation');
mk.sc   = wb_supervisor_node_get_field(wb_supervisor_node_get_from_def('KF_BAND_T'), 'scale');

SIGMA_GPS = 0.15;  R0 = SIGMA_GPS^2;             % variancia do GPS
SIGMA_V   = 0.5;   Q  = (SIGMA_V*T)^2;            % incerteza do modelo, por passo
GELO = [-1.5 -0.5];                               % zona de gelo [m]
NOMES_R = {'R certo', 'R muito PEQUENO (so GPS)', 'R muito GRANDE (so modelo)'};
FATOR_R = [1 0.01 1000];
gpsOn = true; modoR = 1;

demoDir = getenv('KALMAN1_DEMO'); demo = ~isempty(demoDir) && isfolder(demoDir);
fases = {0  10 '1) Kalman normal (passa no gelo)'    true  1;
        10  16 '2) tunel: sem GPS'                    false 1;
        16  22 '3) o GPS volta'                       true  1;
        22  29 '4) R muito pequeno: confia so no GPS' true  2;
        29  36 '5) R muito grande: confia so no modelo' true 3};
if demo
    wb_supervisor_movie_start_recording(fullfile(demoDir, 'kalman1_carro.mp4'), 1280, 720, 0, 90, 1, false);
end

% ----- estado do filtro -----
xh = X0 + 0.3;  P = 0.1;          % estimativa inicial (errada 30 cm) e a sua variancia
xo = X0;                          % so o modelo (odometria)
y = NaN; L = 0; u = 0; reg = []; k = 0; j = 1; rng(1);

fig = [];
if usejava('awt')
    fig = figure('Name', 'Kalman aula 1 - carro com GPS', 'Color', 'w');
    a1 = subplot(3,1,1); hold(a1, 'on'); grid(a1, 'on'); ylabel(a1, 'x [m]');
    hR = plot(a1, nan, nan, 'k', 'LineWidth', 2); hG = plot(a1, nan, nan, 'r.', 'MarkerSize', 8);
    hO = plot(a1, nan, nan, '--', 'Color', [0.5 0.5 0.5]); hK = plot(a1, nan, nan, 'g', 'LineWidth', 2);
    legend(a1, 'real', 'GPS', 'so modelo', 'Kalman', 'Location', 'northwest');
    a2 = subplot(3,1,2); hold(a2, 'on'); grid(a2, 'on'); ylabel(a2, 'erro [m]');
    hEG = plot(a2, nan, nan, 'r.'); hEK = plot(a2, nan, nan, 'g', 'LineWidth', 2);
    hB1 = plot(a2, nan, nan, 'g:'); hB2 = plot(a2, nan, nan, 'g:'); ylim(a2, [-0.6 0.6]);
    a3 = subplot(3,1,3); grid(a3, 'on'); hP = plot(a3, nan, nan, 'b', 'LineWidth', 1.5);
    ylabel(a3, '2\sigma = 2\surd P [m]'); xlabel(a3, 'tempo [s]');
end

while wb_robot_step(TIME_STEP) ~= -1
    t = wb_robot_get_time(); k = k + 1;
    xr = X0 + wb_position_sensor_get_value(sx);           % posicao real (para comparar)
    if isnan(xr), continue, end
    if demo
        j = find(t >= [fases{:,1}] & t < [fases{:,2}], 1);
        if isempty(j)
            wb_motor_set_velocity(motor, 0);
            wb_supervisor_movie_stop_recording();
            while ~wb_supervisor_movie_is_ready() && ~wb_supervisor_movie_failed()
                wb_robot_step(TIME_STEP);
            end
            falhou = wb_supervisor_movie_failed(); %#ok<NASGU>
            save(fullfile(demoDir, 'kalman1_demo.mat'), 'reg', 'fases', 'Q', 'R0', 'T', 'GELO', 'falhou');
            wb_supervisor_simulation_quit(0); break
        end
        gpsOn = fases{j,4}; modoR = fases{j,5};
        tc = t;                                            % perfil: +0.3 (0-14 s), -0.3 (14-28 s), +0.3
    else
        tc = mod(t, 28);
    end
    R = R0*FATOR_R(modoR);

    % ----- GPS: uma medida de 10 em 10 passos (10 Hz) -----
    haGPS = gpsOn && mod(k, 10) == 1;
    if haGPS, y = xr + SIGMA_GPS*randn; end

    % >>> TODO W2: correcao (so quando ha GPS)
    % (a calcular aqui: L, xh, P)
    if haGPS
        L = P/(P + R);
        xh = xh + L*(y - xh);
        P = (1 - L)*P;
    else
        L = 0;
    end
    % <<< TODO W2

    % ----- comando de velocidade e carro real (no gelo anda a metade) -----
    if tc < 14 || tc >= 28, u = 0.3; else, u = -0.3; end
    fr = 1; if xr >= GELO(1) && xr <= GELO(2), fr = 0.5; end
    wb_motor_set_velocity(motor, u*fr);

    reg(end+1, :) = [t j xr tern(haGPS, y, NaN) xo xh P L u gpsOn R]; %#ok<AGROW>

    % >>> TODO W1: previsao para o passo seguinte (A_d = 1, B_d = T)
    % (a calcular aqui: xh, P)
    xh = xh + T*u;
    P = P + Q;
    % <<< TODO W1
    xo = xo + T*u;

    % ----- teclado -----
    key = wb_keyboard_get_key();
    while key > 0
        if key == double('G'), gpsOn = ~gpsOn; fprintf('t = %5.1f s | GPS %d\n', t, gpsOn);
        elseif key == double('R'), modoR = mod(modoR, 3) + 1; fprintf('t = %5.1f s | %s\n', t, NOMES_R{modoR});
        end
        key = wb_keyboard_get_key();
    end

    % ----- marcadores 3D e etiquetas -----
    if mod(k, 2) == 0
        if ~isnan(y), wb_supervisor_field_set_sf_vec3f(mk.gps, [y 0 0.55]); end
        wb_supervisor_field_set_sf_vec3f(mk.odo, [xo 0 0.75]);
        wb_supervisor_field_set_sf_vec3f(mk.kf,  [xh 0 0.95]);
        wb_supervisor_field_set_sf_vec3f(mk.band, [xh 0 0.95]);
        wb_supervisor_field_set_sf_vec3f(mk.sc, [max(4*sqrt(P), 0.01) 1 1]);
    end
    if mod(k, 5) == 0
        cor = tern(gpsOn, [0.3 1 0.3], [1 0.6 0.2]);
        wb_supervisor_set_label(0, sprintf('GPS %s  |  %s', tern(gpsOn, 'LIGADO', 'DESLIGADO (tunel)'), upper(NOMES_R{modoR})), ...
            0.01, 0.01, 0.12, cor, 0, 'Arial');
        wb_supervisor_set_label(1, sprintf('real %5.2f | GPS %5.2f | so modelo %5.2f | Kalman %5.2f m   (2 sigma = %.2f m)', ...
            xr, y, xo, xh, 2*sqrt(P)), 0.01, 0.09, 0.08, [1 1 1], 0, 'Arial');
        noGelo = xr >= GELO(1) && xr <= GELO(2);
        wb_supervisor_set_label(2, tern(noGelo, 'NO GELO: o carro anda a metade do comando (o modelo nao sabe)', ''), ...
            0.01, 0.15, 0.08, [0.6 0.85 1], 0, 'Arial');
        wb_supervisor_set_label(3, 'vermelho = GPS | cinzento = so modelo | verde = Kalman (barra = +-2 sigma) | teclas: G GPS, R', ...
            0.01, 0.93, 0.07, [1 1 1], 0, 'Arial');
        if demo, wb_supervisor_set_label(4, ['DEMO ' fases{j,3}], 0.01, 0.21, 0.1, [1 0.6 0.2], 0, 'Arial'); end
    end
    if mod(k, 10) == 0 && ~isempty(fig) && isgraphics(fig)
        w = reg(max(1, end-1499):end, :);                  % ultimos 15 s
        set(hR, 'XData', w(:,1), 'YData', w(:,3)); set(hG, 'XData', w(:,1), 'YData', w(:,4));
        set(hO, 'XData', w(:,1), 'YData', w(:,5)); set(hK, 'XData', w(:,1), 'YData', w(:,6));
        set(hEG, 'XData', w(:,1), 'YData', w(:,4) - w(:,3)); set(hEK, 'XData', w(:,1), 'YData', w(:,6) - w(:,3));
        set(hB1, 'XData', w(:,1), 'YData', 2*sqrt(w(:,7))); set(hB2, 'XData', w(:,1), 'YData', -2*sqrt(w(:,7)));
        set(hP, 'XData', w(:,1), 'YData', 2*sqrt(w(:,7)));
        xl = [w(1,1), t + 0.01]; xlim(a1, xl); xlim(a2, xl); xlim(a3, xl);
        title(a1, sprintf('GPS %s | %s', tern(gpsOn, 'ligado', 'DESLIGADO'), NOMES_R{modoR}));
        drawnow limitrate;
    end
    if mod(k, 1000) == 0, save('resultados_carro.mat', 'reg', 'Q', 'R0', 'T'); end
end
end

function r = tern(c, a, b)
if c, r = a; else, r = b; end
end
