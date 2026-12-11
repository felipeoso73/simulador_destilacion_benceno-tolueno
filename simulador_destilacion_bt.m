function simulador_destilacao_bt()
    clc; close all;

    %% 1. Parámetros de entrada (Sistema Benceno - Tolueno)
    F = 100.0;        % Flujo de alimentación [kmol/h]
    zF = 0.45;        % Fracción molar de benceno en alimentación [-]
    q = 1.0;          % Condición térmica de alimentación (1.0 = líquido saturado)
    xD = 0.96;        % Fracción molar deseada de benceno en destilado [-]
    xB = 0.03;        % Fracción molar deseada de benceno en fondos [-]

    alpha = 2.48;     % Volatilidad relativa promedio benceno/tolueno [-]
    eta_M = 0.80;     % Eficiencia de etapa de Murphree en fase vapor [-]
    mult_R = 1.35;    % Relación de reflujo operativa como múltiplo de R_min (R / R_min)

    % Calores latentes molares aproximados [kJ/kmol] para estimación de Q_R
    lambda_vap = 30700; % Calor latente promedio de vaporización [kJ/kmol]

    %% 2. Equilibrio VLE y reflujo mínimo (método de Underwood simplificado con alpha cte.)
    eq_y = @(x) (alpha .* x) ./ (1 + (alpha - 1) .* x);

    % Intersección de la q-línea con la curva de equilibrio (x_q, y_q)
    if abs(q - 1.0) < 1e-6
        xq = zF;
        yq = eq_y(xq);
    else
        f_q = @(x) eq_y(x) - (q/(q - 1))*x + zF/(q - 1);
        xq = fzero(f_q, [max(1e-6, min(zF, xq_guess())), min(1-1e-6, max(zF, 0.99))]);
        yq = eq_y(xq);
    end

    % Pendiente máxima de la línea de enriquecimiento en el punto de pinza
    if abs(yq - xq) < 1e-9
        R_min = 1.0;
    else
        slope_max = (xD - yq) / (xD - xq);
        R_min = slope_max / (1 - slope_max);
    end

    R = mult_R * R_min;

    %% 3. Balances de materia y simulación etapa por etapa con eficiencia de Murphree
    % Destilado (D) y Fondos (B)
    D = F * (zF - xB) / (xD - xB);
    B = F - D;

    % Flujos internos en zona de enriquecimiento (subíndice N) y agotamiento (subíndice M)
    L_N = R * D;
    V_N = D * (R + 1);

    L_M = L_N + q * F;
    V_M = V_N - (1 - q) * F;

    % Simulación etapa a etapa (de arriba hacia abajo desde condensador/etapa 1)
    x_liq = xD;
    y_vap = xD;
    tray_x = x_liq;
    tray_y = y_vap;
    n_stages = 0;
    feed_stage = NaN;
    switched_to_stripping = false;
    max_stages = 200;

    while x_liq > xB && n_stages < max_stages
        n_stages = n_stages + 1;

        % Equilibrio teórico a partir de la composición líquida actual
        y_eq = eq_y(x_liq);

        % Eficiencia de Murphree en vapor: eta_M = (y_out - y_in) / (y_eq - y_in)
        y_in = y_vap;
        y_out = y_in + eta_M * (y_eq - y_in);
        y_out = min(max(y_out, 0), 1);

        % Determinar zona (enriquecimiento vs. agotamiento) según cruce de q-línea
        if ~switched_to_stripping && x_liq <= xq
            switched_to_stripping = true;
            feed_stage = n_stages;
        end

        % Calcular composición del líquido que baja a la siguiente etapa mediante línea de operación
        if ~switched_to_stripping
            % Línea de enriquecimiento: y_n = (R/(R+1))*x_{n+1} + xD/(R+1)
            x_next = (y_out * (R + 1) - xD) / R;
        else
            % Línea de agotamiento: y_m = (L_M/V_M)*x_{m+1} - (B*xB)/V_M
            x_next = (y_out * V_M + B * xB) / L_M;
        end

        x_next = min(max(x_next, 0), 1);

        % Evitar estancamiento numérico si no hay separación suficiente
        if abs(x_liq - x_next) < 1e-7 && n_stages > 5
            break;
        end

        x_liq = x_next;
        y_vap = y_out;
        tray_x(end+1) = x_liq; %#ok<AGROW>
        tray_y(end+1) = y_vap; %#ok<AGROW>
    end

    % Calor del rehervidor (Q_R) en kW para el caso base: V_S ~ V_M (en kmol/h -> /3600 para kJ/s = kW)
    V_S = max(V_M, 0);
    Q_R_base_kW = (V_S * lambda_vap) / 3600;

    %% 4. Análisis de sensibilidad energética: Q_R vs. (R / R_min)
    ratio_vec = linspace(1.05, 2.50, 40);
    QR_vec_kW = zeros(size(ratio_vec));

    for k = 1:length(ratio_vec)
        R_k = ratio_vec(k) * R_min;
        LN_k = R_k * D;
        VN_k = D * (R_k + 1);
        VM_k = VN_k - (1 - q) * F;
        VS_k = max(VM_k, 0);
        QR_vec_kW(k) = (VS_k * lambda_vap) / 3600;
    end

    %% 5. Reporte en consola
    fprintf('============================================================\n');
    fprintf('SIMULADOR COLUMNA BINARIA: BENCENO - TOLUENO (MURPHREE)\n');
    fprintf('============================================================\n');
    fprintf('Alimentacion F : %.2f kmol/h | zF = %.3f | q = %.2f\n', F, zF, q);
    fprintf('Destilado D    : %.2f kmol/h | xD = %.3f\n', D, xD);
    fprintf('Fondos B       : %.2f kmol/h | xB = %.3f\n', B, xB);
    fprintf('Eficiencia Murphree (eta_M) : %.2f\n', eta_M);
    fprintf('Reflujo minimo (R_min)        : %.3f\n', R_min);
    fprintf('Reflujo operativo (R)         : %.3f (%.2f x R_min)\n', R, mult_R);
    fprintf('Etapas calculadas (N)         : %d', n_stages);
    if ~isnan(feed_stage)
        fprintf(' (etapa optima aprox. alimentacion: %d)\n', feed_stage);
    else
        fprintf(' (no alcanzo xB en el limite de etapas)\n');
    end
    fprintf('Vapor en rehervidor (V_S)     : %.2f kmol/h\n', V_S);
    fprintf('Carga termica rehervidor (Q_R): %.1f kW\n', Q_R_base_kW);
    fprintf('============================================================\n');

    %% 6. Gráfica de 2 paneles
    figure('Name', 'Simulacion Destilacion Benceno-Tolueno', 'Color', 'w', 'Position', [100, 100, 1150, 480]);

    % Panel 1: Diagrama x-y y perfil escalonado con Murphree
    subplot(1, 2, 1);
    x_grid = linspace(0, 1, 200);
    hold on; grid on; box on;
    plot(x_grid, eq_y(x_grid), 'LineWidth', 2, 'DisplayName', 'Equilibrio VLE (\alpha = 2.48)');
    plot(x_grid, x_grid, '--', 'LineWidth', 1.2, 'DisplayName', 'Línea y = x');

    % Líneas de operación (enriquecimiento y agotamiento)
    x_rect = linspace(xq, xD, 50);
    y_rect = (R / (R + 1)) .* x_rect + xD / (R + 1);
    plot(x_rect, y_rect, 'LineWidth', 1.8, 'DisplayName', 'Operación enriquecimiento');

    x_str = linspace(xB, xq, 50);
    y_str = (L_M / V_M) .* x_str - (B * xB) / V_M;
    plot(x_str, y_str, 'LineWidth', 1.8, 'DisplayName', 'Operación agotamiento');

    % Escalones de etapas simuladas (ocultos en la leyenda para evitar data1, data2...)
    for i = 1:(length(tray_x) - 1)
        plot([tray_x(i), tray_x(i)], [tray_y(i), tray_y(i+1)], ':', ...
            'Color', [0.35 0.35 0.35], 'HandleVisibility', 'off');
        plot([tray_x(i), tray_x(i+1)], [tray_y(i+1), tray_y(i+1)], ':', ...
            'Color', [0.35 0.35 0.35], 'HandleVisibility', 'off');
    end

    % Marcador único en la leyenda para representar los escalones de Murphree
    plot(NaN, NaN, ':', 'Color', [0.35 0.35 0.35], 'LineWidth', 1.2, ...
        'DisplayName', 'Etapas (Murphree)');

    xlabel('Fracción molar de Benceno en líquido, x [-]');
    ylabel('Fracción molar de Benceno en vapor, y [-]');
    title(sprintf('Diagrama x-y (\\eta_M = %.2f, N = %d)', eta_M, n_stages));
    legend('Location', 'southeast', 'FontSize', 8);
    xlim([0 1]); ylim([0 1]);

    % Panel 2: Sensibilidad energética Q_R vs. R / R_min
    subplot(1, 2, 2);
    hold on; grid on; box on;
    plot(ratio_vec, QR_vec_kW, 'LineWidth', 2.2, 'DisplayName', 'Q_R (kW)');
    plot(mult_R, Q_R_base_kW, 'o', 'MarkerSize', 8, 'LineWidth', 1.8, ...
        'DisplayName', sprintf('Operación actual (%.2f \\times R_{min})', mult_R));
    xlabel('Relación de reflujo normalizada, R / R_{min} [-]');
    ylabel('Carga térmica del rehervidor, Q_R [kW]');
    title('Sensibilidad Energética: Q_R vs. R / R_{min}');
    legend('Location', 'northwest', 'FontSize', 8);

    % Nota de compatibilidad si se corre en Octave
    if exist('OCTAVE_VERSION', 'builtin')
        sgtitle('Columna de Destilación Binaria: Benceno–Tolueno');
    elseif verLessThan('matlab', '9.6') == 0
        % En versiones muy antiguas de MATLAB no existe sgtitle
    else
        sgtitle('Columna de Destilación Binaria: Benceno–Tolueno');
    end
end