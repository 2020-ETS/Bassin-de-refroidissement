clc;
clear;
close all;

%% ---------------- PARAMÈTRES D'ENTRÉE ----------------
% --- Filament ---
rho_p  = 1320;      % Masse volumique [kg/m³]
cp_p   = 1100;      % Capacité thermique [J/kg/K]
Ti_f   = 400;       % Température initiale [°C]
Tf_f   = 120;       % Température finale [°C]
deltaT_fil = Ti_f - Tf_f;

% --- Eau ---
vbassin      = 5e-3;                 % Volume [m³]
rho_e        = 998.2;                % Masse volumique [kg/m³]
cp_e         = 4182;                 % Capacité thermique [J/kg/K]
meau         = rho_e * vbassin;      % Masse totale [kg]
Tinf         = 20;                   % Température initiale eau [°C]
Teau_cible   = 40;                   % Température cible [°C]

% --- Simulation ---
dt        = 10;                      % Pas de temps [s]
t_max_hr  = 48;                      % Durée max [h]
N         = floor((t_max_hr * 3600) / dt);
tvec_full = (0:N-1)' * dt;

%% ---------------- CAS À TESTER ----------------
d_list = [0.38e-3, 1.75e-3, 2.85e-3];  % Diamètres [m]
v_list = [5] / 60;                     % Vitesses [m/s] (conversion de m/min)

%% ---------------- PRÉPARATION FIGURE ----------------
figure(1);
clf;
set(gcf, 'Color', 'w');
hold on;

legends    = strings(1, length(v_list) * length(d_list));
color_map  = lines(length(v_list) * length(d_list));
legend_idx = 1;

%% ---------------- BOUCLE PRINCIPALE ----------------
for d_idx = 1:length(d_list)
    d = d_list(d_idx);
    R = d / 2;
    A_fil = pi * R^2;         % Section [m²]
    m_lin = rho_p * A_fil;    % Masse linéique [kg/m]

    for k = 1:length(v_list)
        v     = v_list(k);
        Teau  = zeros(N, 1);
        Teau(1) = Tinf;
        tvec  = tvec_full;
        reached = false;

        % --- Boucle temporelle ---
        for i = 2:N
            % Masse extrudée sur dt
            L_dt = v * dt;           % Longueur [m]
            m_dt = L_dt * m_lin;     % Masse [kg]
            
            % Chaleur transférée
            Q_dt = m_dt * cp_p * deltaT_fil;
            dT   = Q_dt / (meau * cp_e);
            Teau(i) = Teau(i-1) + dT;

            % Arrêt si température cible atteinte
            if Teau(i) >= Teau_cible
                Teau(i+1:end) = Teau(i);
                tvec   = tvec(1:i);
                Teau   = Teau(1:i);
                reached = true;
                break;
            end
        end

        %% --- Cas où la cible n’est pas atteinte : extrapolation ---
        if ~reached
            T1 = Teau(end-1); T2 = Teau(end);
            t1 = tvec(end-1); t2 = tvec(end);
            slope = (T2 - T1) / (t2 - t1);
            
            if slope > 0
                t_intercept  = t2 + (Teau_cible - T2) / slope;
                t_extrap     = [tvec; t_intercept];
                Teau_extrap  = [Teau; Teau_cible];
            else
                t_extrap    = tvec;
                Teau_extrap = Teau;
            end
            
            plot(t_extrap/3600, Teau_extrap, '--', 'LineWidth', 2, ...
                'Color', color_map(legend_idx,:));

            t_min_total = t_intercept / 60;
        else
            plot(tvec/3600, Teau, '-', 'LineWidth', 2, ...
                'Color', color_map(legend_idx,:));

            t_min_total = tvec(end) / 60;
        end

        %% --- Légende ---
        heures  = floor(t_min_total / 60);
        minutes = round(mod(t_min_total, 60));
        legends(legend_idx) = sprintf('d=%.2fmm, v=%.0fm/min (%dh %dmin)', ...
            d*1000, v*60, heures, minutes);

        legend_idx = legend_idx + 1;
    end
end

%% ---------------- AFFICHAGE FINAL ----------------
yline(Teau_cible, 'k--', '40 °C cible', 'FontSize', 12);
xlabel('Temps [heures]', 'FontSize', 12);
ylabel('T [°C]', 'FontSize', 12);
title('Chauffage de l’eau en fonction des vitesses et diamètres', 'FontSize', 14);
legend(legends, 'Location', 'southeast');
grid on;
