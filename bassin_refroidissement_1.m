clc;
clear;
close all;

%% ---------------- PARAMÈTRES D'ENTRÉE ----------------
% Diamètres à tester [m]
d_vect = [0.38e-3, 1.75e-3, 2.85e-3];

% Vitesses à tester [m/min] + conversion en [m/s]
v_vect_m_min = [5, 10, 15];
v_vect       = v_vect_m_min / 60;

% Propriétés polymère
Ti      = 400;       % Température initiale [°C]
Tinf    = 20;        % Température eau [°C]
Ttarget = 120;       % Température cible au centre [°C]
rho_p   = 1320;      % Masse volumique [kg/m³]
cp_p    = 1100;      % Capacité thermique [J/kg/K]
k_p     = 0.252;     % Conductivité thermique [W/m/K]
alpha0  = k_p / (rho_p * cp_p);

% Chaleur latente (optionnel)
use_latent = true;
Tm         = 343;       % Transition vitreuse [°C]
L_lat      = 130e3;     % Chaleur latente [J/kg]
Delta_lat  = 10;        % Demi-largeur plage [K]

% Propriétés eau
rho_e = 998.2;      % Masse volumique [kg/m³]
mu_e  = 1.002e-3;   % Viscosité dynamique [Pa·s]
k_e   = 0.598;      % Conductivité thermique [W/m/K]
Pr    = 7.01;       % Nombre de Prandtl [-]

% Autres paramètres
Fo   = 0.10;        % Nombre de Fourier
tmax = 20.0;        % Temps max de simulation [s]

%% ---------------- PRÉPARATION FIGURE ----------------
figure(1);
clf;
set(gcf, 'Color', 'w');
hold on;

% Couleurs par diamètre
colors_d1 = {[1, 0, 0], [1, 0.5, 0], [1, 1, 0]};       % Rouge → jaune
colors_d2 = {[0, 1, 0], [0.4, 0.8, 0], [0.8, 1, 0]};   % Vert
colors_d3 = {[0, 0, 1], [0, 0.5, 1], [0.5, 0.8, 1]};   % Bleu

idx_d1 = 1; idx_d2 = 1; idx_d3 = 1;   % Compteurs couleurs
legend_entries = {};                  % Cellule légende
results = struct();                   % Structure résultats

%% ---------------- BOUCLES DIAMÈTRE/VITESSE ----------------
for id = 1:length(d_vect)
    d = d_vect(id);
    R = d / 2;

    for iv = 1:length(v_vect)
        v = v_vect(iv);

        % Sélection couleur
        if     d == 0.38e-3, col = colors_d1{idx_d1}; idx_d1 = idx_d1 + 1;
        elseif d == 1.75e-3, col = colors_d2{idx_d2}; idx_d2 = idx_d2 + 1;
        else                 col = colors_d3{idx_d3}; idx_d3 = idx_d3 + 1;
        end

        % Maillage radial
        Nr = 101;
        r  = linspace(0, R, Nr)';
        dr = r(2) - r(1);
        dt = min(Fo * dr^2 / alpha0, 5e-3);

        % Température initiale
        T     = Ti * ones(Nr, 1);
        t     = 0;
        log_t = [];
        log_Tc = [];

        %% ====== BOUCLE TEMPORELLE ======
        while T(1) > Ttarget && t < tmax
            % Coefficient convectif (Dittus-Boelter)
            Re = rho_e * v * d / mu_e;
            Nu = 0.3 + (0.62 * sqrt(Re) * Pr^(1/3) / ...
                 (1 + (0.4 / Pr)^(2/3))^(1/4)) * ...
                 (1 + (Re / 282000)^(5/8))^(4/5);
            h = Nu * k_e / d;

            % Capacité thermique effective
            cp_vec = cp_p * ones(Nr, 1);
            if use_latent
                mask = abs(T - Tm) <= Delta_lat;
                cp_vec(mask) = cp_vec(mask) + L_lat / (2 * Delta_lat);
            end
            alpha_vec = k_p ./ (rho_p .* cp_vec);
            alpha_eff = max([alpha_vec(end), mean(alpha_vec), alpha_vec(1)]);

            % Matrices Crank–Nicolson
            I = speye(Nr);
            Lmat = spalloc(Nr, Nr, 3 * Nr);
            for k = 2:Nr-1
                rk = r(k);
                aW = 1/dr^2 - 1/(2*rk*dr);
                aP = -2/dr^2;
                aE = 1/dr^2 + 1/(2*rk*dr);
                Lmat(k, k-1) = aW;
                Lmat(k, k)   = aP;
                Lmat(k, k+1) = aE;
            end
            Lmat(1, 1) = -2/dr^2;
            Lmat(1, 2) =  2/dr^2;

            A = I - (dt/2) * alpha_eff * Lmat;
            B = I + (dt/2) * alpha_eff * Lmat;

            % Condition Dirichlet surface
            A(Nr, :) = 0; A(Nr, Nr) = 1;
            B(Nr, :) = 0;

            % Résolution
            rhs = B * T;
            rhs(end) = Tinf;
            T = A \ rhs;

            % Avancement en temps
            t = t + dt;
            log_t(end+1, 1)  = t;
            log_Tc(end+1, 1) = T(1);
        end

        %% ---------------- RÉSULTATS ----------------
        Lreq = v * t;  % Longueur requise

        fprintf('\n--- d = %.2f mm | v = %.0f m/min ---\n', d*1e3, v_vect_m_min(iv));
        fprintf('Temps : %.4f s | Longueur : %.2f mm\n', t, Lreq*1e3);

        results(id, iv).d      = d;
        results(id, iv).v      = v;
        results(id, iv).t      = t;
        results(id, iv).Lreq   = Lreq;
        results(id, iv).log_t  = log_t;
        results(id, iv).log_Tc = log_Tc;

        % Tracé courbe
        plot(log_t * v * 1e3, log_Tc, 'LineWidth', 1.5, 'Color', col);

        % Légende
        legend_entries{end+1} = sprintf('d=%.2f mm, v=%.0f m/min, L=%.2f mm, t=%.2f s', ...
            d*1e3, v_vect_m_min(iv), Lreq*1e3, t);
    end
end

%% ---------------- FIGURE FINALE ----------------
xlabel('Longueur parcourue L [mm]');
ylabel('T_{centre} [°C]');
yline(Ttarget, '--', 'T_{cible}', 'LineWidth', 1.5);
grid on;
legend(legend_entries, 'Location', 'best');
hold off;
