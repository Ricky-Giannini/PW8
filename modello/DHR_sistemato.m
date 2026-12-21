clear all; clc; close all
d2k = 273.15;

%% Dati DHR
Potenza_nom = 300e6;                % [W] 
f_DHR = 0.05;                       % fattore potenza DHR
Potenza_DHR = f_DHR * Potenza_nom;
N_SG = 8;                           % numero di SG 
F_nom = 25984;                      % Portata nominale [kg/s]

T_in_C = 400;                       % [°C]
delta_T = 50;                       % [K]
T_out_C = T_in_C + delta_T;         % [°C]

T_in = T_in_C  + d2k;           % [K]
T_out = T_out_C + d2k;          % [K]
T_m = (T_in + T_out) / 2;       % [K]

cp_Pb = @(T) 148.6 - 0.0118 .* T;           % [J/(kg K)], T in [K]
delta_h_pb = integral(cp_Pb, T_in, T_out);
F_tot = Potenza_DHR / delta_h_pb;


rho_Pb = @(T) 11441 - 1.2795 .* T;        % [kg/m^3]
mu_Pb  = @(T) 4.55e-4 .* exp(1069 ./ T);  % [Pa*s]

rho_in = rho_Pb(T_in); 
rho_out = rho_Pb(T_out);
rho_m = rho_Pb(T_m);
mu_m = mu_Pb(T_m);
g = 9.81;                       % [m/s^2]

eps_griglia = 0.32;             % fattore di bloccaggio tesi gomez

%% Perdite di carico core
L_core = 1.42;                   % [m]
P_c = 13.86e-3;                  % [m]
D_c = 10.5e-3;                   % [m]
N_FA = 171;
N_P = 127;
N_griglie_c = 4;
x_c = P_c / D_c;

Omega_c = (sqrt(3)/4)*P_c^2 - (pi*D_c^2)/8;
Pi_c = (pi * D_c) / 2;
D_eq_c = 4 * Omega_c / Pi_c;
Omega_c_tot = N_FA * N_P * 2 * Omega_c;

v_c = F_tot / (rho_m * Omega_c_tot);
Re_c = rho_m * v_c * D_eq_c / mu_m;

% Perdite distribuite nel core (Cheng-Todreas)
[f_D_c, f_DL_c, f_DT_c, Cf1L_c, Cf1T_c, reg_c] = cheng_todreas_f(x_c, Re_c);
f_c  = f_D_c / 4;
dP_c_dist = L_core * 2 * f_c * (F_tot^2) / (rho_m * D_eq_c * Omega_c_tot^2);

% Perdite concentrate nel core (imbocco + sbocco + griglie)
K_in_c = 0.5;
K_out_c = 1.0;
Dh_g_c = 1.386e-2;                              % [m] Dh griglie core paper tesi Gomez
Re_g_c = rho_m * v_c * Dh_g_c / mu_m;

Cv_griglia_c = cv_rehme(Re_g_c, eps_griglia);
K_griglie_c = Cv_griglia_c * (eps_griglia^2) * N_griglie_c;
K_c_tot = K_in_c + K_out_c + K_griglie_c;
dP_c_conc = K_c_tot * (rho_m * v_c^2 / 2);

dP_core = dP_c_dist + dP_c_conc;

%% Perdite di carico SG
N_SG = 8;                          % numero di SG
F_SG = F_tot / N_SG;               % portata di ogni SG

L_SG = 5.3811;                     % [m]
D_SG = 31.73e-3;                   % [m]
x_SG = 1.42;
P_SG = x_SG .* D_SG;               % [m]
N_t = 510;
N_G_SG = 4;

Omega_SG = (sqrt(3)/4)*P_SG^2 - (pi*D_SG^2)/8;
Pi_SG = (pi * D_SG) / 2;
D_eq_SG = 4 * Omega_SG / Pi_SG;
Omega_tot_SG = N_t * 2 * Omega_SG;

v_SG = F_SG / (rho_m * Omega_tot_SG);
Re_SG = rho_m * v_SG * D_eq_SG / mu_m;

% Perdite distribuite nello SG (Cheng-Todreas)
[f_D_SG, f_DL_SG, f_DT_SG, Cf1L_SG, Cf1T_SG, reg_SG] = cheng_todreas_f(x_SG, Re_SG);
f_SG = f_D_SG / 4;
dP_SG_dist = L_SG * 2 * f_SG * (F_SG^2) / (rho_m * D_eq_SG * Omega_tot_SG^2);

% Perdite concentrate nello SG (imbocco sporgente + sbocco + griglie)
K_in_SG = 0.78;
K_out_SG = 1.0;
Cv_griglia_SG = cv_rehme(Re_SG, eps_griglia);
K_griglie_SG = Cv_griglia_SG * (eps_griglia^2) * N_G_SG;
K_SG_tot = K_in_SG + K_out_SG + K_griglie_SG;
dP_SG_conc = K_SG_tot * (rho_m * v_SG^2 / 2);

dP_SG = dP_SG_dist + dP_SG_conc;

%% Perdite resto del circuito  

% Ipotesi: V_downcomer e V_lower_plenum ≈ 0, considero perdite trascurabil
% Si è trascurata la perdita di carico concentrata causata dalle pale della pompa

L_riser = 2.4049;
D_riser = 0.50;
D_albero = 0.11;
D_big = 0.90;

% Correlazione Colebrook (f Darcy)
colebrook = @(Re, lambda, D) fzero(@(f) 1./sqrt(f) + 2*log10((lambda./D)/3.7 + 2.51./(Re.*sqrt(f))), [1e-4, 0.2]);

% Casi Deq diversi: Senza albero Dh = 0.50 m, Con albero Dh = 0.39 m
% Casi rugosità diversa: Acciaio commerciale rugosità = 0.045 mm, Acciaio inox rugosità = 0.015 mm
lambda_vec = [0.045e-3, 0.015e-3];
nomi_mat = {'Acciaio Comm. (0.045 mm)', 'Acciaio Inox  (0.015 mm)'};
nomi_geo = {'Senza albero (Dh = 0.50 m)', 'Con albero   (Dh = 0.39 m)'};

% Velocità riser senza albero 
A_riser_no_albero = (pi/4) * D_riser^2;
v_R_no_albero = F_tot / (N_SG * rho_m * A_riser_no_albero);

% Perdita 8 (restringimento hot plenum - riser) 9 (gomito riser ben raccordato) e 10 (gomito brusco 90° pre IN SG)
beta_8 = (D_riser^2) / (D_big^2);
n_exp = 0.75;
K_8 = 0.15 * (1 - beta_8)^n_exp;
K_9 = 0.23;
K_10 = 0.63;

dP_8 = K_8 * (rho_m * v_R_no_albero^2 / 2);
dP_9 = K_9 * (rho_m * v_R_no_albero^2 / 2);

%% Calcolo ∆Z nei 4 casi 
fprintf('=== DHR: P = %.2f MWth (%.1f%% nom) | N_SG = %d | T = %.0f-%.0f °C | F_tot = %.2f kg/s (%.2f%% nom) ===\n', ...
    Potenza_DHR/1e6, f_DHR*100, N_SG, T_in_C, T_out_C, F_tot, F_tot/F_nom*100);
fprintf('Core : v = %.4f m/s | Re = %.0f | %s (f_D = %.5f) | Cv = %.3f | dP = %.4f kPa (dist %.4f, conc %.4f)\n', ...
    v_c, Re_c, reg_c, f_D_c, Cv_griglia_c, dP_core/1e3, dP_c_dist/1e3, dP_c_conc/1e3);
fprintf('SG   : v = %.4f m/s | Re = %.0f | %s (f_D = %.5f) | Cv = %.3f | dP = %.4f kPa (dist %.4f, conc %.4f)\n', ...
    v_SG, Re_SG, reg_SG, f_D_SG, Cv_griglia_SG, dP_SG/1e3, dP_SG_dist/1e3, dP_SG_conc/1e3);
fprintf('dP_8 = %.5f kPa | dP_9 = %.5f kPa\n', dP_8/1e3, dP_9/1e3);
fprintf('%-26s | %-26s | %9s | %9s | %9s | %9s | %9s\n', ...
    'Materiale', 'Geometria Riser', 'Re_R', 'dP_R_dist', 'dP_10', 'dP_TOT', 'Delta_z');

for i_mat = 1:2
    for i_geo = 1:2
        if i_geo == 1
            A_R = (pi/4) * D_riser^2;
            D_eqR = D_riser;
        else
            A_R = (pi/4) * (D_riser^2 - D_albero^2);
            D_eqR = D_riser - D_albero;
        end

        v_R  = F_tot / (N_SG * rho_m * A_R);
        Re_R = rho_m * v_R * D_eqR / mu_m;

        if Re_R < 2300
            f_Darcy = 64 / Re_R;
        else
            f_Darcy = colebrook(Re_R, lambda_vec(i_mat), D_eqR);
        end

        dP_riser_dist = L_riser * (f_Darcy / 2) * (rho_m * v_R^2) / D_eqR;
        dP_10 = K_10 * (rho_m * v_R^2 / 2);
        dP_TOT = dP_core + dP_SG + dP_riser_dist + dP_8 + dP_9 + dP_10;
       
        % ∆z
        D_z = dP_TOT / ((rho_in - rho_out) * g);

        fprintf('%-26s | %-26s | %9.0f | %9.5f | %9.5f | %9.4f | %9.3f\n', ...
            nomi_mat{i_mat}, nomi_geo{i_geo}, Re_R, dP_riser_dist/1e3, dP_10/1e3, dP_TOT/1e3, D_z);
    end
end

%% Funzioni
% Cv Rehme (Cigarini E Dalle Donne)
function Cv = cv_rehme(Re, eps)
    Cv_norm = 3.5 + 73.14 / (Re^0.264) + 2.79e10 / (Re^2.79);
    Cv_max  = 2.0 / (eps^2);
    Cv      = min(Cv_norm, Cv_max);
end

% f_Darcy Cheng-Todreas caso turbolento o laminare
function [f_D, f_DL, f_DT, Cf1L, Cf1T, regime] = cheng_todreas_f(x, Re)
    y = x - 1;

    % Coefficienti correlazione di Cheng-Todreas turbolento (fascio triangolare)
    a_t = 0.1458;
    b_t = 0.03632;
    c_t = -0.03333;
    % Coefficienti correlazione di Cheng-Todreas laminare (fascio triangolare)
    a_l = 62.97;
    b_l = 216.9;
    c_l = -190.2;

    Cf1L = a_l + b_l*y - c_l*y^2;
    Cf1T = a_t + b_t*y - c_t*y^2;
   
    f_DL = Cf1L / Re;
    f_DT = Cf1T / (Re^0.18);

    if f_DL >= f_DT
        f_D = f_DL; regime = 'laminare';
    else
        f_D = f_DT; regime = 'turbolento';
    end
end

