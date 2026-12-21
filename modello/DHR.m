clear
d2k=273.5;
dati;
%cedimento guaine e solidificazione Pb e potenza 
Tmax=500;
Tmin=400;
Potenza=0.05*37.5*8*10^6;
T_in  = 673.15;       % [K]
delta_T = 40;       % [K]
T_out=T_in+delta_T;
T_m   = (2*T_in+delta_T)/2;       % [K]


delta_h_pb = integral(@(T) materiali.pb.cp(T), T_in, T_out);
F_tot = Potenza/ delta_h_pb;


rho_Pb = @(T) 11441 - 1.2795 .* T;             % [kg/m^3]
mu_Pb  = @(T) 4.55e-4 .* exp(1069 ./ T);       % [Pa*s]

rho_in  = rho_Pb(T_in);         % [kg/m^3]
rho_out = rho_Pb(T_out);        % [kg/m^3]
rho_m   = rho_Pb(T_m);          % [kg/m^3]
mu_m    = mu_Pb(T_m);           % [Pa*s]
g       = 9.81;                 % [m/s^2]

% Coefficienti correlazione di Cheng-Todreas (fascio triangolare)
a = 0.1458;
b = 0.03632;
c = -0.03333;

% Parametri griglie distanziatrici (correlazione di Rehme)
eps_griglia = 0.28;             % Rapporto di bloccaggio As/Av [-]
Cv_griglia  = 6.5;              % Coefficiente di drag modificato (Re ~ 10^5)

%% PERDITE DI CARICO CORE
L_core = 1.42;                  % [m]
P_c = 13.86e-3;                 % Pitch[m]
D_c = 10.5e-3;                  % Diametro [m]
N_FA = 171;                     % N° Fuel Assemblies
N_P = 127;                      % N° Pins
N_G_c = 4;                      % N° griglie core
x_c = P_c / D_c;                % Rapporto Pitch/diametro SG

Omega_c = (sqrt(3)/4)*P_c^2 - (pi*D_c^2)/8;     % [m^2]
Pi_c  = (pi * D_c) / 2;                         % Perimetro Bagnato [m]
D_eq_c  = 4 * Omega_c / Pi_c;                   % Deq core [m]
Omega_c_tot = N_FA * N_P * 2 * Omega_c;         % [m^2]


v_c = F_tot / (rho_m * Omega_c_tot);        % Velocità [m/s]
Re_c = rho_m * v_c * D_eq_c / mu_m;             % Reynolds [-]

% Perdite distribuite nel core (Cheng-Todreas)
Cf1T_c = a + b*(x_c - 1) + c*(x_c - 1)^2;
f_c = Cf1T_c / (4 * Re_c^0.18);
dP_c_dist = L_core * 2 * f_c * (F_tot^2) / (rho_m * D_eq_c * Omega_c_tot^2);

% Perdite concentrate nel core (imbocco + sbocco + griglie)
K_in_c = 0.5;
K_out_c = 1.0;
K_griglie_c = Cv_griglia * (eps_griglia^2) * N_G_c;
K_c_tot = K_in_c + K_out_c + K_griglie_c;
dP_c_conc = K_c_tot * (rho_m * v_c^2 / 2);

dP_core = dP_c_dist + dP_c_conc;

%% PERDITE DI CARICO SG
N_SG = 8;                       % N° moduli SG
F_SG = F_tot/N_SG;              % Portata 1 SG [kg/s]

L_SG = 5.3811;                  % Lunghezza SG [m]
D_SG = 31.73e-3;                % Diametro esterno tubi SG [m]
D_eq_SG = 3.8819e-2;            % Deq [m]
x_SG = 1.42;                    % Rapporto Pitch/diametro SG
P_SG = x_SG.*D_SG;              % Pitch SG
N_t = 510;                      % Numero tubi per modulo SG        
N_G_SG = 4;                     % Numero griglie distanziatrici SG
    

Omega_SG = (sqrt(3)/4)*P_SG^2 - (pi*D_SG^2)/8;        % [m^2]
Pi_SG = (pi * D_SG) / 2;                              % Perimetro Bagnato [m]
D_eq_SG = 4 * Omega_SG / Pi_SG;                       % Deq SG [m]
Omega_tot_SG = N_t * 2 * Omega_SG;             % [m^2]

v_SG = F_SG / (rho_m * Omega_tot_SG);                 % Velocità media [m/s]
Re_SG = rho_m * v_SG * D_eq_SG / mu_m;                % Numero di Reynolds [-]

% Perdite distribuite nello SG (Cheng-Todreas -> fattore di Fanning f_SG)
Cf1T_SG = a + b*(x_SG - 1) + c*(x_SG - 1)^2;
f_SG = Cf1T_SG / (4 * Re_SG^0.18);
dP_SG_dist = L_SG * 2 * f_SG * (F_SG^2) / (rho_m * D_eq_SG * Omega_tot_SG^2);

% Perdite concentrate nello SG (imbocco sporgente + sbocco + griglie)
K_in_SG      = 0.78;
K_out_SG     = 1.0;
K_griglie_SG = Cv_griglia * (eps_griglia^2) * N_G_SG;
K_SG_tot     = K_in_SG + K_out_SG + K_griglie_SG;
dP_SG_conc   = K_SG_tot * (rho_m * v_SG^2 / 2);

dP_SG = dP_SG_dist + dP_SG_conc;

%% PERDITE RESTO DEL CIRCUITO (RISER, E DOWNCOMER)

% Ipotesi: V_downcomer e V_lower_plenum ≈ 0, considero perdite trascurabil
% Si è trascurata la perdita di carico concentrata causata dalle pale della pompa

L_riser = 2.4049;              % Lunghezza riser [m]
D_riser = 0.50;                % Diametro interno riser [m]
D_albero = 0.11;               % Diametro albero pompa [m]
D_big = 0.90;                  % Diametro imbocco hot plenum [m]

% Correlazione Colebrook (f Darcy)
colebrook = @(Re, lambda, D) fzero(@(f) 1./sqrt(f) + 2*log10((lambda./D)/3.7 + 2.51./(Re.*sqrt(f))), [1e-4, 0.2]);

% Casi Deq diversi: [1] Senza albero (Dh = 0.50 m), [2] Con albero (Dh = 0.39 m)
% Casi rugosità diversa: [1] Acciaio comm. (0.045 mm), [2] Acciaio inox (0.015 mm)

lambda_vec  = [0.045e-3, 0.015e-3];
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

%% CALCOLO DISLIVELLO ∆Z NEI 4 CASI 

fprintf(' Perdite di carico in condizioni nominali (T_in = %.2f K, T_out = %.2f K)\n', T_in, T_out);
fprintf(' Perdite Core : %.3f kPa (Dist: %.3f kPa | Conc: %.3f kPa)\n', dP_core/1e3, dP_c_dist/1e3, dP_c_conc/1e3);
fprintf(' Perdite SG   : %.3f kPa (Dist: %.3f kPa | Conc: %.3f kPa)\n', dP_SG/1e3, dP_SG_dist/1e3, dP_SG_conc/1e3);
fprintf(' Perdita 8 (restringimento) : %.4f kPa\n', dP_8/1e3);
fprintf(' Perdita 9 (gomito base)    : %.4f kPa\n', dP_9/1e3);
fprintf('----------------------------------------------------\n');
fprintf('%-26s | %-26s | %9s | %9s | %9s | %9s\n', ...
    'Materiale', 'Geometria Riser', 'dP_R_dist', 'dP_10', 'dP_TOT', 'Delta_z');
fprintf('%-26s | %-26s | %9s | %9s | %9s | %9s\n', ...
    '', '', '[kPa]', '[kPa]', '[kPa]', '[m]');


for i_mat = 1:2
    lambda_curr = lambda_vec(i_mat);
    for i_geo = 1:2
        if i_geo == 1
            % Caso senza albero
            A_R   = (pi/4) * D_riser^2;
            D_eqR = D_riser;
        else
            % Caso con albero centrale
            A_R   = (pi/4) * (D_riser^2 - D_albero^2);
            D_eqR = D_riser - D_albero;
        end
        
        v_R  = F_tot / (N_SG * rho_m * A_R);
        Re_R = rho_m * v_R * D_eqR / mu_m;
        
        % Fattore di Darcy da Colebrook
        f_Darcy   = colebrook(Re_R, lambda_curr, D_eqR);
        f_Fanning = f_Darcy / 4;
        
        % Perdita distribuita riser e singolarità 10 (gomito superiore)
        dP_riser_dist = L_riser * 2 * f_Fanning * (rho_m * v_R^2) / D_eqR;
        dP_10         = K_10 * (rho_m * v_R^2 / 2);
        
        % Somma totale perdite del circuito
        dP_circ = dP_riser_dist + dP_8 + dP_9 + dP_10;
        dP_TOT  = dP_core + dP_SG + dP_circ;
        
        % Dislivello richiesto in circolazione naturale
        D_z = dP_TOT / ((rho_in - rho_out) * g);
        
        fprintf('%-26s | %-26s | %9.4f | %9.4f | %9.2f | %9.3f\n', ...
            nomi_mat{i_mat}, nomi_geo{i_geo}, dP_riser_dist/1e3, dP_10/1e3, dP_TOT/1e3, D_z);
    end
end

