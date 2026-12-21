%% MODELLO A 3 FLUSSI - ANALISI PARAMETRICA RISPETTO A p/D
clear; clc; close all;

d2k = 273.15; %#ok<NASGU>
% Caricare prima i dati necessari, se non sono già presenti nel workspace:
dati;

%% PARAMETRI DELLO STUDIO
k_iso   = 0.05;       % [W/(m K)] conducibilità isolante
Delta_z = 0.005;      % [m] passo assiale
Q_target = 37.5e6;    % [W] potenza cumulata obiettivo (come nel codice originale)
L_max   = 50;         % [m] limite di sicurezza per la lunghezza

% Si parte dal p/D nominale già definito nei dati e si esplora un intervallo
% attorno ad esso. Modificare qui i valori/intervallo dello studio.
p_D_nom = steam_generator.p_D;
p_D_vec = p_D_nom + [-0.2 -0.15 -0.10 -0.05 0 0.05 0.10 0.15 0.2];

% Diametro di riferimento ricavato dalla coppia nominale (p, p/D).
% In questo modo la definizione di D resta coerente con i dati originali.
p_nom = steam_generator.p;
D_ref = p_nom / p_D_nom;

if any(p_D_vec <= 1)
    error(['Tutti i valori di p/D devono essere maggiori di 1. ', ...
           'Modificare p_D_vec.']);
end
if p_D_nom <= 0 || D_ref <= 0
    error('Valori nominali di p o p/D non validi.');
end

%% DATI FISSI: PIOMBO E SECONDARIO
m_pb = steam_generator.coolant_mass_flow_kg_s;  % [kg/s] per SG
T_pb_in = coolant.outlet_temperature_C;         % [°C]
T_pb_out_nom = coolant.inlet_temperature_C;     % [°C], riferimento nominale

delta_h_pb = integral(@(T) materiali.pb.cp(T), T_pb_out_nom, T_pb_in);
W_pb = m_pb * delta_h_pb;                       % [W] potenza nominale dal bilancio Pb

% Condizioni di ingresso dei due canali secondari [°C]
T_H20_in1 = 450;     % ingresso riser/anulare
T_H20_in2 = 335;     % ingresso downcomer

ind1 = find(Tabella_H20.Temperatura == T_H20_in1, 1);
ind2 = find(Tabella_H20.Temperatura == T_H20_in2, 1);
if isempty(ind1) || isempty(ind2)
    error('Le temperature T_H20_in1/T_H20_in2 non sono presenti nella Tabella_H20.');
end
h1_in = Tabella_H20.entalpia(ind1);    % [kJ/kg]
h2_in = Tabella_H20.entalpia(ind2);    % [kJ/kg]

% Portata secondaria: resta quella definita dal bilancio nominale Pb.
m_s = W_pb / ((h1_in - h2_in) * 1e3);  % [kg/s]
m_s_tube = m_s / steam_generator.Nt;

%% RESISTENZE TERMICHE (non dipendono da p/D)
R_T91_1 = log(steam_generator.outermost_tube.outer_radius_m / ...
              steam_generator.outermost_tube.inner_radius_m) / ...
              (2*pi*materiali.T91.k*Delta_z);
R_T91_2 = log(steam_generator.outer_tube.outer_radius_m / ...
              steam_generator.outer_tube.inner_radius_m) / ...
              (2*pi*materiali.T91.k*Delta_z);
R_He = log(steam_generator.outermost_tube.inner_radius_m / ...
           steam_generator.outer_tube.outer_radius_m) / ...
           (2*pi*materiali.He.k*Delta_z);

R_T91_3 = log(steam_generator.slave_tube.outer_radius_m / ...
              steam_generator.slave_tube.inner_radius_m) / ...
              (2*pi*materiali.T91.k*Delta_z);
R_T91_4 = log(steam_generator.inner_tube.outer_radius_m / ...
              steam_generator.inner_tube.inner_radius_m) / ...
              (2*pi*materiali.T91.k*Delta_z);
R_iso = log(steam_generator.inner_tube.inner_radius_m / ...
            steam_generator.slave_tube.outer_radius_m) / ...
            (2*pi*k_iso*Delta_z);

%% GEOMETRIA DEI CANALI SECONDARI (indipendente da p/D)
r_outermost = steam_generator.outermost_tube.outer_radius_m;
r_outer_tube = steam_generator.outer_tube.inner_radius_m;
r_inner_tube_outer = steam_generator.inner_tube.outer_radius_m;
r_slave_inner = steam_generator.slave_tube.inner_radius_m;

% Superfici e perimetri associati al tratto assiale Delta_z
perimetro_1 = Delta_z * 2*pi*r_outermost;
A_o = pi*(steam_generator.outer_tube.inner_radius_m^2 - ...
          steam_generator.inner_tube.outer_radius_m^2);
perimetro_2 = Delta_z * 2*pi*r_outer_tube;
Deq_s = 2*(steam_generator.outer_tube.inner_radius_m - ...
           steam_generator.inner_tube.outer_radius_m);
a = steam_generator.inner_tube.outer_radius_m / ...
    steam_generator.outer_tube.inner_radius_m;
perimetro_3 = Delta_z * 2*pi*r_inner_tube_outer;
perimetro_4 = Delta_z * 2*pi*r_slave_inner;
A_4 = pi*steam_generator.slave_tube.inner_radius_m^2;
Deq1 = 2*steam_generator.slave_tube.inner_radius_m;

% Portate massiche superficiali nei canali secondari
G_s = m_s_tube / A_o;
G_i = m_s_tube / A_4;

h_f = H2O.sub.h(end);
h_g = H2O.sur.h(1);

%% PREALLOCAZIONE RISULTATI DELLA PARAMETRIZZAZIONE
n_cases = numel(p_D_vec);
L_vec = nan(size(p_D_vec));
T_pb_out_vec = nan(size(p_D_vec));
Q_end_vec = nan(size(p_D_vec));
Deq_pb_vec = nan(size(p_D_vec));
pitch_vec = nan(size(p_D_vec));
failed_vec = false(size(p_D_vec));
profiles = cell(size(p_D_vec));

%% CICLO PARAMETRICO SU p/D
for icase = 1:n_cases
    p_D = p_D_vec(icase);

    % Aggiornamento coerente del passo geometrico: p = (p/D)*D_ref
    steam_generator.p_D = p_D;
    steam_generator.p = p_D * D_ref;
    pitch_vec(icase) = steam_generator.p;

    % Geometria del passaggio lato piombo: dipende dal passo p
    Om = sqrt(3)/4 * steam_generator.p^2 - ...
         (pi/2) * steam_generator.outermost_tube.outer_radius_m^2;
    if Om <= 0
        warning('p/D = %.4f: area di passaggio lato piombo non positiva.', p_D);
        failed_vec(icase) = true;
        continue;
    end
    Om_tot = Om * steam_generator.Nt * 2;
    Pi = pi * steam_generator.outermost_tube.outer_radius_m;
    Deq = 4*Om/Pi;
    Deq_pb_vec(icase) = Deq;

    % Inizializzazione: deve essere ripetuta a ogni p/D
    L = 0;
    Q = 0;
    T_pb = T_pb_in;
    T_H201 = T_H20_in1;
    T_H202 = T_H20_in2;
    h1 = h1_in;
    h2 = h2_in;
    tries = 0;
    Q_flux = 100;
    stop = 0;
    failed = false;

    % Vettori profilo per questo valore di p/D
    z_vec = 0;
    T_pb_vec = T_pb;
    T_H201_vec = T_H201;
    T_H202_vec = T_H202;
    h_conv0_vec = NaN;
    h_conv1_vec = NaN;
    h_conv2_vec = NaN;
    q1_lin_vec = NaN;
    q2_lin_vec = NaN;
    Q_cum_vec = 0;

    fprintf('\n--- Caso %d/%d: p/D = %.4f | p = %.6f m | Deq_Pb = %.6f m ---\n', ...
            icase, n_cases, p_D, steam_generator.p, Deq);

    while Q < Q_target
        if L >= L_max
            warning('p/D = %.4f: raggiunto L_max = %.2f m prima di Q_target.', p_D, L_max);
            failed = true;
            break;
        end

        state1 = H2O_state(T_H201, H2O, h1);
        state2 = H2O_state(T_H202, H2O, h2);

        toll = 100;
        h_conv0 = calcpb(T_pb, m_pb, Om_tot, Deq, p_D, materiali);

        % Convezione lato riser/anulare
        if h_f < h1 && h1 < h_g
            while toll > 0.05 && tries < 50
                stop = 1;
                q_flux = Q_flux / perimetro_2;
                h_conv1 = H2O_htc_Shah(state1, G_s, Deq_s, q_flux, H2O);
                Rtot1 = R_T91_1 + R_T91_2 + R_He + ...
                        1/(h_conv0*perimetro_1) + 1/(h_conv1*perimetro_2);
                Q_new = (T_pb - T_H201) / Rtot1;
                toll = abs(Q_flux - Q_new);
                Q_flux = 0.5*Q_new + 0.5*Q_flux;
                tries = tries + 1;
            end
        else
            h_conv1 = H2O_htc_monofase(state1, G_s, Deq_s, a);
        end

        % Nel modello originale il downcomer deve restare monofase
        if h_f < h2 && h2 < h_g
            warning('p/D = %.4f: ebollizione nel downcomer a L = %.4f m.', p_D, L);
            failed = true;
            break;
        else
            h_conv2 = h_interno(state2, G_i, Deq1);
        end

        % Potenza locale Pb -> riser e riser -> downcomer
        Rtot1 = R_T91_1 + R_T91_2 + R_He + ...
                1/(h_conv0*perimetro_1) + 1/(h_conv1*perimetro_2);
        Q1 = (T_pb - T_H201) / Rtot1;  % [W] per tubo sul tratto Delta_z
        if Q1 <= 0
            warning('p/D = %.4f: Q1 non positivo a L = %.4f m.', p_D, L);
            failed = true;
            break;
        end

        Q_flux = Q1;
        Q = Q + Q1*steam_generator.Nt;

        Rtot2 = R_T91_3 + R_T91_4 + R_iso + ...
                1/(h_conv1*perimetro_3) + 1/(h_conv2*perimetro_4);
        Q2 = (T_H201 - T_H202) / Rtot2;  % [W] per tubo sul tratto Delta_z
        if Q2 < 0
            warning('p/D = %.4f: Q2 negativo a L = %.4f m.', p_D, L);
        end

        % Aggiornamento energetico dei tre flussi
        T_pb = T_pb - Q1*steam_generator.Nt / ...
               (m_pb*materiali.pb.cp(T_pb));

        if stop == 0
            T_H201 = T_H201 + (-Q1 + Q2)*steam_generator.Nt / ...
                     (m_s*state1.Cp*1000);
        end
        T_H202 = T_H202 + Q2*steam_generator.Nt / ...
                 (m_s*state2.Cp*1000);

        h1 = h1 - (Q1 - Q2)*steam_generator.Nt/(1000*m_s);
        h2 = h2 + Q2*steam_generator.Nt/(1000*m_s);

        tries = 0;
        L = L + Delta_z;
        toll = 100;
        stop = 0;

        % Salvataggio dei profili
        z_vec(end+1) = L; %#ok<SAGROW>
        T_pb_vec(end+1) = T_pb; %#ok<SAGROW>
        T_H201_vec(end+1) = T_H201; %#ok<SAGROW>
        T_H202_vec(end+1) = T_H202; %#ok<SAGROW>
        h_conv0_vec(end+1) = h_conv0; %#ok<SAGROW>
        h_conv1_vec(end+1) = h_conv1; %#ok<SAGROW>
        h_conv2_vec(end+1) = h_conv2; %#ok<SAGROW>
        q1_lin_vec(end+1) = (Q1/Delta_z)/1e3; %#ok<SAGROW> % [kW/m] per tubo
        q2_lin_vec(end+1) = (Q2/Delta_z)/1e3; %#ok<SAGROW> % [kW/m] per tubo
        Q_cum_vec(end+1) = Q/1e6; %#ok<SAGROW>              % [MW] totale fascio
    end

    if failed
        failed_vec(icase) = true;
    else
        L_vec(icase) = L;
        T_pb_out_vec(icase) = T_pb;
        Q_end_vec(icase) = Q;
        fprintf('RISULTATO: p/D = %.4f | L = %.3f m | T_pb_out = %.2f °C | Q = %.3f MW\n', ...
                p_D, L, T_pb, Q/1e6);
    end

    profiles{icase} = struct( ...
        'z_m', z_vec, ...
        'T_pb_C', T_pb_vec, ...
        'T_riser_C', T_H201_vec, ...
        'T_downcomer_C', T_H202_vec, ...
        'h_pb_W_m2K', h_conv0_vec, ...
        'h_riser_W_m2K', h_conv1_vec, ...
        'h_downcomer_W_m2K', h_conv2_vec, ...
        'q1_kW_m', q1_lin_vec, ...
        'q2_kW_m', q2_lin_vec, ...
        'Q_cum_MW', Q_cum_vec);
end

%% RIPRISTINO DEI PARAMETRI GEOMETRICI NOMINALI
steam_generator.p = p_nom;
steam_generator.p_D = p_D_nom;

%% TABELLA RISULTATI
risultati_pD = table(p_D_vec(:), pitch_vec(:), Deq_pb_vec(:), ...
                     L_vec(:), T_pb_out_vec(:), Q_end_vec(:)/1e6, failed_vec(:), ...
    'VariableNames', {'p_D','pitch_m','Deq_Pb_m','L_m','T_Pb_out_C','Q_MW','failed'});

disp(risultati_pD);

%% GRAFICI PARAMETRICI
figure('Name','Lunghezza in funzione di p/D');
plot(p_D_vec, L_vec, "Color", "#8B4513", 'LineWidth', 1.5);
grid on;
xlabel('p/D');
ylabel('L [m]');
%title('Lunghezza richiesta in funzione di p/D');

figure('Name','Temperatura uscita piombo in funzione di p/D');
plot(p_D_vec, T_pb_out_vec, 'o-', 'LineWidth', 1.5);
grid on;
xlabel('p/D');
ylabel('T_{Pb,out} [°C]');
%title('Temperatura finale del piombo in funzione di p/D');

figure('Name','Diametro equivalente lato piombo in funzione di p/D');
plot(p_D_vec, Deq_pb_vec, 'o-', 'LineWidth', 1.5);
grid on;
xlabel('p/D [-]');
ylabel('D_{eq,Pb} [m]');
title('Diametro equivalente lato piombo in funzione di p/D');

% Esempio: profilo termico per ogni caso convergente
figure('Name','Profili di temperatura del piombo');
hold on;
for icase = 1:n_cases
    if ~isempty(profiles{icase}) && ~failed_vec(icase)
        plot(profiles{icase}.z_m, profiles{icase}.T_pb_C, ...
             'LineWidth', 1.2, ...
             'DisplayName', sprintf('p/D = %.3f', p_D_vec(icase)));
    end
end
grid on;
xlabel('z [m]');
ylabel('T_{Pb} [°C]');
title('Profilo assiale della temperatura del piombo');
legend('Location','best');
hold off;

%% FUNZIONI LOCALI
function state = H2O_state(T, H2O, h)
    % Restituisce le proprieta' locali dell'acqua/vapore.
    has_h = (nargin >= 3) && ~isempty(h);
    Tsat = H2O.bifase.Tsat;

    if has_h
        h_f = H2O.sub.h(end);
        h_g = H2O.sur.h(1);
    end

    if has_h && (h >= h_f) && (h <= h_g)
        state.region = "bifase";
        state.x = (h - h_f)/(h_g - h_f);
        state.Temperatura = Tsat;
        state.Densit = 1/((1-state.x)/H2O.bifase.rhof + ...
                          state.x/H2O.bifase.rhog);
        state.viscosit = ppval(H2O.bifase.pp.mu, state.x);
        state.Cp = ppval(H2O.bifase.pp.cp, state.x);
        state.k = ppval(H2O.bifase.pp.k, state.x);
    elseif (~has_h && T < Tsat) || (has_h && h < h_f)
        state.region = "subcooled";
        state.Temperatura = T;
        state.Densit = ppval(H2O.sub.pp.rho, T);
        state.viscosit = ppval(H2O.sub.pp.mu, T);
        state.Cp = ppval(H2O.sub.pp.cp, T);
        state.k = ppval(H2O.sub.pp.k, T);
    else
        state.region = "superheated";
        state.Temperatura = T;
        state.Densit = ppval(H2O.sur.pp.rho, T);
        state.viscosit = ppval(H2O.sur.pp.mu, T);
        state.Cp = ppval(H2O.sur.pp.cp, T);
        state.k = ppval(H2O.sur.pp.k, T);
    end
end

function h_conv = H2O_htc_monofase(state, G_s, Deq_s, a)
    % Correlazione monofase per l'intercapedine anulare.
    Cp_SI = state.Cp*1000;
    Re = G_s*Deq_s/state.viscosit;
    Pr = state.viscosit*Cp_SI/state.k;
    Re_star = Re*((1+a^2)*log(a)+(1-a^2))/((1-a)^2*log(a));
    f_ann = (1.8*log10(Re_star)-1.5)^(-2);
    phi = 1.07 + 900/Re - 0.63/(1+10*Pr);
    F_ann = 0.75*a^(-0.17);
    K = 1;
    Nu = ((f_ann/8)*Re*Pr)/(phi+12.7*sqrt(f_ann/8)*(Pr^(2/3)-1))*F_ann*K;
    h_conv = Nu*state.k/Deq_s;
end

function h_tp = H2O_htc_Shah(state, G_s, D_eq, q_flux, H2O)
    % Correlazione di Shah per ebollizione satura.
    x = state.x;
    rho_l = H2O.bifase.rhof;
    rho_v = H2O.bifase.rhog;
    mu_l = H2O.bifase.muf;
    Cp_l = H2O.bifase.cpf*1000;
    kg_l = H2O.bifase.kf;
    h_fg = H2O.bifase.hfg*1000;

    if x <= 0 || x >= 1
        error('Shah: il titolo deve essere compreso tra 0 e 1.');
    end

    Pr_l = mu_l*Cp_l/kg_l;
    Re_l = G_s*(1-x)*D_eq/mu_l;
    h_l = 0.023*Re_l^0.8*Pr_l^0.4*kg_l/D_eq;
    Bo = q_flux/(G_s*h_fg);
    Co = ((1-x)/x)^0.8*sqrt(rho_v/rho_l);
    N = Co;
    psi_cb = 1.8/N^0.8;

    if N > 1
        if Bo > 0.3e-4
            psi_nb = 230*sqrt(Bo);
        else
            psi_nb = 1 + 46*sqrt(Bo);
        end
        psi = max(psi_nb, psi_cb);
    elseif N > 0.1
        if Bo >= 11e-4
            F = 14.7;
        else
            F = 15.43;
        end
        psi_bs = F*sqrt(Bo)*exp(2.74*N^(-0.1));
        psi = max(psi_bs, psi_cb);
    else
        if Bo >= 11e-4
            F = 14.7;
        else
            F = 15.43;
        end
        psi_bs = F*sqrt(Bo)*exp(2.47*N^(-0.15));
        psi = max(psi_bs, psi_cb);
    end
    h_tp = psi*h_l;
end

function h_int = h_interno(state, G_i, Deq_i)
    Re = G_i*Deq_i/state.viscosit;
    Pr = state.viscosit*state.Cp*1000/state.k;
    Nu = 0.023*Re^0.8*Pr^0.4;
    h_int = Nu*state.k/Deq_i;
end

function h_conv = calcpb(T, m_pb, Om_tot, Deq, p_D, materiali)
    % Correlazione lato piombo: p/D parametrico e diametro idraulico coerente
    % con la geometria aggiornata al variare del passo.
    rho = materiali.pb.rho(T);
    V_pb = m_pb/(Om_tot*rho);
    Re = rho*V_pb*Deq/materiali.pb.mu(T);
    Pr = materiali.pb.mu(T)*materiali.pb.cp(T)/materiali.pb.k(T);
    Pe = Re*Pr;
    Nu = 7.55*p_D - 20*p_D^(-13) + ...
         0.041*p_D^(-2)*Pe^(0.56 + 0.19*p_D);
    h_conv = Nu*materiali.pb.k(T)/Deq;
end
