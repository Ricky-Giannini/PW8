%% ANALISI PARAMETRICA PRESSIONE (150 - 210 bar) - MODELLO A 3 FLUSSI
clear; clc; close all;
d2k = 273.15;

% Carica geometria, nocciolo, SG e materiali
dati_2; 

% Pressioni da 150 a 210 bar (passo 1 bar)
P_vec = 150:1:210;

% Materiale isolante [W/(m*K)]
k_iso = 0.05;

%% 1. GEOMETRIA E BILANCIO PIOMBO (costanti al variare di P)
Om     = sqrt(3)/4*steam_generator.p^2 - (pi/2)*steam_generator.outermost_tube.outer_radius_m^2;
Om_tot = Om*steam_generator.Nt*2;
Pi     = pi*steam_generator.outermost_tube.outer_radius_m;
Deq    = 4*Om/Pi;

m_pb       = steam_generator.coolant_mass_flow_kg_s;
T_pb_in    = coolant.outlet_temperature_C;
T_pb_out   = coolant.inlet_temperature_C;
delta_h_pb = integral(@(T) materiali.pb.cp(T), T_pb_out, T_pb_in);
W_pb       = m_pb*delta_h_pb;

% Resistenze conduttive per 0.5 cm (0.005 m) di tubo
R_T91_1 = log(steam_generator.outermost_tube.outer_radius_m/steam_generator.outermost_tube.inner_radius_m)/(2*pi*materiali.T91.k*0.005); 
R_T91_2 = log(steam_generator.outer_tube.outer_radius_m/steam_generator.outer_tube.inner_radius_m)/(2*pi*materiali.T91.k*0.005);
R_He    = log(steam_generator.outermost_tube.inner_radius_m/steam_generator.outer_tube.outer_radius_m)/(2*pi*materiali.He.k*0.005);

R_T91_3 = log(steam_generator.slave_tube.outer_radius_m/steam_generator.slave_tube.inner_radius_m)/(2*pi*materiali.T91.k*0.005); 
R_T91_4 = log(steam_generator.inner_tube.outer_radius_m/steam_generator.inner_tube.inner_radius_m)/(2*pi*materiali.T91.k*0.005);
R_iso   = log(steam_generator.inner_tube.inner_radius_m/steam_generator.slave_tube.outer_radius_m)/(2*pi*k_iso*0.005);

% Perimetri e sezioni (step 5 mm)
perimetro_1 = 0.005*2*pi*steam_generator.outermost_tube.outer_radius_m;
A_o         = pi*(steam_generator.outer_tube.inner_radius_m^2 - steam_generator.inner_tube.outer_radius_m^2);
perimetro_2 = 0.005*2*pi*steam_generator.outer_tube.inner_radius_m;
Deq_s       = 2*(steam_generator.outer_tube.inner_radius_m - steam_generator.inner_tube.outer_radius_m);
a           = steam_generator.inner_tube.outer_radius_m / steam_generator.outer_tube.inner_radius_m;
perimetro_3 = 0.005*2*pi*steam_generator.inner_tube.outer_radius_m;
perimetro_4 = 0.005*2*pi*steam_generator.slave_tube.inner_radius_m;
A_4         = pi*steam_generator.slave_tube.inner_radius_m^2;
Deq1        = 2*steam_generator.slave_tube.inner_radius_m;

% Preallocazione vettori risultati
L_vec    = nan(size(P_vec));
Tsat_vec = nan(size(P_vec));
m_s_vec  = nan(size(P_vec));

%% 2. CICLO FOR SULLE PRESSIONI
for k = 1:length(P_vec)
    P = P_vec(k);
    
    % Legge direttamente la tabella della pressione corrente
    Tabella_H20 = readtable("modello/tabelle_H2O/Tabella_" + string(P) + ".xlsx", VariableNamingRule='preserve');
    i_sat = find(abs(diff(Tabella_H20.Temperatura)) < 1e-8, 1);
    
    % --- COSTRUZIONE STRUCT H2O ---
    clear H2O
    H2O.sub.T   = Tabella_H20.Temperatura(1:i_sat);
    H2O.sub.h   = Tabella_H20.entalpia(1:i_sat);
    H2O.sub.rho = Tabella_H20.Densit(1:i_sat);
    H2O.sub.mu  = Tabella_H20.viscosit(1:i_sat);
    H2O.sub.cp  = Tabella_H20.Cp(1:i_sat);
    H2O.sub.k   = Tabella_H20.k(1:i_sat);

    H2O.bifase.Tsat = Tabella_H20.Temperatura(i_sat);
    H2O.bifase.hf   = Tabella_H20.entalpia(i_sat);
    H2O.bifase.hg   = Tabella_H20.entalpia(i_sat+1);
    H2O.bifase.hfg  = H2O.bifase.hg - H2O.bifase.hf;
    H2O.bifase.rhof = Tabella_H20.Densit(i_sat);
    H2O.bifase.rhog = Tabella_H20.Densit(i_sat+1);
    H2O.bifase.cpf  = Tabella_H20.Cp(i_sat);
    H2O.bifase.cpg  = Tabella_H20.Cp(i_sat+1);
    H2O.bifase.muf  = Tabella_H20.viscosit(i_sat);
    H2O.bifase.mug  = Tabella_H20.viscosit(i_sat+1);
    H2O.bifase.kf   = Tabella_H20.k(i_sat);
    H2O.bifase.kg   = Tabella_H20.k(i_sat+1);

    H2O.sur.T   = Tabella_H20.Temperatura(i_sat+1:end);
    H2O.sur.h   = Tabella_H20.entalpia(i_sat+1:end);
    H2O.sur.rho = Tabella_H20.Densit(i_sat+1:end);
    H2O.sur.mu  = Tabella_H20.viscosit(i_sat+1:end);
    H2O.sur.cp  = Tabella_H20.Cp(i_sat+1:end);
    H2O.sur.k   = Tabella_H20.k(i_sat+1:end);

    % Interpolazioni pchip
    H2O.sub.pp.h        = pchip(H2O.sub.T, H2O.sub.h);
    H2O.sub.pp.rho      = pchip(H2O.sub.T, H2O.sub.rho);
    H2O.sub.pp.mu       = pchip(H2O.sub.T, H2O.sub.mu);
    H2O.sub.pp.cp       = pchip(H2O.sub.T, H2O.sub.cp);
    H2O.sub.pp.k        = pchip(H2O.sub.T, H2O.sub.k);
    H2O.sub.pp.T_from_h = pchip(H2O.sub.h, H2O.sub.T);

    H2O.bifase.x     = [0 1];
    H2O.bifase.pp.mu = pchip(H2O.bifase.x, [H2O.bifase.muf H2O.bifase.mug]);
    H2O.bifase.pp.cp = pchip(H2O.bifase.x, [H2O.bifase.cpf H2O.bifase.cpg]);
    H2O.bifase.pp.k  = pchip(H2O.bifase.x, [H2O.bifase.kf  H2O.bifase.kg]);

    H2O.sur.pp.h        = pchip(H2O.sur.T, H2O.sur.h);
    H2O.sur.pp.rho      = pchip(H2O.sur.T, H2O.sur.rho);
    H2O.sur.pp.mu       = pchip(H2O.sur.T, H2O.sur.mu);
    H2O.sur.pp.cp       = pchip(H2O.sur.T, H2O.sur.cp);
    H2O.sur.pp.k        = pchip(H2O.sur.T, H2O.sur.k);
    H2O.sur.pp.T_from_h = pchip(H2O.sur.h, H2O.sur.T);

    % --- ENTALPIE INGRESSO/USCITA SECONDARIO ---
    T_H20_in1 = 450;
    T_H20_in2 = 335;
    ind1 = find(Tabella_H20.Temperatura == T_H20_in1, 1);
    ind2 = find(Tabella_H20.Temperatura == T_H20_in2, 1);
    h1   = Tabella_H20.entalpia(ind1);
    h2   = Tabella_H20.entalpia(ind2);

    % Portata acqua [kg/s]
    m_s      = W_pb / ((h1 - h2)*1e3);
    m_s_tube = m_s / steam_generator.Nt;
    G_s      = m_s_tube / A_o;
    G_i      = m_s_tube / A_4;

    h_f = H2O.sub.h(end);
    h_g = H2O.sur.h(1);

    L = 0; Q = 0;
    T_pb   = T_pb_in;
    T_H201 = T_H20_in1;
    T_H202 = T_H20_in2;
    tries = 0; Q_flux = 100; stop = 0;
    failed = false;

    % --- CICLO WHILE 3 FLUSSI ---
    while Q <= 37.5*10^6
        state1 = H2O_state(T_H201, H2O, h1);
        state2 = H2O_state(T_H202, H2O, h2);
        toll = 100;

        h_conv0 = calcpb(T_pb, m_pb, Om_tot, materiali, steam_generator);

        if h_f < h1 && h1 < h_g
            while toll > 0.05 && tries < 50
                stop = 1;
                q_flux  = Q_flux / perimetro_2;
                h_conv1 = H2O_htc_Shah(state1, G_s, Deq_s, q_flux, H2O);
                Rtot1   = R_T91_1 + R_T91_2 + R_He + 1/(h_conv0*perimetro_1) + 1/(h_conv1*perimetro_2);
                Q_new   = (T_pb - T_H201) / Rtot1;
                toll    = abs(Q_flux - Q_new);
                Q_flux  = 0.5*Q_new + 0.5*Q_flux;
                tries   = tries + 1;
            end
        else
            h_conv1 = H2O_htc_monofase(state1, G_s, Deq_s, a);
        end

        if h_f < h2 && h2 < h_g
            fprintf('[ERR] P = %3d bar: ebollizione nel downcomer a L = %.3f m\n', P, L);
            failed = true;
            break;
        else
            h_conv2 = h_interno(state2, G_i, Deq1);
        end

        Rtot1 = R_T91_1 + R_T91_2 + R_He + 1/(h_conv0*perimetro_1) + 1/(h_conv1*perimetro_2);
        Q1    = (T_pb - T_H201) / Rtot1;
        if Q1 <= 0
            fprintf('[ERR] P = %3d bar: errore calore 1 negativo a L = %.3f m\n', P, L);
            failed = true;
            break;
        end

        Q_flux = Q1;
        Q      = Q + Q1*steam_generator.Nt;
        Rtot2  = R_T91_3 + R_T91_4 + R_iso + 1/(h_conv1*perimetro_3) + 1/(h_conv2*perimetro_4);
        Q2     = (T_H201 - T_H202) / Rtot2;

        T_pb = (-Q1*steam_generator.Nt)/(m_pb*materiali.pb.cp(T_pb)) + T_pb;
        if stop == 0
            T_H201 = (-Q1*steam_generator.Nt + Q2*steam_generator.Nt)/(m_s*state1.Cp*1000) + T_H201;
        end
        T_H202 = (Q2*steam_generator.Nt/(m_s*state2.Cp*1000)) + T_H202;
        h1     = -(Q1 - Q2)/1000*steam_generator.Nt/m_s + h1;
        h2     = (Q2)/1000*steam_generator.Nt/m_s + h2;

        tries = 0;
        L     = L + 0.005;
        toll  = 100;
        stop  = 0;
    end

    Tsat_vec(k) = H2O.bifase.Tsat;
    m_s_vec(k)  = m_s;
    if ~failed
        L_vec(k) = L;
        fprintf('[OK]  P = %3d bar | Tsat = %.1f °C | L = %.3f m | T_pb_out = %.2f °C\n', ...
                P, H2O.bifase.Tsat, L, T_pb);
    end
end

%% 4. FUNZIONI LOCALI
function state = H2O_state(T, H2O, h)
    has_h = (nargin >= 3) && ~isempty(h);
    Tsat  = H2O.bifase.Tsat;
    if has_h
        h_f = H2O.sub.h(end);
        h_g = H2O.sur.h(1);
    end
    if has_h && (h >= h_f) && (h <= h_g)
        state.region      = "bifase";
        state.x           = (h - h_f) / (h_g - h_f);
        state.Temperatura = Tsat;
        state.Densit      = 1 / ((1 - state.x) / H2O.bifase.rhof + state.x / H2O.bifase.rhog);
        state.viscosit    = ppval(H2O.bifase.pp.mu, state.x);
        state.Cp          = ppval(H2O.bifase.pp.cp, state.x);
        state.k           = ppval(H2O.bifase.pp.k, state.x);
    elseif (~has_h && T < Tsat) || (has_h && h < h_f)
        state.region      = "subcooled";
        state.Temperatura = T;
        state.Densit      = ppval(H2O.sub.pp.rho, T);
        state.viscosit    = ppval(H2O.sub.pp.mu, T);
        state.Cp          = ppval(H2O.sub.pp.cp, T);
        state.k           = ppval(H2O.sub.pp.k, T);
    else
        state.region      = "superheated";
        state.Temperatura = T;
        state.Densit      = ppval(H2O.sur.pp.rho, T);
        state.viscosit    = ppval(H2O.sur.pp.mu, T);
        state.Cp          = ppval(H2O.sur.pp.cp, T);
        state.k           = ppval(H2O.sur.pp.k, T);
    end
end

function [h_conv] = H2O_htc_monofase(state, G_s, Deq_s, a)
    Cp_SI   = state.Cp*1000;
    Re      = G_s*Deq_s/state.viscosit;
    Pr      = state.viscosit*Cp_SI/state.k;
    Re_star = Re*((1+a^2)*log(a)+(1-a^2))/((1-a)^2*log(a));
    f_ann   = (1.8*log10(Re_star)-1.5)^(-2);
    phi     = 1.07 + 900/Re - 0.63/(1+10*Pr);
    F_ann   = 0.75*a^(-0.17);
    K       = 1;
    Nu      = ((f_ann/8)*Re*Pr)/(phi+12.7*sqrt(f_ann/8)*(Pr^(2/3)-1))*F_ann*K;
    h_conv  = Nu*state.k/Deq_s;
end

function [h_tp] = H2O_htc_Shah(state, G_s, D_eq, q_flux, H2O)
    x     = state.x;
    rho_l = H2O.bifase.rhof;
    rho_v = H2O.bifase.rhog;
    mu_l  = H2O.bifase.muf;
    Cp_l  = H2O.bifase.cpf*1000;
    kg_l  = H2O.bifase.kg;
    h_fg  = H2O.bifase.hfg*1000;
    if x <= 0 || x >= 1
        error('Shah: il titolo deve essere compreso tra 0 e 1.');
    end
    Pr_l   = mu_l*Cp_l/kg_l;
    Re_l   = G_s*(1-x)*D_eq/mu_l;
    h_l    = 0.023*Re_l^0.8*Pr_l^0.4*kg_l/D_eq;
    Bo     = q_flux/(G_s*h_fg);
    Co     = ((1-x)/x)^0.8*sqrt(rho_v/rho_l);
    N      = Co;
    psi_cb = 1.8/N^0.8;
    if N > 1
        if Bo > 0.3e-4, psi_nb = 230*sqrt(Bo); else, psi_nb = 1 + 46*sqrt(Bo); end
        psi = max(psi_nb, psi_cb);
    elseif N > 0.1
        if Bo >= 11e-4, F = 14.7; else, F = 15.43; end
        psi_bs = F*sqrt(Bo)*exp(2.74*N^(-0.1));
        psi = max(psi_bs, psi_cb);
    else
        if Bo >= 11e-4, F = 14.7; else, F = 15.43; end
        psi_bs = F*sqrt(Bo)*exp(2.47*N^(-0.15));
        psi = max(psi_bs, psi_cb);
    end
    h_tp = psi*h_l;
end

function [h_int] = h_interno(state, G_i, Deq_i)
    Re    = G_i*Deq_i/state.viscosit;
    Pr    = state.viscosit*state.Cp*1000/state.k;
    Nu    = 0.023*Re^0.8*Pr^0.4;
    h_int = Nu*state.k/Deq_i;
end

function h_conv = calcpb(T, m_pb, Om_tot, materiali, steam_generator)
    V_pb   = m_pb/(Om_tot*materiali.pb.rho(T));
    Re     = materiali.pb.rho(T)*V_pb*(3.8819*10^-2)/materiali.pb.mu(T);
    Pr     = materiali.pb.mu(T)*materiali.pb.cp(T)/materiali.pb.k(T);
    Pe     = Re*Pr;
    Nu     = 7.55*steam_generator.p_D-20*steam_generator.p_D^-13+0.041*steam_generator.p_D^-2*Pe^(0.56+0.19*steam_generator.p_D);
    h_conv = Nu*materiali.pb.k(T)/(3.8819*10^-2);
end
