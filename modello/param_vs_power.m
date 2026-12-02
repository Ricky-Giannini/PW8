%% LUNGHEZZA DEL GENERATORE DI VAPORE IN FUNZIONE DELLA POTENZA TERMICA
% Prerequisiti nel workspace: steam_generator, coolant, core, materiali, H2O
%
% Il modello e' "power driven": l'unico input e' la potenza W_pb.
%   - portata di piombo per SG costante (m_pb)
%   - T_pb_in costante (coolant.outlet_temperature_C)
%   - W_pb determina T_pb_out:  W = m_pb * integral(cp, T_out, T_in)
%   - rho, mu, k, cp del piombo valutate alla Tmean = (T_in+T_out)/2
%     -> cambiano v_pb, Re, Pr, h_pb
%   - stato in/out del secondario fissato -> m_s = W/(h_out-h_in)

%% INPUT

W_pb_input = core.thermal_power_MW*1e6/8;    % [W]        % [W]  <-- IMPOSTA QUI la potenza (es. 80e6).
                          % Se vuoto usa la potenza nominale.
T_pb_min   = 330;         % limite inferiore per T_pb_out [C] (fusione Pb ~327 C)

dL    = 0.5;              % passo di ricerca [m]
L_min = 0.2;              % lunghezza minima ammessa [m]
L_max = 30;               % lunghezza massima ammessa [m]
L0    = 1;                % primo tentativo [m]


%% GEOMETRIA LATO PIOMBO (indipendente dalla potenza)

Om   = sqrt(3)/4*steam_generator.p^2 - ...
       (pi/2)*steam_generator.outermost_tube.outer_radius_m^2;
Om_tot = Om*steam_generator.Nt*2;
P_pb = pi*steam_generator.outermost_tube.outer_radius_m;
Deq  = 4*Om/P_pb;

% Dati passati alla funzione del lato piombo
base.rho   = materiali.pb.rho;
base.mu    = materiali.pb.mu;
base.k     = materiali.pb.k;
base.cp    = materiali.pb.cp;
base.Deq   = Deq;
base.P_pb  = P_pb;
base.Om_tot = Om_tot;
base.p_D   = steam_generator.p_D;
base.core_flow = core.coolant_mass_flow_kg_s;
base.n_SG  = 8;


%% RESISTENZE CONDUTTIVE (indipendenti dalla potenza)

R.T91_l = ...
    log(steam_generator.outermost_tube.outer_radius_m/ ...
        steam_generator.outermost_tube.inner_radius_m)/(2*pi*materiali.T91.k) + ...
    log(steam_generator.outer_tube.outer_radius_m/ ...
        steam_generator.outer_tube.inner_radius_m)/(2*pi*materiali.T91.k);

R.He_l = ...
    log(steam_generator.outermost_tube.inner_radius_m/ ...
        steam_generator.outer_tube.outer_radius_m)/(2*pi*materiali.He.k);


%% BILANCIO ENERGETICO

% Portata di piombo per singolo SG (costante) [kg/s]
m_pb = steam_generator.coolant_mass_flow_kg_s;

T_pb_in      = coolant.outlet_temperature_C;   % fissa
T_pb_out_nom = coolant.inlet_temperature_C;    % solo riferimento nominale

delta_h_nom = integral(@(T) materiali.pb.cp(T),T_pb_out_nom,T_pb_in);
W_nom = m_pb*delta_h_nom;

% Potenza di progetto
if isempty(W_pb_input)
    W_pb = W_nom;
else
    W_pb = W_pb_input;
end

% Temperatura di uscita del piombo che corrisponde a W_pb
dh_target = W_pb/m_pb;
f_T = @(T) integral(@(x) materiali.pb.cp(x),T,T_pb_in) - dh_target;

if f_T(T_pb_min) < 0
    error('W = %.3f MW non raggiungibile con T_pb_out >= %.0f C.', ...
          W_pb/1e6,T_pb_min);
end

T_pb_out = fzero(f_T,[T_pb_min T_pb_in]);
Tmean    = (T_pb_in+T_pb_out)/2;

% Secondario: stato in/out fissato, portata dalla potenza
h_s_in  = H2O.sub.h(1);      % [kJ/kg]
h_s_out = H2O.sur.h(end);    % [kJ/kg]
m_s = W_pb/((h_s_out-h_s_in)*1e3);

fprintf('\n--- BILANCIO ENERGETICO ---\n');
fprintf('Potenza Pb = %.3f MW (nominale %.3f MW)\n',W_pb/1e6,W_nom/1e6);
fprintf('Portata Pb = %.3f kg/s\n',m_pb);
fprintf('T_pb_in = %.1f C | T_pb_out = %.2f C | Tmean = %.2f C\n', ...
    T_pb_in,T_pb_out,Tmean);
fprintf('Entalpia H2O ingresso = %.3f kJ/kg\n',h_s_in);
fprintf('Entalpia H2O uscita = %.3f kJ/kg\n',h_s_out);
fprintf('Portata H2O = %.3f kg/s\n',m_s);


%% LATO PIOMBO ALLA Tmean

[R_pb_l,h_pb,v_pb] = lead_side_resistance(Tmean,base);
R.rhpb_l = R_pb_l;

fprintf('v_pb = %.3f m/s | h_pb = %.1f W/(m2 K)\n',v_pb,h_pb);


%% GEOMETRIA E PORTATA DEL SECONDARIO

D_i_s = steam_generator.inner_tube.external_diameter_m;
D_o_s = 2*steam_generator.outer_tube.inner_radius_m;

A_o       = pi/4*(D_o_s^2-D_i_s^2);
P_wet_s   = pi*(D_o_s+D_i_s);
P_heat_s  = pi*D_o_s;
Deq_s     = 4*A_o/P_wet_s;
a         = D_i_s/D_o_s;
D_eq_Shah = 4*A_o/P_heat_s;

m_s_tube = m_s/steam_generator.Nt;
G_s = m_s_tube/A_o;


%% PARAMETRI PASSATI ALLE FUNZIONI LOCALI

p.Nt        = steam_generator.Nt;
p.W_pb      = W_pb;
p.m_pb      = m_pb;
p.T_pb_out  = T_pb_out;
p.m_s       = m_s;
p.h_s_in    = h_s_in;
p.H2O       = H2O;
p.cp_pb     = materiali.pb.cp;
p.R         = R;
p.G_s       = G_s;
p.Deq_s     = Deq_s;
p.a         = a;
p.D_eq_Shah = D_eq_Shah;
p.P_heat_s  = P_heat_s;


%% RICERCA DELLA LUNGHEZZA

L_solution = SG_find_length(p,L0,dL,L_min,L_max);

fprintf('\n--- SOLUZIONE ---\n');
if isnan(L_solution)
    warning(['Lunghezza non trovata in [%.2f, %.2f] m. ' ...
             'Controlla pinch di temperatura e limiti L_min/L_max.'], ...
            L_min,L_max);
else
    W_solution = SG_power_at_L(L_solution,p);
    fprintf('L = %.4f m\n',L_solution);
    fprintf('Wcalc = %.4f MW\n',W_solution/1e6);
    fprintf('Wtarget = %.4f MW\n',W_pb/1e6);
    fprintf('Errore = %.4f %%\n',abs(W_solution-W_pb)/W_pb*100);
end


%% FUNZIONI LOCALI

function [R_pb_l,h_pb,v_pb] = lead_side_resistance(Tmean,b)
    % Convezione lato piombo (Ushakov) con proprieta' alla Tmean.

    rho = b.rho(Tmean);
    mu  = b.mu(Tmean);
    k   = b.k(Tmean);
    cp  = b.cp(Tmean);

    v_pb = b.core_flow/(rho*b.Om_tot*b.n_SG);
    Re = rho*v_pb*b.Deq/mu;
    Pr = mu*cp/k;
    Pe = Re*Pr;

    pD = b.p_D;
    Nu = 7.55*pD - 20*pD^(-13) + ...
         0.041*pD^(-2)*Pe^(0.56 + 0.19*pD);

    h_pb = Nu*k/b.Deq;
    R_pb_l = 1/(h_pb*2*b.P_pb);
end


function L_sol = SG_find_length(p,L0,dL,L_min,L_max)
    % Cerca L tale che SG_power_at_L(L,p) = p.W_pb.
    % Individua un intervallo [L_a L_b] che racchiude la radice,
    % poi raffina con fzero.

    f = @(L) SG_power_at_L(L,p) - p.W_pb;

    L_a = L0;
    f_a = f(L_a);

    if f_a < 0
        % Potenza insufficiente: allungo
        L_b = L_a;
        f_b = f_a;
        while f_b < 0 && L_b < L_max
            L_a = L_b;
            L_b = min(L_b+dL,L_max);
            f_b = f(L_b);
        end
        if f_b < 0
            L_sol = NaN;
            return
        end
    else
        % Potenza gia' raggiunta: accorcio
        L_b = L_a;
        while f_a >= 0 && L_a > L_min
            L_b = L_a;
            L_a = max(L_a-dL,L_min);
            f_a = f(L_a);
        end
        if f_a >= 0
            L_sol = NaN;
            return
        end
    end

    L_sol = fzero(f,[L_a L_b]);
end


function state = H2O_state(h,H2O)
    % Restituisce le proprieta' locali dell'acqua/vapore.

    if h < H2O.bifase.hf
        % Liquido sottoraffreddato
        state.region = "subcooled";
        state.Temperatura = ppval(H2O.sub.pp.T_from_h,h);
        state.Densit = ppval(H2O.sub.pp.rho,state.Temperatura);
        state.viscosit = ppval(H2O.sub.pp.mu,state.Temperatura);
        state.Cp = ppval(H2O.sub.pp.cp,state.Temperatura);
        state.JouleTh = ppval(H2O.sub.pp.JouleTh,state.Temperatura);

    elseif h <= H2O.bifase.hg
        % Regione bifase
        state.region = "bifase";
        state.x = H2O.bifase.x_from_h(h);
        state.Temperatura = H2O.bifase.Tsat;

        % Densita' omogenea senza slip
        state.Densit = 1/((1-state.x)/H2O.bifase.rhof + ...
                          state.x/H2O.bifase.rhog);
        state.viscosit = ppval(H2O.bifase.pp.mu,state.x);
        state.Cp = ppval(H2O.bifase.pp.cp,state.x);
        state.JouleTh = ppval(H2O.bifase.pp.JouleTh,state.x);

    else
        % Vapore surriscaldato
        state.region = "superheated";
        state.Temperatura = ppval(H2O.sur.pp.T_from_h,h);
        state.Densit = ppval(H2O.sur.pp.rho,state.Temperatura);
        state.viscosit = ppval(H2O.sur.pp.mu,state.Temperatura);
        state.Cp = ppval(H2O.sur.pp.cp,state.Temperatura);
        state.JouleTh = ppval(H2O.sur.pp.JouleTh,state.Temperatura);
    end
end


function [h_conv,Re,Pr,Nu] = H2O_htc_monofase(state,G_s,Deq_s,a,L)
    % Correlazione monofase per l'intercapedine anulare (Gnielinski).

    Cp_SI = state.Cp*1000;
    Re = G_s*Deq_s/state.viscosit;
    Pr = state.viscosit*Cp_SI/state.JouleTh;

    Re_star = Re*((1+a^2)*log(a)+(1-a^2))/ ...
              ((1-a)^2*log(a));
    f_ann = (1.8*log10(Re_star)-1.5)^(-2);
    phi = 1.07 + 900/Re - 0.63/(1+10*Pr);
    F_ann = 0.75*a^(-0.17);
    K = 1;

    Nu = ((f_ann/8)*Re*Pr)/ ...
         (phi+12.7*sqrt(f_ann/8)*(Pr^(2/3)-1))* ...
         (1+(Deq_s/L)^(2/3))*F_ann*K;

    h_conv = Nu*state.JouleTh/Deq_s;
end


function [h_tp,Bo,Co] = H2O_htc_Shah(state,G_s,D_eq,q_flux,H2O)
    % Correlazione di Shah per ebollizione satura.

    x = state.x;

    rho_l = H2O.bifase.rhof;
    rho_v = H2O.bifase.rhog;
    mu_l = H2O.bifase.muf;
    Cp_l = H2O.bifase.cpf*1000;
    JouleTh_l = H2O.bifase.JouleThf;
    h_fg = H2O.bifase.hfg*1000;

    if x <= 0 || x >= 1
        error('Shah: il titolo deve essere compreso tra 0 e 1.');
    end

    Pr_l = mu_l*Cp_l/JouleTh_l;
    Re_l = G_s*(1-x)*D_eq/mu_l;
    h_l = 0.023*Re_l^0.8*Pr_l^0.4*JouleTh_l/D_eq;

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
        psi = max(psi_nb,psi_cb);

    elseif N > 0.1
        if Bo >= 11e-4
            F = 14.7;
        else
            F = 15.43;
        end
        psi_bs = F*sqrt(Bo)*exp(2.74*N^(-0.1));
        psi = max(psi_bs,psi_cb);

    else
        if Bo >= 11e-4
            F = 14.7;
        else
            F = 15.43;
        end
        psi_bs = F*sqrt(Bo)*exp(2.47*N^(-0.15));
        psi = max(psi_bs,psi_cb);
    end

    h_tp = psi*h_l;
end


function W_calc = SG_power_at_L(L,p)
    % Primo tentativo: flusso termico uniforme lungo il tubo.

    q0 = p.W_pb/(p.Nt*L);

    % Profilo di entalpia del secondario [kJ/kg]
    h_s_L = @(z) p.h_s_in + p.Nt*q0.*z/(p.m_s*1e3);

    % Profilo di temperatura del piombo [°C]
    ode_pb = @(z,T) p.Nt*q0./(p.m_pb*p.cp_pb(T));
    sol_pb = ode45(ode_pb,[0 L],p.T_pb_out);
    T_pb_L = @(z) deval(sol_pb,z);

    % Flusso superficiale uniforme usato nella correlazione di Shah
    q_flux0 = q0/p.P_heat_s;

    q_calc = @(z) arrayfun(@(zz) ...
        SG_qcalc_point(zz,L,p,h_s_L,T_pb_L,q_flux0),z);

    W_calc = p.Nt*integral(q_calc,0,L);
end


function q = SG_qcalc_point(z,L,p,h_s_L,T_pb_L,q_flux0)
    state = H2O_state(h_s_L(z),p.H2O);

    Tpb_local = T_pb_L(z);

    if state.region == "bifase" && ...
            state.x > 1e-6 && state.x < 1-1e-6
        h_conv = H2O_htc_Shah( ...
            state,p.G_s,p.D_eq_Shah,q_flux0,p.H2O);
    else
        h_conv = H2O_htc_monofase( ...
            state,p.G_s,p.Deq_s,p.a,L);
    end

    R_H2O_l = 1/(h_conv*p.P_heat_s);
    R_tot_l = p.R.rhpb_l + p.R.T91_l + p.R.He_l + R_H2O_l;

    DeltaT_local = Tpb_local-state.Temperatura;
    q = DeltaT_local/R_tot_l;
end
