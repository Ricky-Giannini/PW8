clear
clc
d2k = 273.15;
dati 


frazioni_pot = linspace(0.06,1.00,20);  % frazioni della potenza nominale per SG
% In alternativa, a passi di 10 MW per SG, ridefinisci W_list piu' sotto:
%   W_list = (10:10:50)*1e6;

dz    = 0.005;     % passo assiale [m]
L_max = 30;        % lunghezza massima ammessa [m]
k_iso = 0.05;      % conducibilita' isolante tra slave tube e inner tube [W/mK]

T_H20_in1 = 450;   % uscita vapore [C]
T_H20_in2 = 335;   % ingresso feedwater [C]


%% DATI FISSI (indipendenti dalla potenza)

sg = steam_generator;

% --- Lato piombo ---
Om = sqrt(3)/4*sg.p^2 - (pi/2)*sg.outermost_tube.outer_radius_m^2;
P_pb = pi*sg.outermost_tube.outer_radius_m;
P = struct();
P.Om_tot  = Om*sg.Nt*2;
P.Deq_pb  = 4*Om/P_pb;
P.p_D     = sg.p_D;
P.Nt      = sg.Nt;
P.m_pb    = sg.coolant_mass_flow_kg_s;
P.rho_pb  = materiali.pb.rho;
P.mu_pb   = materiali.pb.mu;
P.k_pb    = materiali.pb.k;
P.cp_pb   = materiali.pb.cp;

P.T_pb_in    = coolant.outlet_temperature_C;
T_pb_out_nom = coolant.inlet_temperature_C;

% Potenza nominale per SG [W]
W_nom = P.m_pb*integral(@(T) P.cp_pb(T),T_pb_out_nom,P.T_pb_in);
W_nom = 37.5*10^6;
% --- Entalpie del secondario [kJ/kg] ---
ind1 = find(Tabella_H20.Temperatura==T_H20_in1);
ind2 = find(Tabella_H20.Temperatura==T_H20_in2);
P.h1_0 = Tabella_H20.entalpia(ind1);   % uscita vapore
P.h2_0 = Tabella_H20.entalpia(ind2);   % ingresso feedwater
P.h_f  = H2O.sub.h(end);               % liquido saturo
P.h_g  = H2O.sur.h(1);                 % vapore saturo
P.T_H20_in1 = T_H20_in1;
P.T_H20_in2 = T_H20_in2;
P.H2O  = H2O;

% --- Resistenze conduttive per tratto dz [K/W] ---
% tra piombo e acqua ascendente
P.R_T91_1 = log(sg.outermost_tube.outer_radius_m/sg.outermost_tube.inner_radius_m) ...
            /(2*pi*materiali.T91.k*dz);
P.R_T91_2 = log(sg.outer_tube.outer_radius_m/sg.outer_tube.inner_radius_m) ...
            /(2*pi*materiali.T91.k*dz);
P.R_He    = log(sg.outermost_tube.inner_radius_m/sg.outer_tube.outer_radius_m) ...
            /(2*pi*materiali.He.k*dz);
% tra acqua ascendente e discendente
P.R_T91_3 = log(sg.slave_tube.outer_radius_m/sg.slave_tube.inner_radius_m) ...
            /(2*pi*materiali.T91.k*dz);
P.R_T91_4 = log(sg.inner_tube.outer_radius_m/sg.inner_tube.inner_radius_m) ...
            /(2*pi*materiali.T91.k*dz);
P.R_iso   = log(sg.inner_tube.inner_radius_m/sg.slave_tube.outer_radius_m) ...
            /(2*pi*k_iso*dz);

% --- Superfici di scambio per tratto dz [m2] ---
P.perimetro_1 = dz*2*pi*sg.outermost_tube.outer_radius_m;  % esterno lato piombo
P.perimetro_2 = dz*2*pi*sg.outer_tube.inner_radius_m;      % esterno riser
P.perimetro_3 = dz*2*pi*sg.inner_tube.outer_radius_m;      % interno riser
P.perimetro_4 = dz*2*pi*sg.slave_tube.inner_radius_m;      % downcomer

% --- Geometria secondario ---
P.A_o   = pi*(sg.outer_tube.inner_radius_m^2 - sg.inner_tube.outer_radius_m^2);
P.Deq_s = 2*(sg.outer_tube.inner_radius_m - sg.inner_tube.outer_radius_m);
P.a     = sg.inner_tube.outer_radius_m/sg.outer_tube.inner_radius_m;
P.A_4   = pi*sg.slave_tube.inner_radius_m^2;
P.Deq1  = 2*sg.slave_tube.inner_radius_m;

P.dz    = dz;
P.L_max = L_max;


%% LISTA DELLE POTENZE

W_list = frazioni_pot*W_nom;      % [W] per singolo SG
N = numel(W_list);


%% CICLO SULLA POTENZA

L_vec     = nan(N,1);     % lunghezza SG [m]
Tout_vec  = nan(N,1);     % T_pb_out calcolata dalla marcia [C]
dTchi_vec = nan(N,1);     % T_pb_out marcia - T_pb_out dal bilancio globale [K]
DTmin_vec = nan(N,1);     % minimo scarto piombo - riser (pinch) [K]
Q2_vec    = nan(N,1);     % potenza riser -> downcomer [MW]
Re1_vec   = nan(N,1);     % Re minimo nel riser (monofase) [-]
Re2_vec   = nan(N,1);     % Re minimo nel downcomer [-]
nQ2neg    = nan(N,1);     % passi con Q2 < 0
stato     = strings(N,1);
prof      = cell(N,1);    % profili lungo z

fprintf('\n--- ANALISI PARAMETRICA (modello a passo, dz = %.1f mm) ---\n',dz*1e3);
fprintf('Potenza nominale per SG = %.3f MW\n\n',W_nom/1e6);

for k = 1:N

    W_k = W_list(k);
    out = SG_march(W_k,P);

    % T_pb_out di riferimento dal bilancio globale m_pb*int(cp)
    f_T = @(T) integral(@(x) P.cp_pb(x),T,P.T_pb_in) - W_k/P.m_pb;
    T_ref = fzero(f_T,[350 P.T_pb_in]);

    L_vec(k)     = out.L;
    Tout_vec(k)  = out.T_pb_out;
    dTchi_vec(k) = out.T_pb_out - T_ref;
    DTmin_vec(k) = out.DT_min;
    Q2_vec(k)    = out.Q2_tot/1e6;
    Re1_vec(k)   = out.Re1_min;
    Re2_vec(k)   = out.Re2_min;
    nQ2neg(k)    = out.n_Q2neg;
    stato(k)     = out.status;
    prof{k}      = out.prof;

    fprintf(['%5.1f%% | W = %6.2f MW | L = %7.3f m | T_pb_out = %6.2f C | ' ...
             'pinch = %5.1f K | Q2 = %5.2f MW | %s\n'], ...
            frazioni_pot(k)*100,W_k/1e6,out.L,out.T_pb_out, ...
            out.DT_min,out.Q2_tot/1e6,out.status);
end


%% TABELLA RIASSUNTIVA

Risultati = table(frazioni_pot(:)*100,W_list(:)/1e6,L_vec,Tout_vec,dTchi_vec, ...
                  DTmin_vec,Q2_vec,Re1_vec,Re2_vec,nQ2neg,stato, ...
    'VariableNames',{'Frazione_pct','W_SG_MW','L_m','T_pb_out_C', ...
                     'dT_chiusura_K','Pinch_K','Q2_MW','Re_riser_min', ...
                     'Re_down_min','passi_Q2neg','Stato'});

fprintf('\n--- TABELLA RIASSUNTIVA ---\n');
disp(Risultati);

if any(Re1_vec < 2300 | Re2_vec < 2300)
    warning(['Re < 2300 in alcuni punti: Gnielinski e Dittus-Boelter valgono per ' ...
             'moto turbolento, i punti a bassa potenza sono poco affidabili.']);
end


%% GRAFICO 1: LUNGHEZZA IN FUNZIONE DELLA POTENZA

ok = ~isnan(L_vec);

figure;
plot(W_list(ok)/1e6,L_vec(ok),'b-o','LineWidth',2,'MarkerFaceColor','b','MarkerSize',3);
hold on;

[~,i_nom] = min(abs(W_list - W_nom));
if abs(W_list(i_nom)-W_nom) < 1 && ~isnan(L_vec(i_nom))
    plot(W_nom/1e6,L_vec(i_nom),'rs','MarkerSize',3, ...
         'MarkerFaceColor','r','LineWidth',1.5);
    legend('Analisi parametrica','Potenza nominale','Location','northwest');
else
    legend('Analisi parametrica','Location','northwest');
end

grid on;
xlabel('Potenza termica per SG [MW]');
ylabel('Lunghezza del generatore di vapore [m]');
title('Lunghezza del SG in funzione della potenza (modello a passo)');
hold off;


%% GRAFICO 2: PROFILI DI TEMPERATURA ALLA POTENZA NOMINALE (o alla piu' alta)

k_plot = N;
if ~isnan(L_vec(k_plot)) || ~isempty(prof{k_plot})
    pr = prof{k_plot};

    figure;
    plot(pr.z,pr.T_pb,'r-','LineWidth',2); hold on;
    plot(pr.z,pr.T_H201,'b-','LineWidth',2);
    plot(pr.z,pr.T_H202,'c-','LineWidth',2);
    grid on;
    xlabel('Coordinata assiale z [m]  (z = 0: ingresso piombo / uscita vapore)');
    ylabel('Temperatura [°C]');
    title(sprintf('Profili di temperatura a %.1f%% della potenza (L = %.3f m)', ...
          frazioni_pot(k_plot)*100,L_vec(k_plot)));
    legend('Piombo','Riser (acqua/vapore)','Downcomer','Location','best');
    hold off;
end


%% FUNZIONI LOCALI

function out = SG_march(W_target,P)
    % Marcia lungo z con passo dz fino a cedere W_target (potenza per SG).

    dz   = P.dz;
    nmax = ceil(P.L_max/dz) + 2;

    % Portata del secondario dalla potenza
    m_s = W_target/((P.h1_0 - P.h2_0)*1e3);
    G_s = m_s/P.Nt/P.A_o;     % velocita' di massa riser per tubo
    G_i = m_s/P.Nt/P.A_4;     % velocita' di massa downcomer per tubo

    % Stato iniziale (z = 0)
    L = 0;  Q = 0;  Q2_tot = 0;
    T_pb   = P.T_pb_in;
    T_H201 = P.T_H20_in1;   h1 = P.h1_0;    % riser
    T_H202 = P.T_H20_in2;   h2 = P.h2_0;    % downcomer
    Q_flux = 100;                           % primo tentativo per Shah [W per tratto]

    status  = "ok";
    DT_min  = inf;
    Re1_min = inf;
    Re2_min = inf;
    n_Q2neg = 0;

    % Profili
    z_vec  = nan(nmax,1);  T_pb_vec = nan(nmax,1);
    T1_vec = nan(nmax,1);  T2_vec   = nan(nmax,1);
    n = 1;
    z_vec(n) = 0;  T_pb_vec(n) = T_pb;  T1_vec(n) = T_H201;  T2_vec(n) = T_H202;

    while Q < W_target*(1-1e-9)

        if L >= P.L_max || n >= nmax
            status = "L_max raggiunta";
            break
        end

        state1 = H2O_state(T_H201,P.H2O,h1);
        state2 = H2O_state(T_H202,P.H2O,h2);

        % Ebollizione nel downcomer: non gestita dal modello
        if state2.region == "bifase"
            status = "ebollizione nel downcomer";
            break
        end

        h_conv0 = calcpb(T_pb,P);

        in_bifase = (P.h_f < h1) && (h1 < P.h_g);

        if in_bifase
            % In bifase la temperatura e' quella di saturazione
            T_H201 = state1.Temperatura;

            toll = 100;  tries = 0;
            while toll > 0.05 && tries < 50
                q_flux  = Q_flux/P.perimetro_2;
                h_conv1 = H2O_htc_Shah(state1,G_s,P.Deq_s,q_flux,P.H2O);
                Rtot1   = P.R_T91_1+P.R_T91_2+P.R_He ...
                          + 1/(h_conv0*P.perimetro_1) + 1/(h_conv1*P.perimetro_2);
                Q_new   = (T_pb - T_H201)/Rtot1;
                toll    = abs(Q_flux - Q_new);
                Q_flux  = 0.5*Q_new + 0.5*Q_flux;
                tries   = tries + 1;
            end
        else
            [h_conv1,Re1] = H2O_htc_monofase(state1,G_s,P.Deq_s,P.a);
            Re1_min = min(Re1_min,Re1);
        end

        [h_conv2,Re2] = h_interno(state2,G_i,P.Deq1);
        Re2_min = min(Re2_min,Re2);

        if ~isreal([h_conv0 h_conv1 h_conv2]) || any(~isfinite([h_conv0 h_conv1 h_conv2]))
            status = "correlazione non valida (h complesso o non finito)";
            break
        end

        % Calore piombo -> riser per tratto e per tubo [W]
        Rtot1 = P.R_T91_1+P.R_T91_2+P.R_He ...
                + 1/(h_conv0*P.perimetro_1) + 1/(h_conv1*P.perimetro_2);
        DT_min = min(DT_min,T_pb - T_H201);
        Q1 = (T_pb - T_H201)/Rtot1;

        if Q1 <= 0
            status = "Q1 <= 0 (inversione DT piombo-acqua)";
            break
        end
        Q_flux = Q1;

        % Calore riser -> downcomer per tratto e per tubo [W]
        Rtot2 = P.R_T91_3+P.R_T91_4+P.R_iso ...
                + 1/(h_conv1*P.perimetro_3) + 1/(h_conv2*P.perimetro_4);
        Q2 = (T_H201 - T_H202)/Rtot2;
        if Q2 < 0
            n_Q2neg = n_Q2neg + 1;
        end

        % Ultimo passo frazionato, in modo che Q = W_target esattamente
        frac = 1;
        if Q + Q1*P.Nt >= W_target
            frac = (W_target - Q)/(Q1*P.Nt);
        end
        Q1f = Q1*frac;
        Q2f = Q2*frac;

        Q      = Q + Q1f*P.Nt;
        Q2_tot = Q2_tot + Q2f*P.Nt;

        % Aggiornamento di temperature ed entalpie
        T_pb = T_pb - Q1f*P.Nt/(P.m_pb*P.cp_pb(T_pb));
        if ~in_bifase
            T_H201 = T_H201 + (-Q1f + Q2f)*P.Nt/(m_s*state1.Cp*1000);
        end
        T_H202 = T_H202 + Q2f*P.Nt/(m_s*state2.Cp*1000);
        h1 = h1 - (Q1f - Q2f)/1000*P.Nt/m_s;
        h2 = h2 + Q2f/1000*P.Nt/m_s;

        L = L + frac*dz;

        n = n + 1;
        z_vec(n) = L;  T_pb_vec(n) = T_pb;  T1_vec(n) = T_H201;  T2_vec(n) = T_H202;

        if frac < 1
            break
        end
    end

    idx = 1:n;
    out.prof.z     = z_vec(idx);
    out.prof.T_pb  = T_pb_vec(idx);
    out.prof.T_H201 = T1_vec(idx);
    out.prof.T_H202 = T2_vec(idx);

    out.status   = status;
    if status == "ok"
        out.L = L;
    else
        out.L = NaN;
    end
    out.L_parz   = L;
    out.T_pb_out = T_pb;
    out.DT_min   = DT_min;
    out.Q2_tot   = Q2_tot;
    out.Re1_min  = Re1_min;
    out.Re2_min  = Re2_min;
    out.n_Q2neg  = n_Q2neg;
end


function h_conv = calcpb(T,P)
    % Convezione lato piombo (Ushakov) con proprieta' alla temperatura locale.
    rho = P.rho_pb(T);
    mu  = P.mu_pb(T);
    k   = P.k_pb(T);
    cp  = P.cp_pb(T);

    V_pb = P.m_pb/(P.Om_tot*rho);
    Re = rho*V_pb*P.Deq_pb/mu;
    Pr = mu*cp/k;
    Pe = Re*Pr;

    pD = P.p_D;
    Nu = 7.55*pD - 20*pD^(-13) + 0.041*pD^(-2)*Pe^(0.56 + 0.19*pD);
    h_conv = Nu*k/P.Deq_pb;
end


function state = H2O_state(T,H2O,h)
    % Restituisce le proprieta' locali dell'acqua/vapore.

    has_h = (nargin >= 3) && ~isempty(h);
    Tsat  = H2O.bifase.Tsat;

    if has_h
        h_f = H2O.sub.h(end);   % entalpia liquido saturo
        h_g = H2O.sur.h(1);     % entalpia vapore saturo
    end

    if has_h && (h >= h_f) && (h <= h_g)
        % Regione bifase
        state.region      = "bifase";
        state.x           = (h - h_f)/(h_g - h_f);
        state.Temperatura = Tsat;

        % Densita' omogenea senza slip
        state.Densit   = 1/((1-state.x)/H2O.bifase.rhof + state.x/H2O.bifase.rhog);
        state.viscosit = ppval(H2O.bifase.pp.mu,state.x);
        state.Cp       = ppval(H2O.bifase.pp.cp,state.x);
        state.k        = ppval(H2O.bifase.pp.k,state.x);

    elseif (~has_h && T < Tsat) || (has_h && h < h_f)
        % Liquido sottoraffreddato
        state.region      = "subcooled";
        state.Temperatura = T;
        state.Densit      = ppval(H2O.sub.pp.rho,T);
        state.viscosit    = ppval(H2O.sub.pp.mu,T);
        state.Cp          = ppval(H2O.sub.pp.cp,T);
        state.k           = ppval(H2O.sub.pp.k,T);

    else
        % Vapore surriscaldato
        state.region      = "superheated";
        state.Temperatura = T;
        state.Densit      = ppval(H2O.sur.pp.rho,T);
        state.viscosit    = ppval(H2O.sur.pp.mu,T);
        state.Cp          = ppval(H2O.sur.pp.cp,T);
        state.k           = ppval(H2O.sur.pp.k,T);
    end
end


function [h_conv,Re] = H2O_htc_monofase(state,G_s,Deq_s,a)
    % Correlazione monofase per l'intercapedine anulare (Gnielinski).
    % Nessun termine di ingresso (1+(Deq/L)^(2/3)): L non e' nota nella marcia.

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


function h_tp = H2O_htc_Shah(state,G_s,D_eq,q_flux,H2O)
    % Correlazione di Shah per ebollizione satura.

    x = state.x;

    % Proprieta' del liquido e del vapore saturi
    rho_l = H2O.bifase.rhof;
    rho_v = H2O.bifase.rhog;
    mu_l  = H2O.bifase.muf;
    Cp_l  = H2O.bifase.cpf*1000;
    k_l   = H2O.bifase.kf;          % conducibilita' del LIQUIDO saturo
    h_fg  = H2O.bifase.hfg*1000;

    if x <= 0 || x >= 1
        error('Shah: il titolo deve essere compreso tra 0 e 1.');
    end

    Pr_l = mu_l*Cp_l/k_l;
    Re_l = G_s*(1-x)*D_eq/mu_l;
    h_l  = 0.023*Re_l^0.8*Pr_l^0.4*k_l/D_eq;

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


function [h_int,Re] = h_interno(state,G_i,Deq_i)
    % Dittus-Boelter per il downcomer (tubo circolare).
    Re = G_i*Deq_i/state.viscosit;
    Pr = state.viscosit*state.Cp*1000/state.k;

    Nu = 0.023*Re^0.8*Pr^0.4;
    h_int = Nu*state.k/Deq_i;
end
