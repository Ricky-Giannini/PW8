% Area di passaggio lato piombo e perimetro di scambio
Om = sqrt(3)/4*steam_generator.p^2 - ...
     (pi/2)*steam_generator.outermost_tube.outer_radius_m^2;
Om_tot = Om*steam_generator.Nt*2;
Pi = pi*steam_generator.outermost_tube.outer_radius_m;
Deq = 4*Om/Pi;

% Velocita' e numeri adimensionali del piombo
coolant.Tmean = (coolant.outlet_temperature_C + ...
                 coolant.inlet_temperature_C)/2;

v_pb = core.coolant_mass_flow_kg_s/ ...
       (materiali.pb.rho(coolant.Tmean)*Om_tot*8);

coolant.Re = materiali.pb.rho(coolant.Tmean)*v_pb*Deq/ ...
             materiali.pb.mu(coolant.Tmean);

coolant.Pr = materiali.pb.mu(coolant.Tmean)* ...
             materiali.pb.cp(coolant.Tmean)/ ...
             materiali.pb.k(coolant.Tmean);

coolant.Pe = coolant.Re*coolant.Pr;

% Numero di Nusselt di Ushakov
coolant.Nu = 7.55*steam_generator.p_D - ...
             20*steam_generator.p_D^(-13) + ...
             0.041*steam_generator.p_D^(-2)* ...
             coolant.Pe^(0.56 + 0.19*steam_generator.p_D);

coolant.h = coolant.Nu*materiali.pb.k(coolant.Tmean)/Deq;
R.rhpb_l = 1/(coolant.h*2*Pi);


%% RESISTENZE CONDUTTIVE

% Pareti in T91
R.T91_l = ...
    log(steam_generator.outermost_tube.outer_radius_m/ ...
        steam_generator.outermost_tube.inner_radius_m)/(2*pi*materiali.T91.k) + ...
    log(steam_generator.outer_tube.outer_radius_m/ ...
        steam_generator.outer_tube.inner_radius_m)/(2*pi*materiali.T91.k);

% Intercapedine modellata come elio
R.He_l = ...
    log(steam_generator.outermost_tube.inner_radius_m/ ...
        steam_generator.outer_tube.outer_radius_m)/(2*pi*materiali.He.k);


%% BILANCIO ENERGETICO

% Portata di piombo nel singolo generatore di vapore
m_pb = steam_generator.coolant_mass_flow_kg_s;

% Temperature del piombo nel generatore di vapore
T_pb_in  = coolant.outlet_temperature_C;
T_pb_out = coolant.inlet_temperature_C;

% Variazione di entalpia del piombo [J/kg]
delta_h_pb = integral(@(T) materiali.pb.cp(T),T_pb_out,T_pb_in);

% Potenza ceduta dal piombo [W]
W_pb = m_pb*delta_h_pb;

% Entalpie del secondario [kJ/kg]
h_s_in  = H2O.sub.h(1);
h_s_out = H2O.sur.h(end);

% Portata secondaria [kg/s]
m_s = W_pb/((h_s_out-h_s_in)*1e3);

% Calore specifico medio del piombo [J/(kg K)]
cp_pb_mean = delta_h_pb/(T_pb_in-T_pb_out);

fprintf('\n--- BILANCIO ENERGETICO ---\n');
fprintf('Portata Pb = %.3f kg/s\n',m_pb);
fprintf('Potenza Pb = %.3f MW\n',W_pb/1e6);
fprintf('Entalpia H2O ingresso = %.3f kJ/kg\n',h_s_in);
fprintf('Entalpia H2O uscita = %.3f kJ/kg\n',h_s_out);
fprintf('Portata H2O = %.3f kg/s\n',m_s);
fprintf('Cp medio Pb = %.3f J/(kg K)\n',cp_pb_mean);


%% GEOMETRIA E PORTATA DEL SECONDARIO

% Diametri dell'intercapedine anulare
D_i_s = steam_generator.inner_tube.external_diameter_m;
D_o_s = 2*steam_generator.outer_tube.inner_radius_m;

% Area di passaggio e perimetri
A_o = pi/4*(D_o_s^2-D_i_s^2);
P_wet_s = pi*(D_o_s+D_i_s);
P_heat_s = pi*D_o_s;

% Diametro idraulico e rapporto tra i diametri
Deq_s = 4*A_o/P_wet_s;
a = D_i_s/D_o_s;

% Portata e velocita' di massa per singolo tubo
m_s_tube = m_s/steam_generator.Nt;
G_s = m_s_tube/A_o;

% Diametro equivalente usato nella correlazione di Shah
D_eq_Shah = 4*A_o/P_heat_s;


%% CICLO ITERATIVO SULLA LUNGHEZZA

L = 1;          % Lunghezza iniziale [m]
dL = 0.1;       % Incremento di ricerca [m]
L_max = 30;     % Lunghezza massima di ricerca [m]

% Parametri passati alle funzioni locali
p.Nt = steam_generator.Nt;
p.W_pb = W_pb;
p.m_pb = m_pb;
p.T_pb_out = T_pb_out;
p.m_s = m_s;
p.h_s_in = h_s_in;
p.H2O = H2O;
p.cp_pb = materiali.pb.cp;
p.R = R;
p.G_s = G_s;
p.Deq_s = Deq_s;
p.a = a;
p.D_eq_Shah = D_eq_Shah;
p.P_heat_s = P_heat_s;

% Prima valutazione della potenza scambiata
W_calc = SG_power_at_L(L,p);

fprintf('\n--- CICLO LUNGHEZZA ---\n');
fprintf('L = %.2f m | Wcalc = %.3f MW | errore = %.2f %%\n', ...
    L,W_calc/1e6,abs(W_calc-W_pb)/W_pb*100);

if W_calc >= W_pb
    warning(['La potenza richiesta e'' gia'' raggiunta con L=1 m. ' ...
             'Occorre cercare una lunghezza inferiore.']);
else
    while W_calc < W_pb && L < L_max
        L_previous = L;
        L = L+dL;
        W_calc = SG_power_at_L(L,p);

        error_W = abs(W_calc-W_pb)/W_pb;
        fprintf('L = %.2f m | Wcalc = %.3f MW | errore = %.2f %%\n', ...
            L,W_calc/1e6,error_W*100);
    end

    if W_calc >= W_pb
        % Raffinamento della lunghezza con fzero
        L_solution = fzero(@(L) SG_power_at_L(L,p)-W_pb, ...
                           [L_previous L]);
        W_solution = SG_power_at_L(L_solution,p);

        fprintf('\n--- SOLUZIONE ---\n');
        fprintf('L = %.4f m\n',L_solution);
        fprintf('Wcalc = %.4f MW\n',W_solution/1e6);
        fprintf('Wtarget = %.4f MW\n',W_pb/1e6);
        fprintf('Errore = %.4f %%\n', ...
            abs(W_solution-W_pb)/W_pb*100);
    else
        warning('Potenza richiesta non raggiunta entro L_max.');
    end
end


%% PROFILI DI TEMPERATURA LUNGO z

if exist('L_solution','var')

    % Discretizzazione della lunghezza
    z_plot = linspace(0,L_solution,300);

    % Flusso termico uniforme per tubo
    q0 = p.W_pb/(p.Nt*L_solution);

    % Profilo di entalpia dell'acqua [kJ/kg]
    h_s_L = @(z) p.h_s_in + ...
        p.Nt*q0.*z/(p.m_s*1e3);

    % Profilo di temperatura del piombo [°C]
    ode_pb = @(z,T) p.Nt*q0./ ...
        (p.m_pb*p.cp_pb(T));

    sol_pb = ode45(ode_pb,[0 L_solution],p.T_pb_out);
    T_pb_z = deval(sol_pb,z_plot);

    % Profilo di temperatura dell'acqua/vapore [°C]
    T_H2O_z = zeros(size(z_plot));

    for i = 1:length(z_plot)
        state = H2O_state(h_s_L(z_plot(i)),p.H2O);
        T_H2O_z(i) = state.Temperatura;
    end

    % Grafico
    figure;
    plot(z_plot,T_pb_z,'r-','LineWidth',2);
    hold on;
    plot(z_plot,T_H2O_z,'b-','LineWidth',2);

    grid on;
    xlabel('Coordinata assiale z [m]');
    ylabel('Temperatura [°C]');
    title('Profili di temperatura nel generatore di vapore');
    legend('Piombo','Acqua / vapore','Location','best');

    xlim([0 L_solution]);
    hold off;

end

%% FUNZIONI LOCALI

function state = H2O_state(h,H2O)
    % Restituisce le proprieta' locali dell'acqua/vapore.
    % I nomi delle proprieta' in state seguono quelli della tabella:
    % Temperatura, Densit, viscosit, Cp e JouleTh.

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
    % Correlazione monofase per l'intercapedine anulare.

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

    % Proprieta' del liquido e del vapore saturi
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

    % Potenza calcolata integrando il flusso locale
    q_calc = @(z) arrayfun(@(zz) ...
        SG_qcalc_point(zz,L,p,h_s_L,T_pb_L,q_flux0),z);

    W_calc = p.Nt*integral(q_calc,0,L);
end



function q = SG_qcalc_point(z,L,p,h_s_L,T_pb_L,q_flux0)
    % Stato locale del secondario
    state = H2O_state(h_s_L(z),p.H2O);

    % Temperatura locale del piombo
    Tpb_local = T_pb_L(z);

    % Coefficiente convettivo lato acqua/vapore
    if state.region == "bifase" && ...
            state.x > 1e-6 && state.x < 1-1e-6
        h_conv = H2O_htc_Shah( ...
            state,p.G_s,p.D_eq_Shah,q_flux0,p.H2O);
    else
        h_conv = H2O_htc_monofase( ...
            state,p.G_s,p.Deq_s,p.a,L);
    end

    % Resistenze termiche per unita' di lunghezza
    R_H2O_l = 1/(h_conv*p.P_heat_s);
    R_tot_l = p.R.rhpb_l + p.R.T91_l + p.R.He_l + R_H2O_l;

    % Calore scambiato per unita' di lunghezza [W/m per tubo]
    DeltaT_local = Tpb_local-state.Temperatura;
    q = DeltaT_local/R_tot_l;
end
