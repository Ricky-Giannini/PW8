d2k=273.15;
dati;

%materiale isolante
k_iso=0.05;

% Area di passaggio lato piombo e perimetro di scambio
Om = sqrt(3)/4*steam_generator.p^2 - ...
     (pi/2)*steam_generator.outermost_tube.outer_radius_m^2;
Om_tot = Om*steam_generator.Nt*2;
Pi = pi*steam_generator.outermost_tube.outer_radius_m;
Deq = 4*Om/Pi;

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

% Portata acqua [kg/s]
m_s = W_pb/((h_s_out-h_s_in)*1e3);

%resistenze tra piombo e acqua ascendente per 0.5 cm di tubo
R_T91_1=log(steam_generator.outermost_tube.outer_radius_m/steam_generator.outermost_tube.inner_radius_m)/(2*pi*materiali.T91.k*0.005); 
R_T91_2=log(steam_generator.outer_tube.outer_radius_m/steam_generator.outer_tube.inner_radius_m)/(2*pi*materiali.T91.k*0.005);
R_He_l =log(steam_generator.outermost_tube.inner_radius_m/steam_generator.outer_tube.outer_radius_m)/(2*pi*materiali.He.k*0.005);
%R_tot1=R_T91_1+R_T91+R_He_;

%resistenze tra acqua ascendente e discendente
R_T91_3=log(steam_generator.slave_tube.outer_radius_m/steam_generator.slave_tube.inner_radius_m)/(2*pi*materiali.T91.k*0.005); 
R_T91_4=log(steam_generator.inner_tube.outer_radius_m/steam_generator.inner_tube.inner_radius_m)/(2*pi*materiali.T91.k*0.005);
R_iso =log(steam_generator.inner_tube.inner_radius_m/steam_generator.slave_tube.outer_radius_m)/(2*pi*k_iso*0.005);
%R_tot2=R_T91_3+R_T91_4+R_He_l;

%perimetri 5mm
%perimetro est pb
perimetro_1=0.005*2*pi*steam_generator.outermost_tube.outer_radius_m;
%perimetro est acqua ascendente
A_o = pi*(steam_generator.outer_tube.inner_radius_m^2-steam_generator.inner_tube.outer_radius_m^2);
perimetro_2=0.005*2*pi*steam_generator.outer_tube.inner_radius_m;
Deq_s = 4*A_o/perimetro_2;
a = steam_generator.outer_tube.inner_radius_m/steam_generator.inner_tube.outer_radius_m;
%perimetro int acqua ascendente
perimetro_3=0.005*2*pi*steam_generator.inner_tube.outer_radius_m;
%perimetro est acqua discendente
perimetro_4=0.005*2*pi*steam_generator.slave_tube.inner_radius_m;
A_4=pi*steam_generator.slave_tube.inner_radius_m^2;
Deq1=2*steam_generator.slave_tube.inner_radius_m;

% Portata e velocita' di massa per singolo tubo
m_s_tube = m_s/steam_generator.Nt;
G_s = m_s_tube/A_o;





q_test=50;
[h_conv Bo Co]=H2O_htc_Shah(state,G_s,D_eq,q_flux,H2O)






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

function [h_int] = h_interno(state,G_s,Deq_s,a,L)
    Cp_SI = state.Cp*1000;
    Re = G_s*Deq_s/state.viscosit;
    Pr = state.viscosit*Cp_SI/state.JouleTh;

    Nu=0.023*Re^0.8*Pr^0.4;
    h_int=Nu*state.JouleTh/Deq_s;


