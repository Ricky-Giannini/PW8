d2k=273.15;
dati;

%materiale isolante
k_iso=0.05;

% Area di passaggio lato piombo e perimetro di scambio
Om = sqrt(3)/4*steam_generator.p^2 -(pi/2)*steam_generator.outermost_tube.outer_radius_m^2;
Om_tot = Om*steam_generator.Nt*2;
Pi = pi*steam_generator.outermost_tube.outer_radius_m;
Deq = 4*Om/Pi;

% Portata di piombo nel singolo generatore di vapore
m_pb = steam_generator.coolant_mass_flow_kg_s;

% Temperatura del piombo nel generatore di vapore
T_pb_in  = coolant.outlet_temperature_C;
T_pb_out = coolant.inlet_temperature_C;

% Variazione di entalpia del piombo [J/kg]
delta_h_pb = integral(@(T) materiali.pb.cp(T),T_pb_out,T_pb_in);

% Potenza ceduta dal piombo [W]
W_pb = m_pb*delta_h_pb;

% Entalpie del secondario [kJ/kg]
T_H20_in1=450;
T_H20_in2=335;
%ind1=find(Tabella_H20.Temperatura==T_H20_in1);
%ind2=find(Tabella_H20.Temperatura==T_H20_in2);
%h1=Tabella_H20.entalpia(ind1);
%h2=Tabella_H20.entalpia(ind2);
h1 = ppval(H2O.sur.pp.h, T_H20_in1);
h2 = ppval(H2O.sub.pp.h, T_H20_in2);

% Portata acqua [kg/s]
m_s = W_pb/((h1-h2)*1e3);
%resistenze tra piombo e acqua ascendente per 0.5 cm di tubo
R_T91_1=log(steam_generator.outermost_tube.outer_radius_m/steam_generator.outermost_tube.inner_radius_m)/(2*pi*materiali.T91.k*0.005); 
R_T91_2=log(steam_generator.outer_tube.outer_radius_m/steam_generator.outer_tube.inner_radius_m)/(2*pi*materiali.T91.k*0.005);
R_He =log(steam_generator.outermost_tube.inner_radius_m/steam_generator.outer_tube.outer_radius_m)/(2*pi*materiali.He.k*0.005);
%R_tot1=R_T91_1+R_T91_2+R_He;

%resistenze tra acqua ascendente e discendente
R_T91_3=log(steam_generator.slave_tube.outer_radius_m/steam_generator.slave_tube.inner_radius_m)/(2*pi*materiali.T91.k*0.005); 
R_T91_4=log(steam_generator.inner_tube.outer_radius_m/steam_generator.inner_tube.inner_radius_m)/(2*pi*materiali.T91.k*0.005);
R_iso =log(steam_generator.inner_tube.inner_radius_m/steam_generator.slave_tube.outer_radius_m)/(2*pi*k_iso*0.005);
%R_tot2=R_T91_3+R_T91_4+R_iso;

%perimetri 5mm
%perimetro est pb
perimetro_1=0.005*2*pi*steam_generator.outermost_tube.outer_radius_m;
%perimetro est acqua ascendente
A_o = pi*(steam_generator.outer_tube.inner_radius_m^2-steam_generator.inner_tube.outer_radius_m^2);
perimetro_2=0.005*2*pi*steam_generator.outer_tube.inner_radius_m;
Deq_s =2*(steam_generator.outer_tube.inner_radius_m-steam_generator.inner_tube.outer_radius_m) ;
a = steam_generator.inner_tube.outer_radius_m/steam_generator.outer_tube.inner_radius_m;
%perimetro int acqua ascendente
perimetro_3=0.005*2*pi*steam_generator.inner_tube.outer_radius_m;
%perimetro est acqua discendente
perimetro_4=0.005*2*pi*steam_generator.slave_tube.inner_radius_m;
A_4=pi*steam_generator.slave_tube.inner_radius_m^2;
Deq1=2*steam_generator.slave_tube.inner_radius_m;

% Portata e velocita' di massa per singolo tubo
m_s_tube = m_s/steam_generator.Nt;
G_s = m_s_tube/A_o;
G_i = m_s_tube/A_4;

h_f = H2O.sub.h(end);
h_g = H2O.sur.h(1);

L=0;
Q=0;
T_pb_in;

T_pb=T_pb_in;
T_H201=T_H20_in1;
T_H202=T_H20_in2;
tries=0;
Q_flux=100;
stop=0;

%per stampa
z_vec      = L;       % [m] parte da 0
T_pb_vec   = T_pb;    % [°C] temperatura piombo
T_H201_vec = T_H201;  % [°C] temperatura anulo (riser)
T_H202_vec = T_H202;  % [°C] temperatura downcomer
h_conv0_vec = NaN;    % [W/(m^2*K)] Coefficiente convettivo lato PIOMBO 
h_conv1_vec = NaN;    % [W/(m^2*K)] Coefficiente convettivo lato ACQUA/VAPORE NEL RISER 
h_conv2_vec = NaN;    % [W/(m^2*K)] Coefficiente convettivo lato ACQUA NEL DOWNCOMER 
q1_lin_vec  = NaN;    % [kW/m] Calore lineare scambiato dal PIOMBO al RISER per ogni metro di singolo tubo 
q2_lin_vec  = NaN;    % [kW/m] Calore lineare scambiato dal RISER al DOWNCOMER per metro di tubo 
Q_cum_vec   = 0;      % [MW] Potenza termica totale cumulata scambiata dallo scambiatore fino alla quota z

while Q<=37.5*10^6

state1=H2O_state(T_H201,H2O,h1);
state2=H2O_state(T_H202,H2O,h2);
toll=100;



h_conv0=calcpb(T_pb, m_pb, Om_tot, Deq, materiali, steam_generator); %ho aggiunto Deq

if h_f<h1 && h1<h_g
    while toll>0.05 && tries<50
    stop=1;
    q_flux = Q_flux / perimetro_2;
    h_conv1=H2O_htc_Shah(state1,G_s,Deq_s,q_flux,H2O);
    Rtot1=R_T91_1+R_T91_2+R_He+1/(h_conv0*perimetro_1)+1/(h_conv1*perimetro_2);
    Q_new=(T_pb-T_H201)/Rtot1;
    toll=abs(Q_flux-Q_new);
    Q_flux=0.5*Q_new+0.5*Q_flux;
    tries=tries+1;
    end
else
    h_conv1=H2O_htc_monofase(state1,G_s,Deq_s,a);
end

if h_f<h2 && h2<h_g
fprintf("sta merda sta bollendo")
return
else
    h_conv2=h_interno(state2,G_i,Deq1);
end

Rtot1=R_T91_1+R_T91_2+R_He+1/(h_conv0*perimetro_1)+1/(h_conv1*perimetro_2);
Q1=(T_pb-T_H201)/Rtot1;
if Q1<=0
    %fprintf("errore calore 1 negativo")
    %return
    fprintf('\n--- ERRORE Q1 NEGATIVO ---\n');
    fprintf('Quota L = %.3f m | Potenza Q = %.2f MW\n', L, Q/1e6);
    fprintf('T_pb = %.2f °C | T_H201 (riser) = %.2f °C | T_H202 (downcomer) = %.2f °C\n', T_pb, T_H201, T_H202);
    return

end
Q_flux=Q1;
Q=Q+Q1*steam_generator.Nt;
Rtot2=R_T91_3+R_T91_4+R_iso+1/(h_conv1*perimetro_3)+1/(h_conv2*perimetro_4);
Q2=(T_H201-T_H202)/Rtot2;
if Q2<0
    fprintf("errore calore 2 negativo")
    %return
end

%T_pb=(-Q1*steam_generator.Nt)/(m_pb*materiali.pb.cp(T_pb))+T_pb;
%if stop==0
%5T_H201=(-Q1*steam_generator.Nt+Q2*steam_generator.Nt)/(m_s*state1.Cp*1000)+T_H201;
%end
%T_H202=(Q2*steam_generator.Nt/(m_s*state2.Cp*1000))+T_H202;
%h1=-(Q1-Q2)/1000*steam_generator.Nt/m_s+h1;
%h2=(Q2)/1000*steam_generator.Nt/m_s+h2;

T_pb = (-Q1*steam_generator.Nt)/(m_pb*materiali.pb.cp(T_pb)) + T_pb;
h1   = -(Q1 - Q2)/1000 * steam_generator.Nt / m_s + h1;
h2   =  (Q2)/1000 * steam_generator.Nt / m_s + h2;

if h1 > H2O.sur.h(1)
    T_H201 = ppval(H2O.sur.pp.T_from_h, h1);
elseif h1 >= H2O.sub.h(end)
    T_H201 = H2O.bifase.Tsat;
else
    T_H201 = ppval(H2O.sub.pp.T_from_h, h1);
end

T_H202 = ppval(H2O.sub.pp.T_from_h, h2);

tries=0;
L=L+0.005;
toll=100;
stop=0;

%per stampa

    z_vec(end+1)      = L;
    T_pb_vec(end+1)   = T_pb;
    T_H201_vec(end+1) = T_H201;
    T_H202_vec(end+1) = T_H202;
    h_conv0_vec(end+1) = h_conv0;  
    h_conv1_vec(end+1) = h_conv1;
    h_conv2_vec(end+1) = h_conv2;
    q1_lin_vec(end+1)  = (Q1 / 0.005) / 1e3; % [kW/m] converto unità di misura per migliore lettura dei grafici
    q2_lin_vec(end+1)  = (Q2 / 0.005) / 1e3; % [kW/m]
    Q_cum_vec(end+1)   = Q / 1e6;            % [MW]
end
fprintf('L = %.3f m | T_pb_out_calc = %.2f °C | h1_end = %.1f kJ/kg | h2_end = %.1f kJ/kg\n', L, T_pb, h1, h2);

function state = H2O_state(T, H2O, h)
    % Restituisce le proprieta' locali dell'acqua/vapore.
    % I nomi delle proprieta' in state seguono quelli della tabella:
    % Temperatura, Densit, viscosit, Cp e k.

    has_h = (nargin >= 3) && ~isempty(h);
    Tsat  = H2O.bifase.Tsat;

    if has_h
        h_f = H2O.sub.h(end);   % entalpia liquido saturo
        h_g = H2O.sur.h(1);     % entalpia vapore saturo
    end

    if has_h && (h >= h_f) && (h <= h_g)
        % Regione bifase
        state.region      = "bifase";
        state.x           = (h - h_f) / (h_g - h_f);
        state.Temperatura = Tsat;

        % Densita' omogenea senza slip
        state.Densit      = 1 / ((1 - state.x) / H2O.bifase.rhof + state.x / H2O.bifase.rhog);
        state.viscosit    = ppval(H2O.bifase.pp.mu, state.x);
        state.Cp          = ppval(H2O.bifase.pp.cp, state.x);
        state.k     = ppval(H2O.bifase.pp.k, state.x);

    elseif (~has_h && T < Tsat) || (has_h && h < h_f)
        % Liquido sottoraffreddato
        state.region      = "subcooled";
        state.Temperatura = T;
        state.Densit      = ppval(H2O.sub.pp.rho, T);
        state.viscosit    = ppval(H2O.sub.pp.mu, T);
        state.Cp          = ppval(H2O.sub.pp.cp, T);
        state.k     = ppval(H2O.sub.pp.k, T);

    else
        % Vapore surriscaldato
        state.region      = "superheated";
        state.Temperatura = T;
        state.Densit      = ppval(H2O.sur.pp.rho, T);
        state.viscosit    = ppval(H2O.sur.pp.mu, T);
        state.Cp          = ppval(H2O.sur.pp.cp, T);
        state.k     = ppval(H2O.sur.pp.k, T);
    end
end

function [h_conv] = H2O_htc_monofase(state,G_s,Deq_s,a)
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


function [h_tp] = H2O_htc_Shah(state,G_s,D_eq,q_flux,H2O)
    % Correlazione di Shah per ebollizione satura.

    x = state.x;

    % Proprieta' del liquido e del vapore saturi
    rho_l = H2O.bifase.rhof;
    rho_v = H2O.bifase.rhog;
    mu_l = H2O.bifase.muf;
    Cp_l = H2O.bifase.cpf*1000;
    kg_l = H2O.bifase.kg;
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

function [h_int] = h_interno(state,G_i,Deq_i)
    Re = G_i*Deq_i/state.viscosit;
    Pr = state.viscosit*state.Cp*1000 /state.k;

    Nu=0.023*Re^0.8*Pr^0.4;
    h_int=Nu*state.k/Deq_i;
end

function h_conv=calcpb(T, m_pb, Om_tot, Deq,  materiali, steam_generator)  %ho aggiunto Deq
    V_pb=m_pb/(Om_tot*materiali.pb.rho(T));
    Re=materiali.pb.rho(T)*V_pb*Deq/materiali.pb.mu(T); %sostituito con Deq
    Pr=materiali.pb.mu(T)*materiali.pb.cp(T)/materiali.pb.k(T);
    Pe =Re*Pr;
    Nu=7.55*steam_generator.p_D-20*steam_generator.p_D^-13+0.041*steam_generator.p_D^-2*Pe^(0.56+0.19*steam_generator.p_D);
    h_conv=Nu*materiali.pb.k(T)/Deq; %sostituito con Deq
end


