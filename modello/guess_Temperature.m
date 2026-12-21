d2k=273.15;
dati;
%PARAMETRI
m_s=24.3391;
T_in_H20=335;

%parametri pre simulazione
T_pb_out=400;
T_pb_in=480;
T_out_H20=450;
Q_core=300*10^6;



% Area di passaggio lato piombo e perimetro di scambio
Om = sqrt(3)/4*steam_generator.p^2 -(pi/2)*steam_generator.outermost_tube.outer_radius_m^2;
Om_tot = Om*steam_generator.Nt*2;
Pi = pi*steam_generator.outermost_tube.outer_radius_m;
Deq = 4*Om/Pi;

% Portata di piombo nel singolo generatore di vapore
m_pb = steam_generator.coolant_mass_flow_kg_s;

%resistenze tra piombo e acqua ascendente per 0.5 cm di tubo
R_T91_1=log(steam_generator.outermost_tube.outer_radius_m/steam_generator.outermost_tube.inner_radius_m)/(2*pi*materiali.T91.k*0.005); 
R_T91_2=log(steam_generator.outer_tube.outer_radius_m/steam_generator.outer_tube.inner_radius_m)/(2*pi*materiali.T91.k*0.005);
R_He =log(steam_generator.outermost_tube.inner_radius_m/steam_generator.outer_tube.outer_radius_m)/(2*pi*materiali.He.k*0.005);
R_tot1=R_T91_1+R_T91_2+R_He;

%perimetro est pb
perimetro_1=0.005*2*pi*steam_generator.outermost_tube.outer_radius_m;
%perimetro est acqua ascendente
A_o = pi*(steam_generator.outer_tube.inner_radius_m^2-steam_generator.inner_tube.outer_radius_m^2);
perimetro_2=0.005*2*pi*steam_generator.outer_tube.inner_radius_m;
Deq_s =2*(steam_generator.outer_tube.inner_radius_m-steam_generator.inner_tube.outer_radius_m) ;
a = steam_generator.inner_tube.outer_radius_m/steam_generator.outer_tube.inner_radius_m;

%perimetro int acqua ascendente
perimetro_3=0.005*2*pi*steam_generator.inner_tube.outer_radius_m;


% Portata e velocita' di massa per singolo tubo
m_s_tube = m_s/steam_generator.Nt;
G_s = m_s_tube/A_o;

%h per cambi fase
h_f = H2O.sub.h(end);
h_g = H2O.sur.h(1);
T_pb_out_plot(1)=T_pb_out;
T_pb_in_plot(1)=T_pb_in;
T_H20_out_plot(1)=T_out_H20;

for test=1:40
    
    tentativi=0;
    err=100;
    tries=0;



    T_pb_Guess=T_pb_out_plot(end);
    
    while err>0.005  && tentativi<200
        T_H20_Guess=T_in_H20;
        
        ind1=find(Tabella_H20.Temperatura==T_H20_Guess);
        h=Tabella_H20.entalpia(ind1);
        T_pb_out_safe=T_pb_Guess;
        for L=0:0.005:5.63
            stop=0;
            state1=H2O_state(T_H20_Guess, H2O, h);
    
            h_conv0=calcpb(T_pb_Guess, m_pb, Om_tot, materiali, steam_generator);
    
    
            if h_f<h && h<h_g
                while toll>0.05 && tries<50
                    stop=1;
                    q_flux = Q_flux / perimetro_2;
                    h_conv1=H2O_htc_Shah(state1,G_s,Deq_s,q_flux,H2O);
                    Rtot1=R_T91_1+R_T91_2+R_He+1/(h_conv0*perimetro_1)+1/(h_conv1*perimetro_2);
                    Q_new=(T_pb_Guess-T_H20_Guess)/Rtot1;
                    toll=abs(Q_flux-Q_new);
                    Q_flux=0.5*Q_new+0.5*Q_flux;
                    tries=tries+1;
                end
            else
                    h_conv1=H2O_htc_monofase(state1,G_s,Deq_s,a);
                    Rtot1=R_T91_1+R_T91_2+R_He+1/(h_conv0*perimetro_1)+1/(h_conv1*perimetro_2);
                    Q_new=(T_pb_Guess-T_H20_Guess)/Rtot1;
    
            end
            if Q_new<0
                fprintf("errore Pb e acqua stessa temperatura")
                return
            end
            T_pb_Guess=(Q_new*steam_generator.Nt)/(m_pb*materiali.pb.cp(T_pb_Guess))+T_pb_Guess;
            if stop==0
                T_H20_Guess=(Q_new*steam_generator.Nt)/(m_s*state1.Cp*1000)+T_H20_Guess;
            end
            
            Q_flux=Q_new;
            h=(Q_new)/1000*steam_generator.Nt/m_s+h;
    
            tries=0;
            toll=100;
            stop=0;
            
    
        end
       T_pb_Guess;
       err=abs(T_pb_Guess-T_pb_in_plot(end));
       tentativi=tentativi+1;
       T_pb_Guess=T_pb_out_safe-(1/4)*(T_pb_Guess-T_pb_in_plot(end));
    
    end
    T_pb_out_plot(end+1)=T_pb_out_safe
    T_H20_out_plot(end+1)=T_H20_Guess
    
    
    
    %riscaldamento piombo a passaggio core
    
    % Dati noti (assicurati che le unità siano coerenti, es. Q in W, m_dot in kg/s, cp in J/(kg*K))
    delta_h_target = Q_core / (m_pb*8);
    
    % Funzione residuo: si annulla quando l'integrale eguaglia il delta_h richiesto
    residuo = @(T_out) integral(@(T) materiali.pb.cp(T), T_pb_out_plot(end), T_out) - delta_h_target;
    
    % Stima iniziale (es. partendo da T_pb_in o da una temperatura attesa)
    T_guess = T_pb_out_plot(end) + delta_h_target / materiali.pb.cp(T_pb_out_plot(end));
    
    % Risoluzione numerica
    T_pb_in_plot(end+1) = fzero(residuo, T_guess)
end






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



function h_conv=calcpb(T, m_pb, Om_tot, materiali, steam_generator)
    V_pb=m_pb/(Om_tot*materiali.pb.rho(T));
    Re=materiali.pb.rho(T)*V_pb*(3.8819*10^-2)/materiali.pb.mu(T);
    Pr=materiali.pb.mu(T)*materiali.pb.cp(T)/materiali.pb.k(T);
    Pe =Re*Pr;
    Nu=7.55*steam_generator.p_D-20*steam_generator.p_D^-13+0.041*steam_generator.p_D^-2*Pe^(0.56+0.19*steam_generator.p_D);
    h_conv=Nu*materiali.pb.k(T)/(3.8819*10^-2);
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
