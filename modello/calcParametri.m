% %% calcolo dei parametri utlili per il modello
% 
% 
% %% wetted perimeter and area
% Om = sqrt(3)/4*steam_generator.p^2 - (pi/2)*(steam_generator.outermost_tube.outer_radius_m^2);
% Om_tot = Om * steam_generator.Nt*2;  %%% !!! facciamo un check (vd paper analytic approach...)
% Pi =  pi*steam_generator.outermost_tube.outer_radius_m;
% Deq = 4*Om/Pi;
% 
% %% velocità piombo nel SG
% coolant.Tmean=(coolant.outlet_temperature_C+coolant.inlet_temperature_C)/2;
% v_pb = core.coolant_mass_flow_kg_s/((materiali.pb.rho(coolant.Tmean)*Om_tot)*8);
% 
% %resistenza convettiva piombo
% coolant.Re=(materiali.pb.rho(coolant.Tmean)*v_pb*Deq/materiali.pb.mu(coolant.Tmean));
% coolant.Pr = materiali.pb.mu(coolant.Tmean)*materiali.pb.cp(coolant.Tmean)/materiali.pb.k(coolant.Tmean);
% coolant.Pe = coolant.Re * coolant.Pr;
% 
% coolant.Nu = 7.55 * steam_generator.p_D - 20 * (steam_generator.p_D^(-13)) ...
%              + 0.041 * (steam_generator.p_D^(-2)) * (coolant.Pe^(0.56 + 0.19 * steam_generator.p_D));   %ushakov, cautelativa
% 
% coolant.h = coolant.Nu * materiali.pb.k(coolant.Tmean)/Deq;
% 
% R.rhpb_l= 1/(coolant.h * 2*Pi);
% 
% %% RESISTENZE CONDUTTIVE
% 
% % Pareti T91
% R.T91_l = ...
%     log(steam_generator.outermost_tube.outer_radius_m/steam_generator.outermost_tube.inner_radius_m)/(2*pi*materiali.T91.k) + ...
%     log(steam_generator.outer_tube.outer_radius_m/steam_generator.outer_tube.inner_radius_m)/(2*pi*materiali.T91.k);
% 
% % Intercapedine He
% R.He_l = log(steam_generator.outermost_tube.inner_radius_m/steam_generator.outer_tube.outer_radius_m)/(2*pi*materiali.He.k);
% 
% %% ciclo iterativo
% %% BILANCIO ENERGETICO
% 
% % Portata piombo per singolo SG [kg/s]
% m_pb = steam_generator.coolant_mass_flow_kg_s;
% 
% % Temperature piombo nel SG [°C]
% T_pb_in  = coolant.outlet_temperature_C;   % 480 °C
% T_pb_out = coolant.inlet_temperature_C;    % 400 °C
% 
% % Variazione entalpica piombo [J/kg]
% delta_h_pb = integral(@(T) materiali.pb.cp(T), ...
%                       T_pb_out,T_pb_in);
% 
% % Potenza ceduta dal piombo [W]
% W_pb = m_pb*delta_h_pb;
% 
% % Entalpie secondario [kJ/kg]
% h_s_in  = H2O.sub.h(1);
% h_s_out = H2O.sur.h(end);
% 
% % Portata secondaria [kg/s]
% m_s = W_pb/((h_s_out-h_s_in)*1e3);
% 
% % Calore specifico medio piombo [J/(kg K)]
% cp_pb_mean = delta_h_pb/(T_pb_in-T_pb_out);
% 
% % Visualizzazione risultati
% fprintf('\n--- BILANCIO ENERGETICO ---\n');
% 
% fprintf('Portata Pb = %.3f kg/s\n',m_pb);
% fprintf('Potenza Pb = %.3f MW\n',W_pb/1e6);
% fprintf('Entalpia H2O ingresso = %.3f kJ/kg\n',h_s_in);
% fprintf('Entalpia H2O uscita = %.3f kJ/kg\n',h_s_out);
% fprintf('Portata H2O = %.3f kg/s\n',m_s);
% fprintf('Cp medio Pb = %.3f J/(kg K)\n',cp_pb_mean);
% 
% %% PROFILI INIZIALI
% 
% %% PROFILI CONTINUI
% 
% L = 1;
% 
% % Flusso termico iniziale [W/m per tubo]
% q0 = @(L) W_pb/(steam_generator.Nt*L);
% 
% % Entalpia secondario [kJ/kg]
% h_s = @(z,L) h_s_in + ...
%     steam_generator.Nt*q0(L).*z/(m_s*1e3);
% 
% % Equazione differenziale piombo con cp variabile
% ode_pb = @(z,T) ...
%     steam_generator.Nt*q0(L)./(m_pb*materiali.pb.cp(T));
% 
% % Integrazione piombo
% sol_pb = ode45(ode_pb,[0 L],T_pb_out);
% 
% % Profilo continuo temperatura piombo
% T_pb = @(z) deval(sol_pb,z);
% 
% 
% %% GEOMETRIA E PORTATA SECONDARIO
% 
% % Diametri dell'intercapedine anulare [m]
% D_i_s = steam_generator.inner_tube.external_diameter_m;
% D_o_s = 2*steam_generator.outer_tube.inner_radius_m;
% 
% % Area di passaggio [m2]
% A_o = pi/4*(D_o_s^2-D_i_s^2);
% 
% % Perimetro bagnato [m]
% P_wet_s = pi*(D_o_s+D_i_s);
% 
% % Perimetro riscaldato: parete esterna [m]
% P_heat_s = pi*D_o_s;
% 
% % Diametro idraulico [m]
% Deq_s = 4*A_o/P_wet_s;
% 
% % Rapporto diametri
% a = D_i_s/D_o_s;
% 
% % Portata per singolo tubo [kg/s]
% m_s_tube = m_s/steam_generator.Nt;
% 
% % Velocita' di massa [kg/(m2 s)]
% G_s = m_s_tube/A_o;
% 
% D_eq_Shah = 4*A_o/P_heat_s;
% 
% % iterazione
% 
% %% CICLO ITERATIVO SULLA LUNGHEZZA
% 
% L = 1;               % Lunghezza iniziale [m]
% dL = 0.5;             % Incremento [m]
% L_max = 30;           % Limite massimo di ricerca [m]
% 
% tol_W = 0.01;         % Tolleranza relativa 1%
% 
% % Parametri da passare alle funzioni
% p.Nt = steam_generator.Nt;
% p.W_pb = W_pb;
% p.m_pb = m_pb;
% p.T_pb_out = T_pb_out;
% p.m_s = m_s;
% p.h_s_in = h_s_in;
% 
% p.H2O = H2O;
% p.cp_pb = materiali.pb.cp;
% 
% p.R = R;
% 
% p.G_s = G_s;
% p.Deq_s = Deq_s;
% p.a = a;
% p.D_eq_Shah = D_eq_Shah;
% p.P_heat_s = P_heat_s;
% 
% 
% %% RICERCA INCREMENTALE
% 
% W_calc = SG_power_at_L(L,p);
% 
% fprintf('\n--- CICLO LUNGHEZZA ---\n');
% 
% fprintf('L = %.2f m | Wcalc = %.3f MW | errore = %.2f %%\n',...
%     L,W_calc/1e6,abs(W_calc-W_pb)/W_pb*100);
% 
% if W_calc >= W_pb
% 
%     warning(['La potenza richiesta e'' gia'' raggiunta con L=1 m. ' ...
%              'Occorre cercare una lunghezza inferiore.']);
% 
% else
% 
%     while W_calc < W_pb && L < L_max
% 
%         L_previous = L;
% 
%         L = L+dL;
% 
%         W_calc = SG_power_at_L(L,p);
% 
%         error_W = abs(W_calc-W_pb)/W_pb;
% 
%         fprintf('L = %.2f m | Wcalc = %.3f MW | errore = %.2f %%\n',...
%             L,W_calc/1e6,error_W*100);
% 
%     end
% 
%     if W_calc >= W_pb
% 
%         % Raffinamento della lunghezza con fzero
%         L_solution = fzero(@(L) ...
%             SG_power_at_L(L,p)-W_pb,[L_previous L]);
% 
%         W_solution = SG_power_at_L(L_solution,p);
% 
%         fprintf('\n--- SOLUZIONE ---\n');
%         fprintf('L = %.4f m\n',L_solution);
%         fprintf('Wcalc = %.4f MW\n',W_solution/1e6);
%         fprintf('Wtarget = %.4f MW\n',W_pb/1e6);
%         fprintf('Errore = %.4f %%\n',...
%             abs(W_solution-W_pb)/W_pb*100);
% 
%     else
% 
%         warning('Potenza richiesta non raggiunta entro L_max.');
% 
%     end
% 
% end
% 
% 
% %% funzioni
% 
% function state = H2O_state(h,H2O)
% 
%     if h < H2O.bifase.hf
% 
%         % Liquido sottoraffreddato
%         state.region = "subcooled";
% 
%         state.T   = ppval(H2O.sub.pp.T_from_h,h);
%         state.rho = ppval(H2O.sub.pp.rho,state.T);
%         state.mu  = ppval(H2O.sub.pp.mu,state.T);
%         state.cp  = ppval(H2O.sub.pp.cp,state.T);
%         state.k   = ppval(H2O.sub.pp.JouleTh,state.T);
% 
%     elseif h <= H2O.bifase.hg
% 
%         % Regione bifase
%         state.region = "bifase";
% 
%         x = H2O.bifase.x_from_h(h);
% 
%         state.x = x;
%         state.T = H2O.bifase.Tsat;
% 
%         % Densita' omogenea senza slip
%         state.rho = 1/((1-x)/H2O.bifase.rhof + ...
%                        x/H2O.bifase.rhog);
% 
%         state.mu = ppval(H2O.bifase.pp.mu,x);
%         state.cp = ppval(H2O.bifase.pp.cp,x);
%         state.k  = ppval(H2O.bifase.pp.JouleTh,x);
% 
%     else
% 
%         % Vapore surriscaldato
%         state.region = "superheated";
% 
%         state.T   = ppval(H2O.sur.pp.T_from_h,h);
%         state.rho = ppval(H2O.sur.pp.rho,state.T);
%         state.mu  = ppval(H2O.sur.pp.mu,state.T);
%         state.cp  = ppval(H2O.sur.pp.cp,state.T);
%         state.k   = ppval(H2O.sur.pp.JouleTh,state.T);
% 
%     end
% 
% end
% 
% 
% %% HTC SECONDARIO - GNIELINSKI ANULARE
% 
% function [h_conv,Re,Pr,Nu] = H2O_htc_monofase(state,G_s,Deq_s,a,L)
% 
%     % Cp in J/(kg K)
%     cp_SI = state.cp*1000;
% 
%     % Reynolds
%     Re = G_s*Deq_s/state.mu;
% 
%     % Prandtl
%     Pr = state.mu*cp_SI/state.k;
% 
%     % Reynolds modificato per geometria anulare
%     Re_star = Re*((1+a^2)*log(a)+(1-a^2))/ ...
%                   ((1-a)^2*log(a));
% 
%     % Fattore di attrito
%     f_ann = (1.8*log10(Re_star)-1.5)^(-2);
% 
%     % Termine ausiliario
%     phi = 1.07 + 900/Re - 0.63/(1+10*Pr);
% 
%     % Correzione geometrica: parete esterna riscaldata
%     F_ann = 0.75*a^(-0.17);
% 
%     % Correzione proprieta' alla parete
% 
%     K = 1;
% 
%     % Nusselt
%     Nu = ((f_ann/8)*Re*Pr)/ (phi+12.7*sqrt(f_ann/8)*(Pr^(2/3)-1)) * ...
%          (1+(Deq_s/L)^(2/3))*F_ann*K;
% 
%     % Coefficiente convettivo [W/(m2 K)]
%     h_conv = Nu*state.k/Deq_s;
% 
% end
% 
% function [h_tp,Bo,Co] = H2O_htc_Shah(state,G_s,D_eq,q_flux,H2O)
% 
%     % Titolo locale
%     x = state.x;
% 
%     % Proprieta' liquido saturo
%     rho_l = H2O.bifase.rhof;
%     rho_v = H2O.bifase.rhog;
% 
%     mu_l = H2O.bifase.muf;
%     cp_l = H2O.bifase.cpf*1000;
%     k_l  = H2O.bifase.JouleThf;
% 
%     h_fg = H2O.bifase.hfg*1000;
% 
%     % Controllo del titolo
%     if x <= 0 || x >= 1
%         error('Shah: titolo deve essere compreso tra 0 e 1.');
%     end
% 
%     % Numero di Prandtl liquido
%     Pr_l = mu_l*cp_l/k_l;
% 
%     % Reynolds della fase liquida
%     Re_l = G_s*(1-x)*D_eq/mu_l;
% 
%     % HTC liquido di riferimento
%     h_l = 0.023*Re_l^0.8*Pr_l^0.4*k_l/D_eq;
% 
%     % Numero di ebollizione
%     Bo = q_flux/(G_s*h_fg);
% 
%     % Parametro di Shah
%     Co = ((1-x)/x)^0.8*sqrt(rho_v/rho_l);
% 
%     N = Co;
% 
%     % Contributo convettivo
%     psi_cb = 1.8/N^0.8;
% 
%     % Correlazione Shah
%     if N > 1
% 
%         if Bo > 0.3e-4
%             psi_nb = 230*sqrt(Bo);
%         else
%             psi_nb = 1 + 46*sqrt(Bo);
%         end
% 
%         psi = max(psi_nb,psi_cb);
% 
%     elseif N > 0.1
% 
%         if Bo >= 11e-4
%             F = 14.7;
%         else
%             F = 15.43;
%         end
% 
%         psi_bs = F*sqrt(Bo)*exp(2.74*N^(-0.1));
% 
%         psi = max(psi_bs,psi_cb);
% 
%     else
% 
%         if Bo >= 11e-4
%             F = 14.7;
%         else
%             F = 15.43;
%         end
% 
%         psi_bs = F*sqrt(Bo)*exp(2.47*N^(-0.15));
% 
%         psi = max(psi_bs,psi_cb);
% 
%     end
% 
%     % Coefficiente bifase [W/(m2 K)]
%     h_tp = psi*h_l;
% 
% end
% 
% 
% function W_calc = SG_power_at_L(L,p)
% 
%     %% FLUSSO TERMICO INIZIALE
% 
%     q0 = p.W_pb/(p.Nt*L);       % [W/m per tubo]
% 
%     % Entalpia secondario [kJ/kg]
%     h_s_L = @(z) p.h_s_in + ...
%         p.Nt*q0.*z/(p.m_s*1e3);
% 
% 
%     %% TEMPERATURA LOCALE PIOMBO
% 
%     ode_pb = @(z,T) ...
%         p.Nt*q0./(p.m_pb*p.cp_pb(T));
% 
%     sol_pb = ode45(ode_pb,[0 L],p.T_pb_out);
% 
%     T_pb_L = @(z) deval(sol_pb,z);
% 
% 
%     %% FLUSSO TERMICO SUPERFICIALE INIZIALE
% 
%     q_flux0 = q0/p.P_heat_s;    % [W/m2]
% 
% 
%     %% FUNZIONE DEL FLUSSO TERMICO LOCALE
% 
%     q_calc = @(z) arrayfun(@(zz) ...
%         SG_qcalc_point(zz,L,p,h_s_L,T_pb_L,q_flux0),z);
% 
% 
%     %% POTENZA TOTALE SCAMBIATA
% 
%     W_calc = p.Nt*integral(q_calc,0,L);
% 
% end
% 
% 
% function q = SG_qcalc_point(z,L,p,h_s_L,T_pb_L,q_flux0)
% 
%     %% STATO LOCALE SECONDARIO
% 
%     h_local = h_s_L(z);
% 
%     state = H2O_state(h_local,p.H2O);
% 
% 
%     %% TEMPERATURA LOCALE PIOMBO
% 
%     Tpb_local = T_pb_L(z);
% 
% 
%     %% COEFFICIENTE CONVETTIVO SECONDARIO
% 
%     if state.region == "bifase" && ...
%             state.x > 1e-6 && state.x < 1-1e-6
% 
%         % Ebollizione bifase - Shah
%         h_conv = H2O_htc_Shah( ...
%             state,p.G_s,p.D_eq_Shah,q_flux0,p.H2O);
% 
%     else
% 
%         % Liquido sottoraffreddato o vapore
%         h_conv = H2O_htc_monofase( ...
%             state,p.G_s,p.Deq_s,p.a,L);
% 
%     end
% 
% 
%     %% RESISTENZE TERMICHE
% 
%     R_H2O_l = 1/(h_conv*p.P_heat_s);
% 
%     R_tot_l = p.R.rhpb_l + ...
%               p.R.T91_l + ...
%               p.R.He_l + ...
%               R_H2O_l;
% 
% 
%     %% CALORE SCAMBIATO PER UNITA' DI LUNGHEZZA
% 
%     DeltaT_local = Tpb_local-state.T;
% 
%     q = DeltaT_local/R_tot_l;
% 
% end

%% MODELLO TERMICO DEL GENERATORE DI VAPORE
% Questo script utilizza le variabili gia' definite nel file dati:
% core, coolant, steam_generator, materiali, H2O e Tabella_H20.
% Non ricarica la tabella dell'acqua e non ricostruisce le interpolazioni.


%% PARAMETRI GEOMETRICI E CONVETTIVI DEL PIOMBO

