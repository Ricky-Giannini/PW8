%% calcolo dei parametri utlili per il modello


%% wetted perimeter and area
Om = sqrt(3)/4*steam_generator.p^2 - (pi/2)*(steam_generator.outermost_tube.outer_radius_m^2);
Om_tot = Om * steam_generator.Nt*2;  %%% !!! facciamo un check (vd paper analytic approach...)
Pi =  pi*steam_generator.outermost_tube.outer_radius_m;
Deq = 4*Om/Pi;

%% velocità piombo nel SG
coolant.Tmean=(coolant.outlet_temperature_C+coolant.inlet_temperature_C)/2;
v_pb = core.coolant_mass_flow_kg_s/((materiali.pb.rho(coolant.Tmean)*Om_tot)*8);

%resistenza convettiva piombo
coolant.Re=(materiali.pb.rho(coolant.Tmean)*v_pb*Deq/materiali.pb.mu(coolant.Tmean));
coolant.Pr = materiali.pb.mu(coolant.Tmean)*materiali.pb.cp(coolant.Tmean)/materiali.pb.k(coolant.Tmean);
coolant.Pe = coolant.Re * coolant.Pr;

coolant.Nu = 7.55 * steam_generator.p_D - 20 * (steam_generator.p_D^(-13)) ...
             + 0.041 * (steam_generator.p_D^(-2)) * (coolant.Pe^(0.56 + 0.19 * steam_generator.p_D));   %ushakov, cautelativa

coolant.h = coolant.Nu * materiali.pb.k(coolant.Tmean)/Deq;

R.rhpb_l= 1/(coolant.h * 2*Pi);

%% RESISTENZE CONDUTTIVE

% Pareti T91
R.T91_l = ...
    log(steam_generator.outermost_tube.outer_radius_m/steam_generator.outermost_tube.inner_radius_m)/(2*pi*materiali.T91.k) + ...
    log(steam_generator.outer_tube.outer_radius_m/steam_generator.outer_tube.inner_radius_m)/(2*pi*materiali.T91.k);

% Intercapedine He
R.He_l = log(steam_generator.outermost_tube.inner_radius_m/steam_generator.outer_tube.outer_radius_m)/(2*pi*materiali.He.k);
