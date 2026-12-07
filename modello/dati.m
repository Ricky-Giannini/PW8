%%parametro pressione 
P=180;

%% CORE DATA
core.thermal_power_MW = 300;
core.coolant_mass_flow_kg_s = 25984;
core.number_of_FAs = 171;
core.pins_per_FA = 127;

coolant.inlet_temperature_C = 400;
coolant.outlet_temperature_C = 480;


%% PIN DATA
% Materials
pin.cladding_material = "15-15-Ti";
pin.fuel_material = "MOX";

%% Geometry
pin.cladding_outer_radius_m = 5.25e-3;
pin.cladding_inner_radius_m = 4.65e-3;
pin.pellet_outer_radius_m = 4.50e-3;
pin.pellet_inner_radius_m = 1e-3;
pin.height_m = 0.6;



%% STEAM GENERATOR DATA
steam_generator.power_MW = core.thermal_power_MW/8;
steam_generator.feedwater_inlet_temperature_C = 335;
steam_generator.feedwater_outlet_temperature_C = 450;
steam_generator.pressure_bar = 180;
steam_generator.Nt = 510;
steam_generator.coolant_mass_flow_kg_s = core.coolant_mass_flow_kg_s /8;


%% SLAVE TUBE DATA
steam_generator.slave_tube.external_diameter_m = 9.52e-3;
steam_generator.slave_tube.wall_thickness_m = 1.07e-3;

steam_generator.slave_tube.outer_radius_m = ...
    steam_generator.slave_tube.external_diameter_m / 2;

steam_generator.slave_tube.inner_radius_m = ...
    (steam_generator.slave_tube.external_diameter_m - ...
    2*steam_generator.slave_tube.wall_thickness_m) / 2;


%% INNER TUBE DATA
steam_generator.inner_tube.external_diameter_m = 19.05e-3;
steam_generator.inner_tube.wall_thickness_m = 1.88e-3;
steam_generator.inner_tube.outer_radius_m = ...
    steam_generator.inner_tube.external_diameter_m / 2;
steam_generator.inner_tube.inner_radius_m = ...
    (steam_generator.inner_tube.external_diameter_m - ...
    2*steam_generator.inner_tube.wall_thickness_m) / 2;

%% OUTER TUBE DATA
steam_generator.outer_tube.external_diameter_m = 25.40e-3;
steam_generator.outer_tube.wall_thickness_m = 1.88e-3;
steam_generator.outer_tube.outer_radius_m = ...
    steam_generator.outer_tube.external_diameter_m / 2;
steam_generator.outer_tube.inner_radius_m = ...
    (steam_generator.outer_tube.external_diameter_m - ...
    2*steam_generator.outer_tube.wall_thickness_m) / 2;

%% OUTERMOST TUBE DATA
steam_generator.outermost_tube.external_diameter_m = 31.73e-3;
steam_generator.outermost_tube.wall_thickness_m = 2.11e-3;
steam_generator.outermost_tube.outer_radius_m = ...
    steam_generator.outermost_tube.external_diameter_m / 2;
steam_generator.outermost_tube.inner_radius_m = ...
    (steam_generator.outermost_tube.external_diameter_m - ...
    2*steam_generator.outermost_tube.wall_thickness_m) / 2;

%% p/D
steam_generator.p_D = 1.4182;
steam_generator.p = steam_generator.p_D * steam_generator.outermost_tube.external_diameter_m;


%% materiali

materiali.pb.rho = @(T) 11441 - 1.2795*(T+d2k);          % kg/m^3
materiali.pb.mu  = @(T) 4.55e-4*exp(1069./(T+d2k));      % Pa*s
materiali.pb.k   = @(T) 9.2 + 0.011*(T+d2k);             % W/m/K
materiali.pb.cp  = @(T) 176.2 - 4.923e-2*(T+d2k) ...
                      + 1.544e-5*(T+d2k).^2 ...
                      - 1.524e6*(T+d2k).^(-2);           % J/kg/K

materiali.T91.k = 26.5;  %[W/(m K)]

materiali.He.k = 0.28*35; %[W/(m K)]



%%tabella acqua
tabella= "modello/tabelle_H20/tabella_"+ string(P) + ".xlsx";
Tabella_H20= readtable (tabella, VariableNamingRule='preserve');

%% INTERPOLAZIONE PROPRIETA' ACQUA A 180 bar


i_sat = find(abs(diff(Tabella_H20.Temperatura)) < 1e-8, 1);


%% REGIONE SOTTO RAFFREDDATA

H2O.sub.T   = Tabella_H20.Temperatura(1:i_sat);
H2O.sub.h   = Tabella_H20.entalpia(1:i_sat);
H2O.sub.rho = Tabella_H20.Densit(1:i_sat);
H2O.sub.mu  = Tabella_H20.viscosit(1:i_sat);
H2O.sub.cp  = Tabella_H20.Cp(1:i_sat);
H2O.sub.JouleTh = Tabella_H20.JouleTh(1:i_sat);

%% REGIONE BIFASE

H2O.bifase.Tsat = Tabella_H20.Temperatura(i_sat);

H2O.bifase.hf  = Tabella_H20.entalpia(i_sat);     % Liquido saturo
H2O.bifase.hg  = Tabella_H20.entalpia(i_sat+1);   % Vapore saturo
H2O.bifase.hfg = H2O.bifase.hg - H2O.bifase.hf;

H2O.bifase.rhof = Tabella_H20.Densit(i_sat);;
H2O.bifase.rhog = Tabella_H20.Densit(i_sat+1);

H2O.bifase.cpf = Tabella_H20.Cp(i_sat);
H2O.bifase.cpg = Tabella_H20.Cp(i_sat+1);

H2O.bifase.muf = Tabella_H20.viscosit(i_sat);
H2O.bifase.mug = Tabella_H20.viscosit(i_sat+1);

H2O.bifase.JouleThf = Tabella_H20.JouleTh(i_sat);
H2O.bifase.JouleThg = Tabella_H20.JouleTh(i_sat+1);

%% REGIONE SURRISCALDATA
H2O.sur.T  = Tabella_H20.Temperatura(i_sat+1:end);
H2O.sur.h   = Tabella_H20.entalpia(i_sat+1:end);
H2O.sur.rho = Tabella_H20.Densit(i_sat+1:end);
H2O.sur.mu  = Tabella_H20.viscosit(i_sat+1:end);
H2O.sur.cp  = Tabella_H20.Cp(i_sat+1:end);
H2O.sur.JouleTh = Tabella_H20.JouleTh(i_sat+1:end);

%% INTERPOLAZIONE 

% Liquido sottoraffreddato - pchip
H2O.sub.pp.h   = pchip(H2O.sub.T,H2O.sub.h);
H2O.sub.pp.rho = pchip(H2O.sub.T,H2O.sub.rho);
H2O.sub.pp.mu  = pchip(H2O.sub.T,H2O.sub.mu);
H2O.sub.pp.cp  = pchip(H2O.sub.T,H2O.sub.cp);
H2O.sub.pp.JouleTh = pchip(H2O.sub.T,H2O.sub.JouleTh);
H2O.sub.pp.T_from_h = pchip(H2O.sub.h,H2O.sub.T);

% bifase - lineare
%% PROPRIETA' IN FUNZIONE DEL TITOLO
% Titolo in funzione dell'entalpia
H2O.bifase.x_from_h = @(h)(h-H2O.bifase.hf)./H2O.bifase.hfg;

H2O.bifase.x = [0 1];

H2O.bifase.pp.h = pchip(H2O.bifase.x, [H2O.bifase.hf H2O.bifase.hg]);
H2O.bifase.pp.mu = pchip(H2O.bifase.x, [H2O.bifase.muf H2O.bifase.mug]);
H2O.bifase.pp.cp = pchip(H2O.bifase.x, [H2O.bifase.cpf H2O.bifase.cpg]);
H2O.bifase.pp.rho = pchip(H2O.bifase.x, [H2O.bifase.rhof H2O.bifase.rhog]);
H2O.bifase.pp.JouleTh = pchip(H2O.bifase.x, [H2O.bifase.JouleThf H2O.bifase.JouleThg]);

% Vapore surriscaldato - pchip
H2O.sur.pp.h   = pchip(H2O.sur.T,H2O.sur.h);
H2O.sur.pp.rho = pchip(H2O.sur.T,H2O.sur.rho);
H2O.sur.pp.mu  = pchip(H2O.sur.T,H2O.sur.mu);
H2O.sur.pp.cp  = pchip(H2O.sur.T,H2O.sur.cp);
H2O.sur.pp.JouleTh = pchip(H2O.sur.T,H2O.sur.JouleTh);
H2O.sur.pp.T_from_h = pchip(H2O.sur.h,H2O.sur.T);



