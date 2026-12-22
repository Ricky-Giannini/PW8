clear; clc; close all;

%% Dati di input [kPa] (Inox 0.015 mm, con albero Dh = 0.39 m)
labels = {'Core dist', 'Core conc', 'SG dist', 'SG conc', ...
          'Riser (8)', 'Riser (9)', 'Riser dist', 'Riser (10)'};

dP_dhr = [0.3442, 0.4225, 0.0570, 0.0824, 0.00998, 0.02019, 0.00907, 0.06106];
dP_nom = [32.321, 46.578, 5.351,  9.394,  1.4779,  2.9888,  0.9783,  9.0408];

%% Grafico
figure('Color', 'w', 'Position', [100 100 950 420]);

b = bar([dP_dhr; dP_nom]', 'grouped');
b(1).FaceColor = [0.20 0.39 0.56];
b(2).FaceColor = [0.58 0.24 0.22];

set(gca, 'YScale', 'log', ...
         'XTick', 1:numel(labels), ...
         'XTickLabel', labels, ...
         'XTickLabelRotation', 25, ...
         'Box', 'off', ...
         'TickDir', 'out', ...
         'FontSize', 10);

ylabel('\Delta P [kPa]');
title('ALFRED — Confronto perdite per componente (caso Inox con Albero)');
legend('DHR (\Delta T = 50 K)', 'Nominale (\Delta T = 80 K)', ...
       'Location', 'northwest', 'Box', 'off');
grid on;
ax = gca;
ax.XGrid = 'off';
ax.GridAlpha = 0.2;

%% Tabella
Tabella_comp = table(labels', dP_dhr', dP_nom', ...
    'VariableNames', {'Componente', 'dP_DHR [kPa]', 'dP_Nom [kPa]'});
disp(Tabella_comp);
