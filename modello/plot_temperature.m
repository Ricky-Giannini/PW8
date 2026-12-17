

figure;
plot(z_vec, T_pb_vec,   'r-',  'LineWidth', 1.8); hold on;
plot(z_vec, T_H201_vec, 'b-',  'LineWidth', 1.8);
plot(z_vec, T_H202_vec, 'g--', 'LineWidth', 1.8);
hold off;

grid on;
xlim([0, z_vec(end)]);
xlabel('Lunghezza assiale z [m]');
ylabel('Temperatura [°C]');
title('Andamento delle temperature lungo lo scambiatore a baionetta');
legend('Piombo (T_{pb})', 'Acqua/Vapore Riser (T_{H2O,1})', 'Acqua Downcomer (T_{H2O,2})', 'Location', 'best');