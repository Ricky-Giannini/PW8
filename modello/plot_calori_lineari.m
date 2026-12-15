figure;
plot(z_vec, q1_lin_vec, 'r-',  'LineWidth', 1.8); hold on;
plot(z_vec, q2_lin_vec, 'm--', 'LineWidth', 1.8);
hold off;

grid on;
xlim([0, z_vec(end)]);
xlabel('Lunghezza assiale z [m]');
ylabel('Potenza termica lineare q'' [kW/m]');
title('Calore scambiato per unità di lunghezza (singolo tubo)');
legend('Piombo -> Riser (q''_1)', 'Riser -> Downcomer (q''_2)', 'Location', 'best');
