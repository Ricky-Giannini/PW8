figure;
plot(z_vec, Q_cum_vec, 'k-', 'LineWidth', 1.8);

grid on;
xlim([0, z_vec(end)]);
xlabel('Lunghezza assiale z [m]');
ylabel('Potenza termica cumulata Q [MW]');
title('Potenza termica cumulata lungo lo scambiatore');
legend('Potenza totale scambiata Q(z)', 'Location', 'best');
