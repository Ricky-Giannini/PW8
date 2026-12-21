

figure;
plot(z_vec, T_pb_vec,   'r-',  'LineWidth', 1.8); hold on;
plot(z_vec, T_H201_vec, 'b-',  'LineWidth', 1.8);
plot(z_vec, T_H202_vec, 'g--', 'LineWidth', 1.8);
hold off;

grid on;
xlim([0, z_vec(end)]);
xlabel('z [m]');
ylabel('Temperature [°C]');
title('Temperature profile along the bayonet heat exchanger');
legend('Lead (T_{pb})', 'Riser (T_{H2O,1})', 'Downcomer (T_{H2O,2})', 'Location', 'best');