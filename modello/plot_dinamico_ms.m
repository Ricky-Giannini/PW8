i=length(T_pb_in_plot);
tempo=1:i;
figure;
plot(tempo, T_pb_in_plot,   'r-',  'LineWidth', 1.8); hold on;

grid on;
xlabel('Cicli [s]');
ylabel('Temperatura ingresso SG pb [°C]');
title('Andamento T_{pb,in} nello Steam Generator');
legend('Location', 'best');
y_min = min(T_pb_in_plot);
y_max = max(T_pb_in_plot);
margine = 0.15 * (y_max - y_min); 
ylim([y_min - margine, y_max + margine]);