figure;
plot(W_array/1e6, L_array, 'b-', 'LineWidth', 1.8,'DisplayName', 'L_{SG} vs Potenza');
grid on;
ylim padded;
xlabel('Potenza termica singolo SG [MW]');
ylabel('Lunghezza Steam Generator L [m]');
title('Lunghezza dello Steam Generator in funzione della potenza (6% - 100%)');
legend('Location', 'best');