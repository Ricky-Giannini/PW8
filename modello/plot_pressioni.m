figure('Name', 'L_SG vs Pressione', 'Color', 'w', 'Position', [150 150 850 480]);

% Asse sinistro: Lunghezza fascio tubiero
yyaxis left
plot(P_vec, L_vec, 'b-o', 'LineWidth', 2, 'MarkerSize', 6, 'MarkerFaceColor', 'b');
ylabel('Lunghezza fascio tubiero L_{SG} [m]');

grid on;
xlabel('Pressione Secondario P_{sec} [bar]');
title('Effetto della Pressione del Secondario (150–210 bar) su L_{SG} e T_{sat}');
legend('L_{SG}', 'T_{sat}', 'Nominale (180 bar)', 'Location', 'best');
