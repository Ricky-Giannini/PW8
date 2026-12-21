figure('Name', 'L_SG vs Pressione', 'Color', 'w', 'Position', [150 150 850 480]);

% Asse sinistro: Lunghezza fascio tubiero
 
plot(P_vec, L_vec,"Color", "#8B4513", 'LineWidth', 1.5);
ylabel('Tube bundle length L_{SG} [m]');

grid on;
xlabel('Secondary pressure P_{sec} [bar]');
%title('Effetto della Pressione del Secondario (150–210 bar) su L_{SG} e T_{sat}');
%legend('L_{SG}', 'T_{sat}', 'Nominal (180 bar)', 'Location', 'best');
