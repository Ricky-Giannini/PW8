figure;
semilogy(z_vec, h_conv0_vec, 'r-',  'LineWidth', 1.8); hold on; 
semilogy(z_vec, h_conv1_vec, 'b-',  'LineWidth', 1.8);          
semilogy(z_vec, h_conv2_vec, 'g--', 'LineWidth', 1.8);          
hold off; 

grid on;                                                       
xlim([0, z_vec(end)]);                                          
xlabel('Lunghezza assiale z [m]');                              
ylabel('Coefficiente convettivo h [W/(m^2 K)]');                 
title('Andamento dei coefficienti di scambio termico convettivo'); 
legend('Piombo (h_{Pb})', 'Acqua/Vapore Riser (h_1)', 'Acqua Downcomer (h_2)', 'Location', 'best'); 
