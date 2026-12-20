dati;
i=[400:1:600];
L_plot=NaN;
X=NaN;
for i=[400:1:600]
steam_generator.Nt = i;
calcoloL_3flussi;
L_plot(end+1)=L;
X(end+1)=i;
end

figure;
plot(X, L_plot,  'r-',  'LineWidth', 1.8); hold on;
xlabel('numero di tubi');
ylabel('lunghezza');
title('Andamento delle lunghezze a diversi Nt');
