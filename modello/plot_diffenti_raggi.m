clear
d2k=273.15;
L_plot=NaN;

for n=[0.6:0.05:2.5]
    dati_3;
    calcoloL_3flussi
    L_plot(end+1)=L;
    

end
L_plot=L_plot(2:length(L_plot));
r=[0.6:0.05:2.5].*25.40;
figure;
plot(r, L_plot,   'r-',  'LineWidth', 1.8);