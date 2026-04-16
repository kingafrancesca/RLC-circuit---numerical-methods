% A - macierz współczynników układu; B - macierz wymuszeń
% t_przedział - przedział czasowy symulacji
% h - krok czasowy
% e_t - funkcja wymuszenia

% Metoda prosta Eulera
function y = euler(A, B, e_t, y0, t_przedzial, h)
    t = t_przedzial(1):h:t_przedzial(2); 
    y = zeros(length(y0)+1, length(t)); % definicja tablicy wartości układu w czasach t
    y(1:end-1, 1) = y0;
    y(end,1) = e_t(t(1));
    for i = 1:(length(t) - 1)
        e = y(end,i);
        y(1:end-1, i+1) = y(1:end-1, i) + h*(A*y(1:end-1,i) + B*e);
        y(end,i+1) = e_t(t(i+1));
    end
end
%Metoda ulepszona Eulera
function y = improved_euler(A,B, e_t, y0, t_przedzial, h)
    t = t_przedzial(1):h:t_przedzial(2); 
    y = zeros(length(y0)+1, length(t)); % definicja tablicy wartości układu w czasach t
    y(1:end-1, 1) = y0;
    y(end,1)= e_t(t(1));
    for i = 1:(length(t) - 1)
        e = y(end,i);
        f1 = A*y(1:end-1, i) + B*e;
        e2 = e_t(t(i) + h/2);
        f2 = A*(y(1:end-1, i) + h/2*f1) + B*e2;
        y(1:end-1, i+1) = y(1:end-1, i) + h*f2;
        y(end,i+1)= e_t(t(i+1));
    end
end

% Parametry obwodu
R1 = 0.1;
R2 = 10;
C = 0.5;
L1 = 3;
L2 = 5;
M = 0.8;
D1 = L1/M - M/L2;
D2 = M/L1 - L2/M;   

A = [-R1/(M*D1), R2/(L2*D1), -1/(M*D1);
     -R1/(L1*D2), R2/(M*D2), -1/(L1*D2);
      1/C, 0, 0];
B = [1/(M*D1);
     1/(L1*D2);
     0];

y0 = [0,0,0]; % Stan początkowy obwodu w stanie wyłączonym
t_przedzial = [0,30];
h = 0.005;

% Funkcje wymuszeń
e_sin1 = @(t) 240*sin(t);
e_sin2 = @(t) 210*sin(2*pi*5*t);
e_sin3 = @(t) 120*sin(2*pi*50*t);
function e = e_T(t) 
    T = 3;
    if mod(t,3) < T/2 
         e = 120; 
    elseif mod(t,3) >= T/2
         e = 0;
    end
end
E = @(t) e_T(t);

% Symulator stanu nieustalonego dla poszczególnych wymuszeń
function simulation(A, B, e_t, y0, t_przedzial, h, tytul)
    t = t_przedzial(1):h:t_przedzial(2);
    Y_euler = euler(A,B,e_t, y0, t_przedzial, h);
    Y_impr_euler = improved_euler(A,B, e_t, y0, t_przedzial, h);
    
    figure;

    subplot(2,1,1);
    hold on;
    grid on;
    grid minor;
    set(gca, "FontSize", 7)
    plot(t, Y_euler(1,:), 'b',t, Y_euler(2,:), 'r'); 
    title(tytul+" - metoda Eulera", FontSize=11, FontWeight="bold");
    xlabel('t [s]', 'FontSize', 8, 'FontWeight','bold');
    ylabel('i_1, i_2 [A]', 'FontSize',8,'FontWeight','bold');
    yline(0);
    legend(["i_1(t)", "i_2(t)"], Location="bestoutside");
    hold off;

    subplot(2,1,2);
    hold on;
    grid on;
    grid minor;
    set(gca, "FontSize", 7);
    plot(t, Y_impr_euler(1,:), 'b',t, Y_impr_euler(2,:), 'r');
    title(tytul+" - metoda ulepszona Eulera", FontSize=11, FontWeight="bold");
    xlabel('t [s]', 'FontSize', 8, 'FontWeight','bold');
    ylabel('i_1, i_2 [A]', 'FontSize',8,'FontWeight','bold');
    yline(0);
    legend(["i_1(t)", "i_2(t)"], Location="bestoutside");
    fg = gcf;
    fg.Position(3) = fg.Position(3) +100;
    fg.Position(4) = fg.Position(4) +100;
    hold off;

    figure;

    subplot(2,1,1);
    hold on;
    grid on;
    grid minor;
    set(gca, "FontSize", 7)
    plot(t, Y_euler(3,:), 'g');
    title(tytul+" - metoda Eulera", FontSize=11, FontWeight="bold");
    xlabel('t [s]', 'FontSize', 8, 'FontWeight','bold');
    ylabel('u_C [V]', 'FontSize',8,'FontWeight','bold');
    yline(0);
    legend(["u_c(t)"], Location="bestoutside");
    hold off;

    subplot(2,1,2);
    hold on;
    grid on;
    grid minor;
    set(gca, "FontSize", 7);
    plot(t, Y_impr_euler(3,:), 'g');
    title(tytul+" - metoda ulepszona Eulera", FontSize=11, FontWeight="bold");
    xlabel('t [s]', 'FontSize', 8, 'FontWeight','bold');
    ylabel('u_C [V]', 'FontSize',8,'FontWeight','bold');
    yline(0);
    legend(["u_C(t)"], Location="bestoutside");
    fg = gcf;
    fg.Position(3) = fg.Position(3) +100;
    fg.Position(4) = fg.Position(4) +100;
    hold off;

    figure;
    hold on;
    grid minor;
    set(gca, "FontSize", 7);
    plot(t,Y_euler(4,:), 'r',t, Y_impr_euler(4,:), 'b');
    title("Wykres funkcji wymuszenia "+tytul + " - ", FontSize=11, FontWeight="bold");
    xlabel('t [s]', 'FontSize', 8, 'FontWeight','bold');
    ylabel('e', 'FontSize',8,'FontWeight','bold');
    yline(0);
    legend(["m. ulepszona Eulera - e(t)", "m. Eulera - e(t)"], Location="southoutside", Orientation="horizontal");
    hold off;
end

simulation(A, B, E, y0, t_przedzial, h, "e(t) = \{120 : t < T/2\} v \{0 : t >= T/2\}");
simulation(A, B, e_sin1, y0, t_przedzial, h, "e(t) = 240sin(t)");
simulation(A, B, e_sin2, y0, t_przedzial, h, "e(t) = 210sin(2pi*5*t)");
simulation(A, B, e_sin3, y0, t_przedzial, h, "e(t) = 120sin(2pi*50*t)");


