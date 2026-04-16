% Metoda prosta Eulera
function y = euler(A, B, e_t, y0, t, h)
    y = zeros(length(y0), length(t)); % definicja tablicy wartości układu w czasach t
    y(:, 1) = y0;
    for i = 1:(length(t) - 1)
        y(:, i+1) = y(:, i) + h*(A*y(:,i) + B*e_t(t(i)));
    end
end
% Oblicznie wartości mocy chwilowej
function P = i_power(R1,R2,i1,i2)
    P = R1*i1.^2 + R2*i2.^2;
end
% Całkowanie metodą prostokątów
function I = integr_rect(P, h)
    I = 0;    
    for i = 1:length(P)
        I = I + P(i);
    end
    I = I*h;
end
% Całkowanie metodą Simpsona
function I = integr_simpson(P, h)
    I = 0;
    m = length(P);
    for i = 1:2:m-2
        I = I + P(i) + 4*P(i+1) + P(i+2);
    end
    I = I*h/3;
end
% Rysowanie pola pod wykresem funkcji P
function drawIntegral_rect(P, t, tytul)
    figure;
    hold on;
    grid on;
    grid minor;
    area(t, P, 'FaceColor', 'blue', 'FaceAlpha', 0.25, 'EdgeColor', 'blue');
    p = plot(t,P,'b', DisplayName="P(t)");
    title(tytul, 'FontSize', 12,'FontWeight','bold');
    yline(0);
    legend(p, Location="southoutside");
    hold off;
    fg = gcf;
    fg.Position(3) = fg.Position(3)+400;
end
function drawIntegral_Simpson(P,t, dt, tytul)
        m = (t(end)-t(1))/dt;
        figure;
        hold on;
        grid on;
        grid minor;
        for i = 1:2:m-2
            t1 = t(i:i+2);
            P1 = P(i:i+2);
            M = [1, t1(1), t(1)^2;
                1, t1(2), t(2)^2;
                1, t1(3), t(3)^2];
            Y = [P1(1), P1(2), P1(3)];
            a = M'.*M./M'*Y';
            
            td = linspace(t1(1),t1(3),50);
            Pd = ones(3,1)*a(1);
            for j = 2:3
                Pd = Pd + a(j)*td.^(j-1);
            end
            plot(td,Pd, 'b');
        end
        area(t, P, 'FaceColor', 'blue', 'FaceAlpha', 0.25, 'EdgeColor', 'blue');
        p = plot(t,P,'b', DisplayName="P(t)");
        title(tytul, 'FontSize', 9,'FontWeight','bold');
        yline(0);
        legend(p, Location="southoutside");
        hold off;
        fg = gcf;
        fg.Position(3) = fg.Position(3)+400;
end
% Symulator stanu nieustalonego
function simulation(A,B, R1, R2, e_t, y0, t_przedzial, h1, h2, tytul)
    t1 = t_przedzial(1):h1:t_przedzial(2);
    t2 = t_przedzial(1):h2:t_przedzial(2);

    y1 = euler(A,B,e_t,y0,t1,h1);
    y2 = euler(A,B,e_t,y0,t2,h2);
    % Moc chwilowa
    p1 = i_power(R1,R2,y1(1,:),y1(2,:));
    p2 = i_power(R1,R2,y2(1,:),y2(2,:));
    % Moc całkowita
    P1_rect = integr_rect(p1,h1);
    P2_rect = integr_rect(p2,h2);
    P1_simpson = integr_simpson(p1,h1);
    P2_simpson = integr_simpson(p2,h2);
    %Wykres funkcji mocy chwilowej i mocy całkowitej - pole powierzchni pod tą funkcją
    drawIntegral_rect(p1, t1, "metoda prostokątów, krok krótki - "+tytul);
    %drawIntegral_Simpson(p1, t1, h1, "metoda parabol, krok krótki - "+tytul);
    drawIntegral_rect(p2, t2, "metoda prostokątów, krok długi - "+tytul);
    %drawIntegral_Simpson(p2, t2, h2, "metoda parabol, krok długi - "+tytul);
        
    fprintf("Wartość mocy czynnej dla wymuszenia " + tytul +":\n");
    fprintf("Metoda prostokątów:\ndt1 = %.4f\tP = %f\ndt2 = %.4f\tP = %f\n", h1, P1_rect, h2, P2_rect);
    fprintf("Metoda parabol:\ndt1 = %.4f\tP = %f\ndt2 = %.4f\tP = %f\n", h1, P1_simpson, h2, P2_simpson);
end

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
t_przedzial = [0,30]; % Czas początkowy i końcowy symulacji

% Funkcje wymuszeń
e_1 = @(t) 1;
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
    
e_test = @(t) sin(t);

simulation(A,B,R1,R2, e_test, y0, t_przedzial, 0.001, 0.1, "e(t) = sin(t)");
simulation(A,B,R1,R2, e_1, y0, t_przedzial, 0.001, 0.1, "e(t) = 1");
simulation(A,B,R1,R2, E, y0, t_przedzial, 0.001, 0.1, "e(t) = {120 : t < T/2} v {0 : t >= T/2}");
simulation(A,B,R1,R2, e_sin1, y0, t_przedzial, 0.001, 0.1, "e(t) = 240sin(t)");
simulation(A,B,R1,R2, e_sin2, y0, t_przedzial, 0.0008, 0.08, "e(t) = 210sin(2πft) dla f=5Hz");
simulation(A,B,R1,R2, e_sin3, y0, t_przedzial, 0.00009, 0.009, "e(t) = 120sin(2πft) dla f=50Hz");

