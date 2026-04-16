% t_przedział - przedział czasowy symulacji
% h - krok czasowy
% e_t - funkcja wymuszenia

% interpolacja wielomianowa Newtona
function M_n = interp_wielomian(u1, uL1, M)
    n = length(uL1);
    Ir = M;
    for i= 2:n
        for j =n:-1:i
            Ir(j) = (Ir(j) - Ir(j-1))/(uL1(j)-uL1(j-i+1));
        end
    end
    M_n = Ir(1);
    du = 1;
    for i = 2:n
        du = du*(u1 - uL1(i-1));
        M_n = M_n + Ir(i)*du;
    end
end

% interpolacja splajnami 3. stopnia : S(x) = ai + bi*x + ci*x^2 + di*x^3
function y = phi(xi, h, x)
        if (x<xi-2*h) || (x > xi+2*h)
            y = 0;
        elseif x <xi-h
            y = (x - (xi-2*h))^3;
        elseif x <xi
            y = (x-(xi-2*h))^3 - 4*(x-(xi-h))^3;
        elseif x < xi+h
            y = ((xi+2*h) - x)^3 - 4*((xi+h) -x)^3;
        else
            y = ((xi+2*h) - x)^3;
        end
        y = y/h^3;
end
function M_n = interp_splajn(u1, uL1, M)
    uL1_tmp = uL1(2:end-2);
    uL1_tmp = [uL1_tmp, uL1(end)];
    M_tmp = M(2:end-2);
    M_tmp = [M_tmp, M(end)];

    h = uL1_tmp(2)-uL1_tmp(1); 
    n = length(uL1_tmp)-1; 

    alpha = (M_tmp(2) - M_tmp(1))/(uL1_tmp(2) - uL1_tmp(1));
    beta = (M_tmp(end) - M_tmp(end-1))/(uL1_tmp(end)-uL1_tmp(end-1));
    
    A = zeros(n+1);
    B = zeros(n+1,1);
    C = zeros(n+3,1);
    A(1,1) = 4;
    A(1,2) = 2;
    B(1) = M_tmp(1) + h/3*alpha;

    for i =2:n
        A(i,i-1) = 1;
        A(i,i) = 4;
        A(i,i+1)= 1;
        B(i) = M_tmp(i);
    end
    A(n+1,n+1) = 4;
    A(n+1,n) = 2;
    B(n+1) = M_tmp(n+1) + h/3*beta;
    
    C(2:n+2) = A\B;
    C(1) = C(3) - h/3*alpha;
    C(n+3) = C(n+1) -h/3*beta;

    M_n = 0;
    for i = -1:n+1
        ui = uL1_tmp(1) + i*h;
        M_n = M_n + C(i+2)*phi(ui, h, u1);
    end
end

% aproksymacja wielomianami d-tego stopnia 
function M_n = aproks(d, u1, uL1, M)
    n = length(uL1);
    m = zeros(n,d+1);
    m(:,1) = 1;
    for i= 2:d+1
        m(:,i) = uL1.^(i-1);
    end
    a = m\M';
    tmp = a';
    M_n = 0;
    for i = 1:d+1
        M_n = M_n + tmp(i)*u1^(i-1);
    end
end

% Obliczanie układu równań różniczkowych 
% za pomocą metody prostej Eulera
function [y_i1, y_i2, y_uC, y_uR2] = euler(uL1, m, e_t, y0, t_przedzial, h)
    t = t_przedzial(1):h:t_przedzial(2); 
    R1 = 0.1;
    R2 = 10;
    C = 0.5;
    L1 = 3;
    L2 = 5;
    % lista metod interpolacji, aproksymacji
    metoda = {@(u1, uL1, M) interp_wielomian(u1, uL1, M), @(u1, uL1, M) interp_splajn(u1, uL1, M), @(u1, uL1, M) aproks(3, u1, uL1, M), @(u1, uL1, M) aproks(5, u1, uL1, M)};
    % definicja tablic i1, i2, uC, uR2 dla każdej metody
    % interpolacji/aproksymacji
    y_i1 = zeros(4, length(t)); y_i2 = zeros(4, length(t)); y_uC = zeros(4, length(t)); y_uR2 = zeros(4, length(t)); 
    % określam początkowe wartości zmiennych i1, i2, uC, uR2;
    y_i1(:,1) = y0(1); y_i2(:,1) = y0(2); y_uC(:,1) = y0(3); y_uR2(:,1) = y_i2(:,1)*R2;
    % definiuje tablicę dla wartości M zależnej od u1
    M = zeros(4);
    % definiuje tablicę napięcia u1 i przyjmuje początkowe wartości dla każdej metody
    u1 = zeros(4);
    % definiuje tablicę pochodnych dla każdej metody obliczania funkcji M(u1)
    di1_dt = zeros(4,1); di2_dt = zeros(4,1); duC_dt = zeros(4,1);
    
    for i = 1:length(metoda)
        M(i) = metoda{i}(u1(i), uL1, m);
    end
    for i = 1:(length(t) - 1)
        for j = 1:length(metoda)
            i1(j) = y_i1(j,i);
            i2(j) = y_i2(j,i);
            uC(j) = y_uC(j,i);

            % wyliczam u1 z wzoru:
            % u1_(j+1) = L1*di1/dt
            u1(j) = abs(L1*di1_dt(j));
            if u1(j) > 300
                M(j) = 0.18;
            else
                M(j) = metoda{j}(u1(j), uL1, m); 
            end
            % obliczam równania różniczkowe di1/dt, di2/dt, duC/dt
            di1_dt(j) = (1/(L1/M(j) - M(j)/L2))*(-(R1*i1(j)/M(j)) + (R2*i2(j)/L2) - (uC(j)/M(j)) + (e_t(t(i))/M(j)));
            di2_dt(j) = (1/(M(j)/L1 - L2/M(j)))*(-R1*i1(j)/L1 + R2*i2(j)/M(j) - uC(j)/L1 + e_t(t(i))/L1);   
            duC_dt(j) = i1(j)/C; 
            % obliczam następne wartości i1, i2, uC, uR2 dla każdej metody
            % interpolacji/aproksymacji
            y_i1(j,i+1) = i1(j) + di1_dt(j)*h;
            y_i2(j,i+1) = i2(j) + di2_dt(j)*h;
            y_uC(j,i+1) = uC(j) + duC_dt(j)*h;
            y_uR2(j,i+1) = R2*y_i2(j,i+1);
        end
    end
end

% Symulator stanu nieustalonego dla poszczególnych wymuszeń
function simulation(e_t, y0, t_przedzial, h, tytul)
    U_L1 = [20, 50, 100, 150, 200, 250, 280, 300];
    M = [0.46, 0.64, 0.78, 0.68, 0.44, 0.23, 0.18, 0.18];

    t = t_przedzial(1):h:t_przedzial(2);

    [y_i1, y_i2, y_uC, y_uR2] = euler(U_L1, M, e_t, y0, t_przedzial, h);
    u1 = 0:10:300;
    M_iw = zeros(length(u1),1);
    M_is = zeros(length(u1),1);
    M_aw3 = zeros(length(u1),1);
    M_aw5 = zeros(length(u1),1);
    for i = 1:length(u1)
        M_iw(i) = interp_wielomian(u1(i),U_L1,M);
        M_is(i) = interp_splajn(u1(i),U_L1,M);
        M_aw3(i) = aproks(3,u1(i),U_L1,M);
        M_aw5(i) = aproks(5,u1(i),U_L1,M);
    end
    figure;
    hold on;
    grid on;
    grid minor;
    plot(u1, M_iw, 'k', u1, M_is, 'b', u1, M_aw3, 'g', u1, M_aw5, 'r');
    title("Wykres M(u_1)");
    yline(0);
    xlabel("u_1 [V]");
    ylabel("M [H]");
    legend(["interp. wielom.", "interp. splejnami", "aproksym. wielom. 3. stopnia", "aproksym. wielom. 5. stopnia"], Location="bestoutside", Orientation="horizontal");
    hold off;
    fg = gcf;
    fg.Position(3) = fg.Position(3)+400;
    
    figure;
    hold on;
    grid on;
    grid minor;
    plot(t, y_i1(1,:), 'k', t, y_i1(2,:), 'g', t,y_i1(3,:), 'r', t, y_i1(4,:), 'b');
    title("Wykres i_1(t) dla "+tytul);
    yline(0);
    xlabel("t [s]");
    ylabel("i_1 [A]");
    legend(["interp. wielom.", "interp. splejnami", "aproksym. wielom. 3. stopnia", "aproksym. wielom. 5. stopnia"], Location="bestoutside", Orientation="horizontal");
    hold off;
    fg = gcf;
    fg.Position(3) = fg.Position(3)+400;

    figure;
    hold on;
    grid on;
    grid minor;
    plot(t, y_i2(1,:), 'k', t, y_i2(2,:), 'g', t,y_i2(3,:), 'r', t, y_i2(4,:), 'b');
    title("Wykres i_2(t) dla "+tytul);
    yline(0);
    xlabel("t [s]");
    ylabel("i_2 [A]");
    legend(["interp. wielom.", "interp. splejnami", "aproksym. wielom. 3. stopnia", "aproksym. wielom. 5. stopnia"], Location="bestoutside", Orientation="horizontal");
    hold off;
    fg = gcf;
    fg.Position(3) = fg.Position(3)+400;

    figure;
    hold on;
    grid on;
    grid minor;
    plot(t, y_uC(1,:), 'k', t, y_uC(2,:), 'g', t,y_uC(3,:), 'r', t, y_uC(4,:), 'b');
    title("Wykres u_C(t) dla "+tytul);
    yline(0);
    xlabel("t [s]");
    ylabel("u_C [V]");
    legend(["interp. wielom.", "interp. splejnami", "aproksym. wielom. 3. stopnia", "aproksym. wielom. 5. stopnia"], Location="bestoutside", Orientation="horizontal");    
    hold off;
    fg = gcf;
    fg.Position(3) = fg.Position(3)+400;

    figure;
    hold on;
    grid on;
    grid minor;
    plot(t, y_uR2(1,:), 'k', t, y_uR2(2,:), 'g', t,y_uR2(3,:), 'r', t, y_uR2(4,:), 'b');
    title("Wykres u_{R2}(t) dla "+tytul);
    yline(0);
    xlabel("t [s]");
    ylabel("u_{R2} [V]");
    legend(["interp. wielom.", "interp. splejnami", "aproksym. wielom. 3. stopnia", "aproksym. wielom. 5. stopnia"], Location="bestoutside", Orientation="horizontal");
    hold off;
    fg = gcf;
    fg.Position(3) = fg.Position(3)+400;
end 

y0 = [0,0,0]; % Stan początkowy obwodu w stanie wyłączonym
t_przedzial = [0,30]; % czas początkowy i końcowy symulacji
h = 0.005; 
% Funkcje wymuszeń
e_sin1 = @(t) 240*sin(t);
e_sin2 = @(t) 120*sin(2*pi*50*t);

simulation(e_sin1, y0, t_przedzial, h, "e(t) = 240sin(t)");
simulation(e_sin2, y0, t_przedzial, h, "e(t) = 120sin(2pi*50*t)");

