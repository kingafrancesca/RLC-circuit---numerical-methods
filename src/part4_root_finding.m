% Metoda udoskonalona Eulera
function y = euler(A, B, y0, t, h, f)
    y = zeros(length(y0), length(t)); % definicja tablicy wartości układu w czasach t
    y(:, 1) = y0;

    for i = 1:(length(t) - 1)
        e1 = 100*sin(2*pi*f*t(i));
        f1 = A*y(:, i) + B*e1;
        e2 = 100*sin(2*pi*f*(t(i)+h/2));
        f2 = A*(y(:, i) + h/2*f1) + B*e2;
        y(:, i+1) = y(:, i) + h*f2;
    end
end
% Oblicznie wartości mocy chwilowej
function P = i_power(R1,R2,i1,i2)
    P = R1*i1.^2 + R2*i2.^2;
end
% Całkowanie metodą Simpsona
function I = integr_simpson(P, t)
    m = length(t)-1;
    h = (t(end)-t(1))/m;
    I = (h/3)*(P(1) + 4*sum(P(2:2:end-1)) + 2*sum(P(3:2:end-2))+ P(end));
end
% Rysowanie funkcji - graficzne pokazanie miejsc zerowych F(f)
function drawFunction(A, B, R1, R2, P, f0, fn, df, t, h, y0)
    f = f0:df:fn;
    F = zeros(length(f),1);
    for i = 1:length(f)
        y = euler(A, B, y0, t, h, f(i));
        p = i_power(R1, R2, y(1,:), y(2,:));
        F(i) = integr_simpson(p, t) - P;
    end
    
    figure;
    hold on;
    grid on;
    grid minor;
    plot(f, F, 'b');
    title("Wykres funkcji F(f)", FontSize=10, FontWeight="bold");
    yline(0);
    xlabel("f [Hz]");
    ylabel("F [W]");
    xticks(f0:0.1:fn);
    xtickangle(90);
    legend("F(f)", Location="southoutside");
    hold off;
end
% Funkcje szukające miejsca zerowego funkcji F(f)
% metoda bisekcji
function [f, F, iter, iter_P] = bisection(A, B, R1, R2, P, f1, f2, d, y0, t, h)
    y1 = euler(A, B, y0, t, h, f1);
    y2 = euler(A, B, y0, t, h, f2);
    p1 = i_power(R1, R2, y1(1,:), y1(2,:));
    F1 = integr_simpson(p1, t) - P;
    p2 = i_power(R1, R2, y2(1,:), y2(2,:));
    F2 = integr_simpson(p2, t) - P;
    iter = 0;
    iter_P = 2;

    while true
        iter = iter + 1;
        f_next = (f1+f2)/2;
        y_next = euler(A, B, y0, t, h, f_next);
        p_next = i_power(R1,R2, y_next(1,:), y_next(2,:));
        F_next = integr_simpson(p_next, t) - P;
        iter_P = iter_P +1;
        if F1*F_next <0
            f2 = f_next;
            F2 = F_next;
        else
            f1 = f_next;
            F1 = F_next;
        end
        if iter>0 && (abs(F_next)<d)
            break;
        end
    end
    f = f_next;
    F = F_next;
end
% metoda siecznych
function [f, F, iter, iter_P] = secant(A, B, R1, R2, P, f1, f2, d, y0, t, h)
    y1 = euler(A, B, y0, t, h, f1);
    y2 = euler(A, B, y0, t, h, f2);
    p1 = i_power(R1, R2, y1(1,:), y1(2,:));
    F1 = integr_simpson(p1, t) - P;
    p2 = i_power(R1, R2, y2(1,:), y2(2,:));
    F2 = integr_simpson(p2, t) - P;
    iter = 0;
    iter_P = 2;
    while abs(F2) > d
        iter = iter+1;
        f_next = f2 - F2*(f2-f1)/(F2-F1);
        f1 = f2;
        F1 = F2;
        f2 = f_next;
        y2 = euler(A, B, y0, t, h, f2);
        p2 = i_power(R1, R2, y2(1,:), y2(2,:));
        F2 = integr_simpson(p2, t) - P;
        iter_P = iter_P+1;
    end
    f = f2;
    F = F2;
end
% metoda quasi-Newtona
function [f, F, iter, iter_P] = quasiNewton(A, B, R1, R2, P, f0, d, y0, t, h)
        f = f0;
        df = 1e-5;
        y = euler(A, B, y0, t, h, f);
        p = i_power(R1, R2, y(1,:), y(2,:));
        F = integr_simpson(p, t) - P;
        f_prim = f + df;
        y = euler(A, B, y0, t, h, f_prim);
        p_prim = i_power(R1, R2, y(1,:), y(2,:));
        F_prim = integr_simpson(p_prim, t) - P;
        dF_df = (F_prim - F)/df;
        iter = 0;
        iter_P = 2;
        while abs(F) > d
            iter = iter+1;
            f_new = f - F/dF_df;
            f= f_new;
            y = euler(A, B, y0, t, h, f);
            p = i_power(R1, R2, y(1,:), y(2,:));
            F = integr_simpson(p, t) - P;
            iter_P = iter_P+1;
            f_prim = f + df;
            y = euler(A, B, y0, t, h, f_prim);
            p_prim = i_power(R1, R2, y(1,:), y(2,:));
            F_prim = integr_simpson(p_prim, t) - P;
            iter_P = iter_P+1;
            dF_df = (F_prim - F)/df;
        end
end
% Symulator wyznaczania częstotliwości sygnału wymuszającego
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

h = 0.001;
y0 = [0,0,0]; % Stan początkowy obwodu w stanie wyłączonym
t_przedzial = [0,30]; % Czas początkowy i końcowy symulacji
t = t_przedzial(1):h:t_przedzial(2);
d = 1e-4;

% Wypisanie wyników
% metoda bisekcji
[f_bi, F_bi, i_bi, iP_bi] = bisection(A, B, R1, R2, 406, 0, 0.1, d, y0, t, h);
fprintf("Metoda bisekcji:\n");
fprintf("liczba iteracji = %d\nliczba obliczeń mocy P = %d\nf = %f\nF = %f\n", i_bi, iP_bi, f_bi, F_bi);
[f_bi, F_bi, i_bi, iP_bi] = bisection(A, B, R1, R2, 406, 0.6, 0.7, d, y0, t, h);
fprintf("liczba iteracji = %d\nliczba obliczeń mocy P = %d\nf = %f\nF = %f\n", i_bi, iP_bi, f_bi, F_bi);
% metoda siecznych
[f_sec, F_sec, i_sec, iP_sec] = secant(A, B, R1, R2, 406, 0.05, 0, d, y0, t, h);
fprintf("Metoda siecznych:\n");
fprintf("liczba iteracji = %d\nliczba obliczeń mocy P = %d\nf = %f\nF = %f\n", i_sec, iP_sec, f_sec, F_sec);
[f_sec, F_sec, i_sec, iP_sec] = secant(A, B, R1, R2, 406, 1, 0.6, d, y0, t, h);
fprintf("liczba iteracji = %d\nliczba obliczeń mocy P = %d\nf = %f\nF = %f\n", i_sec, iP_sec, f_sec, F_sec);
% metoda quasi-Newtona
[f_qn, F_qn, i_qn, iP_qn] = quasiNewton(A, B, R1, R2, 406, 0.01, d, y0, t, h);
fprintf("Metoda quasi-Newtona:\n");
fprintf("liczba iteracji = %d\nliczba obliczeń mocy P = %d\nf = %f\nF = %f\n", i_qn, iP_qn, f_qn, F_qn);
[f_qn, F_qn, i_qn, iP_qn] = quasiNewton(A, B, R1, R2, 406, 0.6, d, y0, t, h);
fprintf("liczba iteracji = %d\nliczba obliczeń mocy P = %d\nf = %f\nF = %f\n", i_qn, iP_qn, f_qn, F_qn);
% Sprawdzenie poprawności wyników - graficzna reprezentacja funkcji F(f)
drawFunction(A, B, R1, R2, 406, 0, 2, 1e-3, t, h, y0);
