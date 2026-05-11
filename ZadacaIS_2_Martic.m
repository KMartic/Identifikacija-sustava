close all; 
clear all; 
clc

jmbag = input('Unesi ostale znamenke svog JMBAG broja: 0035');

rand('state', jmbag);
a = 000.1+000.9*rand;
b = 00.1+00.9*rand;
c = 0.1+0.9*rand;
d = 1+9*rand;
e = 00.1+00.9*rand;
f = 10+90*rand;
Kp = 10*rand;
g = sum([a b c d]);

%% prepisao sam simulink model u matlab skriptu da bi bilo lakse programiratoi
num = [Kp];
den = [(a*b*c*d) (a*b*c+a*b*d+a*c*d+b*c*d) (a*b+a*c+b*c+a*d+b*d+c*d) (a+b+c+d) 1];
Ts = 0.01;
t = 0:Ts:30;
G = tf(num,den)
u = double(t >= 1);
yc_ = lsim(G, u, t);
yc = yc_;

figure(1);
hold on; 
plot(t, yc, 'LineWidth', 1.5);
plot(t, u, 'LineWidth', 1.5);
legend('odziv', 'skokovita pobuda');
xlabel('t'); 
ylabel('y(t)');
title('odziv szstava na skokovitu pobudu');
grid on;


stdev = 0.05*Kp;
ym = yc;	
ymf = ym;
Tdf = 0.0;

diff_ym = [0;diff(ymf)/Ts];

% Stacionarno stanje procesa
yss = mean(ym(length(t)-20:length(t)));
% Za jedinicni skok pobude pojacanje je jednako promjeni stac. stanja procesa
Kp_est = yss/1.0;

% Tocka infleksije je tocka maksimuma prve derivacije odziva
[dyc_max,idx_max] = max(diff_ym);

% Nagib pravca je iznos prve derivacije u tocki infleksije
k_pr = dyc_max;

% "Offset" parametar
b_pr = ymf(idx_max) - k_pr*t(idx_max);

figure(2);
plot(t,diff_ym,'r','LineWidth',2);
xlabel('t [s]');
ylabel('dy/dt');
title('prva derivacija odziva');
grid on;

% Odziv na step
figure(3),plot(t,ymf,'b','LineWidth',2),hold on,grid on
% Pravac kroz tocku infleksije
figure(3),plot(t,k_pr*t+b_pr,'r:','LineWidth',2),hold on,grid on
% Stacionarno stanje
figure(3),plot([0 max(t)],yss*[1 1],'g-.','LineWidth',2),hold on,grid on
axis([0 max(t) -0.5 (0.5+Kp)])
xlabel('t [s]');ylabel('y');legend('Odziv y','Pravac kroz tocku infleksije','Stacionarna vrijednost')

% Nadomjesno mrtvo vrijeme se dobije izjednacavanjem jednadzbe pravca s nulom
Tu = - b_pr/k_pr;

% Nadomjesna vremenska konstanta P1 clana dobije se izjednacavanjem jednadzbe pravca 
% sa stacionarnom vrijednoscu odziva i oduzimanjem iznosa mrtvog vremena

Tg = (yss - b_pr)/k_pr - Tu;

% Korekcija Tu s obzirom na kasnjenje filtra
Tu = Tu - Tdf;

indx = fix(Tu/Ts);

% Ispis parametara procesa
fprintf(1,'\n Nadomjesno mrtvo vrijeme Tu = %f \n', Tu);
fprintf(1,'\n Nadomjesna vr. konstanta Tg = %f \n', Tg);
fprintf(1,'\n Pojacanje procesa Kp = %f \n', Kp_est);

% Proracun parametara PTn modela procesa Tp i n
n_norm = [2 3 4 5 6 7 8 9 10];
Tg_Tu_norm = [9.65 4.59 3.13 2.44 2.03 1.75 1.56 1.41 1.29];

Tg_Tu = Tg/Tu;

Tg_Tu_err = Tg_Tu - Tg_Tu_norm;
[val,idx] = min(abs(Tg_Tu_err));

n = n_norm(idx);
Tp1 = Tg*(n-1)^(n-1)/prod(1:n-1)/exp(n-1);

sum_ni = 1.0;
for(cnt = 1:n-1)
	sum_ni = sum_ni + ((n-1)^cnt)/prod(1:cnt);
end
Tp2 = Tu/(n-1 - prod(1:n-1)/((n-1)^(n-1))*(exp(n-1)-sum_ni));

Tp = 0.5*(Tp1 + Tp2);

% Ispis parametara PTn procesa
fprintf(1,'\n Red procesa n = %d \n', n);
fprintf(1,'\n Nadomjesna vr. konstanta Tp = %f \n', Tp);
fprintf(1,'\n Pojacanje procesa Kp = %f \n', Kp_est);

num_n = Kp_est;
den_n = [Tp 1];
for(cnt = 1:n-1)
	den_n = conv(den_n,[Tp 1]);
end

yn_est = step(tf(num_n,den_n),t);
y_dl_est = step(tf(num_n,[Tg 1]),t(1:length(t)-indx));

y_dl_calc = [zeros(size(1:indx)) y_dl_est']';

% Usporedba modela procesa
figure(4),
hold on;
plot(t,ym,'b','LineWidth',2);
plot(t,yn_est,'r','LineWidth',2);
plot(t,y_dl_calc,'g','LineWidth',2);
legend('Originalni proces','Küpfmüller/Strejcova metoda','FOPDT');
title('Usporedba odziva metoda');
xlabel('t [s]');
ylabel('y');
grid on;

MSEn = sqrt(sum((ym - yn_est).^2))/length(t);
fprintf(1,'\n Srednje kv. odstupanje odziva Küpfmüller/Strejc modela procesa MSEn = %f \n', MSEn);

MSEd = sqrt(sum((ym - y_dl_calc).^2))/length(t);
fprintf(1,'\n Srednje kv. odstupanje odziva FOPDT modela procesa MSEd = %f \n', MSEd);