%% Fit isolator stiffness and damping to Fig. 13 axial peak
clear; clc;
set(groot, 'defaultAxesFontSize', 14);
set(groot, 'defaultLineLineWidth', 1.5);

m      = 467/9.81;                 % RWA mass [kg]
lbin2N = 175.13;                   % lb/in -> N/m

f_target  = 17.5;                  % peak frequency read from Fig. 13 [Hz]
Tr_target = 6.5;                   % peak transmissibility read from Fig. 13

f = 0:0.001:50;                    % frequency grid for plotting [Hz]

% Design variables p = [k_isolator/100 (lb/in), xi], scaled so both are similar size
cost = @(p) peak_error(p, m, lbin2N, f, f_target, Tr_target);
lb = [6.70 0.025];
ub = [15.0 0.170];
p0 = [7.90 0.08];

opts  = optimoptions('fmincon', 'Display', 'iter');
p_opt = fmincon(cost, p0, [], [], [], [], lb, ub, [], opts);

%% Results
k_isolator = 100*p_opt(1);  xi = p_opt(2);
k_eq = 3*k_isolator*lbin2N;
wn   = sqrt(k_eq/m);
Tr   = transmisibility(2*pi*f, xi, wn);
[Tr_pk, j] = max(Tr);
fprintf('k_isolator = %.4e N/m, xi = %.4f\n', k_isolator*lbin2N, xi);
fprintf('fn = %.2f Hz, peak %.2f at %.2f Hz (target %.1f at %.1f Hz)\n', ...
        wn/(2*pi), Tr_pk, f(j), Tr_target, f_target);

plot(f, Tr); grid on; hold on
plot(f_target, Tr_target, 'rv', 'MarkerFaceColor', 'r');
xlabel('Frequency (Hz)'); ylabel('Transmissibility')
legend('Fitted model', 'Fig. 13 peak')

%% Local functions
function J = peak_error(p, m, lbin2N, ~, f_target, Tr_target)
    % Analytic peak location keeps the cost smooth for fmincon
    xi   = p(2);
    fn   = sqrt(3*100*p(1)*lbin2N/m)/(2*pi);
    r_pk = sqrt(sqrt(1 + 8*xi^2) - 1)/(2*xi);
    Tr_pk = sqrt((1+(2*xi*r_pk)^2)/((1-r_pk^2)^2 + (2*xi*r_pk)^2));
    J = ((r_pk*fn - f_target)/f_target)^2 + ((Tr_pk - Tr_target)/Tr_target)^2;
end

function Tr = transmisibility(w, xi, wn)
    r  = w/wn;
    Tr = sqrt((1+(2*xi*r).^2)./((1-r.^2).^2 + (2*xi*r).^2));
end