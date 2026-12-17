%% TMD_design.m: tuned mass damper design for the RWA-isolator system
% Coordinates: x1 = rotor, x2 = housing, x3 = TMD
clear; clc;
set(groot, 'defaultAxesFontSize', 14);
set(groot, 'defaultLineLineWidth', 3);
%% Physical parameters (baseline 2-DOF model)
p.mr = (467/9.81)*0.4;               % rotor mass [kg]
p.mh = (467/9.81)*0.6;               % housing mass [kg]
p.kr = 4.962657926523797e+06;        % bearing stiffness [N/m]
p.cr = 59.821560416979949;           % bearing damping [N*s/m]
p.ki = 5.824854448707820e+05;        % isolators combined [N/m]
p.ci = 8.223390454092446e+02;        % isolators combined [N*s/m]

F0 = [0.218061369023070 0.082518541469397 0.043985498792842 0.021859238682765]; % [N]
h  = [1.0 2.0 2.8 5.2];              % harmonic ratios
wn = 2*pi*81.25;                     % clamped rotor resonance [rad/s]

%% Trapezoidal convergence: baseline (no TMD)
tol   = 1e-8;                       % stop when |A_k - A_(k-1)| < tol
K_max = 30;                         % safety cap on refinements
w0 = 2*pi*0.1;                       % lower limit [rad/s] (0.1 Hz)
wf = 2*pi*105;                       % upper limit [rad/s] (105 Hz)

N_runs = 2;                         % coarsest grid: endpoints only
A_runs = integrate_H(w0, wf, N_runs, p, 0, 0, 0);
dA     = Inf;

while dA >= tol && numel(N_runs) <= K_max
    N_new = 2*(N_runs(end) - 1) + 1;            % double the intervals
    A_new = integrate_H(w0, wf, N_new, p, 0, 0, 0);
    dA    = abs(A_new - A_runs(end));
    N_runs(end+1) = N_new;
    A_runs(end+1) = A_new;
end

% Relative iterative error between consecutive runs
err = abs(diff(A_runs)) ./ abs(A_runs(2:end));

figure;
loglog(N_runs(2:end), err, 'o-', 'LineWidth', 1.3); grid on
xlabel('Number of integration points, N')
ylabel('Iterative error')
fprintf('Converged at N = %d: integral = %.10f rad/s (change %.2e)\n', ...
        N_runs(end), A_runs(end), dA);

figure;
semilogx(N_runs, A_runs, 'o-', 'LineWidth', 1.3); grid on
xlabel('Number of integration points, N')
ylabel('Integral of |H| (rad/s)')
%% TMD mass sweep: optimize kt, ct for each TMD-to-housing mass ratio
N_opt = 500;                                   % integration points
Mtot  = p.mr + p.mh;                           % total RWA mass [kg]
f_iso = 17.4;                                  % baseline isolator mode [Hz]
fracs = 0.01:0.01:0.5;                         % swept mass limit, mt_max/mh
nF    = numel(fracs);
res   = zeros(nF, 6);                          % [mt kt ct fT zetaT area]

A_base = integrate_H(w0, wf, N_opt, p, 0, 0, 0);
opts   = optimoptions('fmincon', 'Display', 'off');
warning('off', 'MATLAB:singularMatrix');
warning('off', 'MATLAB:nearlySingularMatrix');

for n = 1:nF
    mt_max = fracs(n)*p.mh;

    % Den Hartog start for this mass (its mass ratio uses the whole RWA)
    mu  = mt_max/Mtot;
    wt0 = 2*pi*f_iso/(1 + mu);
    zt0 = sqrt(3*mu/(8*(1 + mu)^3));
    mt0 = 0.99*mt_max;                         % just inside the bound
    x0  = log([mt0, mt0*wt0^2, 2*zt0*mt0*wt0]);

    % Bounds on [mt kt ct]: mass swept, spring and damping fixed and loose
    lb = [0,   0,   0];
    ub = [mt_max, 1e6, 1e6];

    x_opt = fmincon(@(x) tmd_cost(x, w0, wf, N_opt, p), x0, ...
                    [], [], [], [], log(lb), log(ub), [], opts);

    d = exp(x_opt);  mt = d(1);  kt = d(2);  ct = d(3);
    res(n,:) = [mt, kt, ct, sqrt(kt/mt)/(2*pi), ct/(2*sqrt(kt*mt)), ...
                integrate_H(w0, wf, N_opt, p, mt, kt, ct)];
end

warning('on', 'MATLAB:singularMatrix');
warning('on', 'MATLAB:nearlySingularMatrix');

%% Optimized designs
fprintf('\nBaseline area (no TMD): %.2f rad/s\n\n', A_base);
fprintf('%6s %8s %11s %11s %8s %8s %9s\n', ...
        'mt/mh', 'mt (kg)', 'kt (N/m)', 'ct (Ns/m)', 'fT (Hz)', 'zetaT', 'area');
for n = 1:nF
    fprintf('%6.2f %8.3f %11.4g %11.4g %8.2f %8.4f %9.2f\n', fracs(n), res(n,:));
end

%% Area under transmissibility and launch cost vs. TMD mass ratio
cost_per_kg = 3000;                            % launch cost [$/kg]
cost = cost_per_kg*res(:,1);                   % added launch cost per wheel [$]

figure;
yyaxis left
plot(fracs, res(:,6), 'o-', 'LineWidth', 1.3); hold on
yline(A_base, '--', 'Baseline (no TMD)', 'LabelHorizontalAlignment', 'left');
ylabel('Area under |H| (rad/s)')
yyaxis right
plot(fracs, cost/1e3, 's-', 'LineWidth', 1.3);
ylabel('Added launch cost per wheel (thousand $)')

grid on
xlabel('TMD mass ratio, m_T / m_H')
legend('Area under |H|', 'Baseline (no TMD)', 'Launch cost', ...
       'Location', 'northwest')

%%
plot_designs(p, res([1 25 50], 1:3));   % mT/mH = 0.01, 0.05, 0.10, 0.25, 0.50%% Local functions (must stay at the end of the script)
%%
function A = integrate_H(w0, wf, N, p, mt, kt, ct)
    % Trapezoidal integral of |H(iw)| from w0 to wf [rad/s] using N points
    w = linspace(w0, wf, N);
    H = zeros(size(w));
    for n = 1:N
        H(n) = tmd_tf(w(n), p, mt, kt, ct);
    end
    A = trapz(w, H);
end

function H = tmd_tf(w, p, mt, kt, ct)
    % |F_T / F| at frequency w [rad/s]: unit force on rotor, force through isolators
    s  = 1i*w;
    ZR = p.kr + p.cr*s;                  % bearing
    ZI = p.ki + p.ci*s;                  % isolators
    ZT = kt + ct*s;                      % TMD
    if mt == 0                           % no TMD: 3x3 would be singular
        D = [p.mr*s^2+ZR,  -ZR;
             -ZR,           p.mh*s^2+ZR+ZI];
        X = D \ [1; 0];
    else
        D = [p.mr*s^2+ZR,  -ZR,                0;
             -ZR,           p.mh*s^2+ZR+ZI+ZT, -ZT;
             0,            -ZT,                 mt*s^2+ZT];
        X = D \ [1; 0; 0];
    end
    H = abs(ZI*X(2));                    % housing motion times isolator stiffness
end

function J = tmd_cost(x, w0, wf, N, p)
% Integral of |H| for design x = log([mt kt ct])
d = exp(x);                              % always positive
J = integrate_H(w0, wf, N, p, d(1), d(2), d(3));
if ~isfinite(J), J = Inf; end            % reject failed solves
end

function plot_designs(p, designs, f)
% Plot |F_T/F| vs. frequency for the baseline and each TMD design
%   designs: n-by-3 matrix, one row per design: [mt kt ct]
%   f:       frequency vector [Hz] (optional)
if nargin < 3, f = (0.1:0.01:105)'; end

figure; hold on; grid on
H = arrayfun(@(fi) tmd_tf(2*pi*fi, p, 0, 0, 0), f);
plot(f, H, 'k', 'LineWidth', 1.3, 'DisplayName', 'Baseline (no TMD)');

for n = 1:size(designs, 1)
    mt = designs(n,1);  kt = designs(n,2);  ct = designs(n,3);
    H  = arrayfun(@(fi) tmd_tf(2*pi*fi, p, mt, kt, ct), f);
    plot(f, H, 'LineWidth', 1.3, 'DisplayName', ...
        sprintf('m_T = %.2f kg (m_T/m_H = %.2f)', mt, mt/p.mh));
end

xlabel('Frequency (Hz)'); ylabel('|H(i\omega)|')
legend('Location', 'northeast')
end