%% Numerical I-V experiment: hardmounted RWA, recreating Fig. 5 (Hasha)
% 1) Plant:     m*x'' + c*x' + k*x = F(t)
% 2) Forcing:   harmonic unbalance tones + broadband bearing noise
% 3) Run:       step the equation of motion forward in time
% 4) Measure:   transmitted force into the fixture, FT = k*x + c*x'
% 5) Analyze:   averaged spectrum, as a spectrum analyzer would
clear; clc;
set(groot, 'defaultAxesFontSize', 14);
set(groot, 'defaultLineLineWidth', 1.5);
mlb2N = 4.44822e-3;                  % milli-lb -> N

%% 1) Plant
fn = 81.25;  wn = 2*pi*fn;           % rotor axial resonance
f1 = 81.0;   f2 = 81.50;             % half-power points
m  = (467/9.81)*0.4;                 % [kg]
k  = wn^2*m                          % [N/m]
xi = (f2-f1)/(2*fn)
c  = 2*xi*m*wn                       % [N*s/m]

%% 2) Forcing
N       = 14;                        % wheel speed [Hz]
h       = [1.0 2.0 2.8 5.2];         % harmonic ratios
Ft_mlb  = [1.5 2.5 3.0 20];          % Fig. 5 harmonic peaks [mlb]
w  = 2*pi*h*N;                       % harmonic frequencies [rad/s]
r  = w/wn;
F0 = zeros(size(h));
for i = 1:numel(h)
    F0(i) = calc_force(h(i), Ft_mlb(i), N, wn, xi);
end
fs    = 5000;  dt = 1/fs;            % sample rate [Hz]
T_rec = 40;                          % recorded time [s]
t = 0:dt:T_rec - dt;
rng(1);
phi = 2*pi*rand(size(h));            % random starting phase of each harmonic

%% 3) Run the experiment
% Analytical steady-state response of each harmonic, summed (system is linear)
FT = zeros(size(t));
for i = 1:numel(h)
    [x, xd] = calc_response(t, m, c, k, F0(i)*r(i)^2, w(i), phi(i));
    FT = FT + k*x + c*xd;            % transmitted force
end

%% 4-5) Measure and analyze like a spectrum analyzer
T_seg = 1;                           % 1 Hz resolution, 40 averages
[f, A_FT] = analyzer_pwelch(FT, fs, T_seg);
%% Plot
figure;
plot(f, A_FT/mlb2N, 'LineWidth', 1.3); hold on
plot(h*N, Ft_mlb, 'rv', 'MarkerFaceColor', 'r');      % Fig. 5 targets
grid on; xlim([0 100]); ylim([0 32]);
xlabel('Frequency (Hz)'); ylabel('Transmitted force (milli-lb)');
legend('Simulated', 'Fig. 5 targets');

%% Local functions
function F0 = calc_force(N_multiplier, Ft_mlb, N, wn, xi)
    r    = 2*pi*N_multiplier*N/wn;
    term = r^2*sqrt((1+(2*xi*r)^2)/((1-r^2)^2 + (2*xi*r)^2));
    F0   = Ft_mlb*4.44822e-3/term;   % [N]
end

function [f, A] = analyzer_pwelch(x, fs, T_seg)
L      = round(T_seg*fs);                                % samples per block
[P, f] = pwelch(x(:), flattopwin(L), [], [], fs, 'power'); % power spectrum [N^2]
A      = sqrt(2*P);                                      % amplitude [N]
end

function [x, xd] = calc_response(t, m, c, k, F0, w, phi)
    % Steady-state response of m*x'' + c*x' + k*x = F0*sin(w*t + phi)
    %   Returns displacement x and velocity xd at each time in t.
    wn   = sqrt(k/m);                          % natural frequency [rad/s]
    zeta = c/(2*sqrt(k*m));                    % damping ratio
    r    = w/wn;                               % frequency ratio

    X         = (F0/k)/sqrt((1 - r^2)^2 + (2*zeta*r)^2);   % amplitude
    phase_lag = atan2(2*zeta*r, 1 - r^2);   % response lags the force by this angle

    x  = X*sin(w*t + phi - phase_lag);
    xd = X*w*cos(w*t + phi - phase_lag);
end