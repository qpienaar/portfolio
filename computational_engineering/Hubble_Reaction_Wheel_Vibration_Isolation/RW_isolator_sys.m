clear; clc;
set(groot, 'defaultAxesFontSize', 14);
set(groot, 'defaultLineLineWidth', 1.5);

mr  = (467/9.81)*0.4;
kr  = 4.962657926523797e+06;
cr = 59.821560416979949;

mh = (467/9.81)*0.6;
ki = 5.824854448707820e+05;
ci = 8.223390454092446e+02;

F0 = [0.218061369023070   0.082518541469397   0.043985498792842   0.021859238682765];

M = [mh 0; 0 mr];
C = [cr+ci -cr; -cr cr];
K = [kr+ki -kr; -kr kr];

h     = [1.0 2.0 2.8 5.2];           % harmonic ratios
wn    = 2*pi*81.25;                  % clamped rotor resonance [rad/s]
N_max = 3000/60;                     % top wheel speed [Hz]
mlb2N = 4.44822e-3;                  % milli-lb -> N
%% Sweep
f = (0.01:0.01:100)';                % response frequency grid [Hz]
E_iso  = zeros(size(f));
E_hard = zeros(size(f));

for i = 1:numel(h)
    for j = find(f <= h(i)*N_max)'           % frequencies harmonic i reaches
        w = 2*pi*f(j);
        A = F0(i)*(w/wn)^2;                  % unbalance force amplitude [N]

        % Isolated: solve D(iw) X = F, force on rotor (second row)
        X = (K - w^2*M + 1i*w*C) \ [0; A];   % [housing; rotor], complex
        FT_iso = abs((ki + 1i*w*ci)*X(1));   % force through isolators

        % Hardmounted: housing clamped, rotor equation only
        FT_hard = A*abs((kr + 1i*w*cr)/(kr - w^2*mr + 1i*w*cr));

        % Peak hold: keep the largest value each frequency ever sees
        E_iso(j)  = max(E_iso(j),  FT_iso);
        E_hard(j) = max(E_hard(j), FT_hard);
    end
end

%% Results
[pk, j] = max(E_hard);
fprintf('Hardmounted peak: %.0f mlb at %.2f Hz (Fig. 21: 3480 mlb)\n', pk/mlb2N, f(j));
[pk, j] = max(E_iso);
fprintf('Isolated peak:    %.1f mlb at %.2f Hz\n', pk/mlb2N, f(j));

%% Plot, styled after Fig. 21
figure;
plot(f, E_hard/mlb2N, 'b', f, E_iso/mlb2N, 'r', 'LineWidth', 1.3); grid on
xlim([0 100]); ylim([0 200])
xlabel('Frequency (Hz)'); ylabel('Induced vibration level (milli-lb)')
title('Axial direction output: peak envelope, 0-3000 RPM sweep')
legend('Hardmounted RWA', 'Isolated RWA (2-DOF)', 'Location', 'northwest')
[pk, j] = max(E_hard);
text(f(j)+1, 190, sprintf('Hardmounted peak %.0f mlb', pk/mlb2N))