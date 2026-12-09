%% PART 2: EIGHT-EQUATION ADAPTIVE-SHUNT PAIN-NEURON MODEL
% Equations (27)-(34) from the Asma-Tatyana draft.
%
% This script solves the eight-variable system:
%
% y(1) = E(t)   : membrane potential, mV
% y(2) = n(t)   : potassium-channel activation gate
% y(3) = m(t)   : fast sodium-channel activation gate
% y(4) = h(t)   : fast sodium-channel inactivation gate
% y(5) = ms(t)  : slow sodium-channel activation gate
% y(6) = hs(t)  : slow sodium-channel inactivation gate
% y(7) = z(t)   : adaptive shunt-controller response
% y(8) = a(t)   : adaptation/history variable
%
% The model also calculates:
%
% P(t)          = ms(t)^3 * hs(t)
% Pth_eff(t)    = Pth + gamma*a(t)
% Ish(t)        = gsh*z(t)*(E(t)-Eref)
%
% Eight separate JPG images are automatically saved.
%
% Unit consistency:
%   Conductance: nS
%   Voltage:     mV
%   Current:     pA
%   Capacitance: pF
%   Time:        ms
%
% Since:
%   nS*mV = pA
% and
%   pF*mV/ms = pA
%
% dE/dt is obtained in mV/ms.

clear;
clc;
close all;

%% ============================================================
% 1. ORIGINAL MODIFIED HH PARAMETERS
% =============================================================
% These values are kept exactly the same as in Part 1.

p.Cm   = 5.0;       % Membrane capacitance, pF

p.gNaF = 25.0;      % Maximum fast sodium conductance, nS
p.gK   = 20.0;      % Maximum potassium conductance, nS
p.gL   = 5.0;       % Leak conductance, nS
p.gNaS = 100.0;     % Maximum slow sodium conductance, nS

p.ENa  = 60.0;      % Sodium reversal potential, mV
p.EK   = -75.0;     % Potassium reversal potential, mV
p.EL   = -55.0;     % Leak reversal potential, mV

% Constant applied current representing the pain/noxious stimulus.
p.Iapp = 15.0;      % Applied current, pA

%% ============================================================
% 2. NEW ADAPTIVE-SHUNT PARAMETERS
% =============================================================
% IMPORTANT:
% Numerical values for these new parameters are not yet specified in
% the draft. The following are initial simulation choices and should
% later be varied during sensitivity or bifurcation analysis.

p.gsh  = 10.0;      % Maximum shunt conductance, nS

% The shunt current pulls E toward this reference potential.
p.Eref = -65.0;     % Shunt reference potential, mV

% Time constant controlling how quickly z responds to P(t).
p.tau_z = 20.0;     % z-response time constant, ms

% Time constant controlling how quickly adaptation variable a changes.
% tau_a > tau_z means adaptation is slower than the immediate response.
p.tau_a = 200.0;    % Adaptation time constant, ms

% Steepness of the sigmoid controller.
% A larger k produces a sharper switch around the threshold.
p.k = 300.0;        % Sigmoid steepness parameter

% Basic threshold for activation of the adaptive response.
% P(t) = ms^3*hs is dimensionless, so Pth is also dimensionless.
p.Pth = 0.003;      % Base pain-activity threshold

% Strength with which adaptation a(t) increases the effective threshold.
p.gamma = 0.01;     % Adaptation-threshold coupling strength

%% ============================================================
% 3. SIMULATION TIME
% =============================================================

tStart = 0.0;       % Initial simulation time, ms
tEnd   = 500.0;     % Final simulation time, ms

tspan = [tStart tEnd];

%% ============================================================
% 4. INITIAL CONDITIONS
% =============================================================
% The first six initial conditions are kept the same as in Part 1.

E0 = -60.0;         % Initial membrane potential, mV

% Calculate all transition rates at E = E0.
[alpha_n0, beta_n0, ...
 alpha_m0, beta_m0, ...
 alpha_h0, beta_h0, ...
 alpha_ms0, beta_ms0, ...
 alpha_hs0, beta_hs0] = transition_rates(E0);

% Initial gating variables are placed at their voltage-dependent
% steady-state values:
%
% q_infinity(E0) = alpha_q(E0)/(alpha_q(E0) + beta_q(E0))

n0  = alpha_n0  / (alpha_n0  + beta_n0);
m0  = alpha_m0  / (alpha_m0  + beta_m0);
h0  = alpha_h0  / (alpha_h0  + beta_h0);
ms0 = alpha_ms0 / (alpha_ms0 + beta_ms0);
hs0 = alpha_hs0 / (alpha_hs0 + beta_hs0);

% Initial conditions for the two new variables.
%
% z(0) = 0:
% Adaptive shunt is initially switched off.
%
% a(0) = 0:
% No previous adaptation/history is assumed initially.

z0 = 0.0;
a0 = 0.0;

% Initial pain-activity index.
P0 = ms0^3 * hs0;

% Initial effective threshold.
Pth_eff0 = p.Pth + p.gamma*a0;

% Complete initial-condition vector.
%
% The order MUST remain:
%
% [E; n; m; h; ms; hs; z; a]

y0 = [E0;
      n0;
      m0;
      h0;
      ms0;
      hs0;
      z0;
      a0];

%% ============================================================
% 5. DISPLAY ALL PARAMETERS AND INITIAL CONDITIONS
% =============================================================

fprintf('\n====================================================\n');
fprintf('PART 2: EIGHT-EQUATION ADAPTIVE-SHUNT MODEL\n');
fprintf('====================================================\n');

fprintf('\nORIGINAL HH PARAMETERS:\n');
fprintf('Cm     = %.6f pF\n', p.Cm);
fprintf('gNaF   = %.6f nS\n', p.gNaF);
fprintf('gK     = %.6f nS\n', p.gK);
fprintf('gL     = %.6f nS\n', p.gL);
fprintf('gNaS   = %.6f nS\n', p.gNaS);
fprintf('ENa    = %.6f mV\n', p.ENa);
fprintf('EK     = %.6f mV\n', p.EK);
fprintf('EL     = %.6f mV\n', p.EL);
fprintf('Iapp   = %.6f pA\n', p.Iapp);

fprintf('\nADAPTIVE-SHUNT PARAMETERS:\n');
fprintf('gsh    = %.6f nS\n', p.gsh);
fprintf('Eref   = %.6f mV\n', p.Eref);
fprintf('tau_z  = %.6f ms\n', p.tau_z);
fprintf('tau_a  = %.6f ms\n', p.tau_a);
fprintf('k      = %.6f\n', p.k);
fprintf('Pth    = %.8f\n', p.Pth);
fprintf('gamma  = %.8f\n', p.gamma);

fprintf('\nINITIAL CONDITIONS:\n');
fprintf('E(0)       = %.8f mV\n', E0);
fprintf('n(0)       = %.8f\n', n0);
fprintf('m(0)       = %.8f\n', m0);
fprintf('h(0)       = %.8f\n', h0);
fprintf('ms(0)      = %.8f\n', ms0);
fprintf('hs(0)      = %.8f\n', hs0);
fprintf('z(0)       = %.8f\n', z0);
fprintf('a(0)       = %.8f\n', a0);
fprintf('P(0)       = %.8f\n', P0);
fprintf('Pth_eff(0) = %.8f\n', Pth_eff0);

%% ============================================================
% 6. SOLVE EQUATIONS (27)-(34)
% =============================================================
% ode15s is suitable because Hodgkin-Huxley systems may be stiff.
%
% RelTol and AbsTol control numerical accuracy.
% MaxStep prevents excessively large solver steps.
%
% States 2 through 8 are constrained to remain nonnegative:
% n, m, h, ms, hs, z and a.

options = odeset( ...
    'RelTol', 1e-7, ...
    'AbsTol', 1e-9, ...
    'MaxStep', 0.1, ...
    'NonNegative', 2:8);

[t, Y] = ode15s( ...
    @(t,y) adaptive_shunt_eight_equations(t, y, p), ...
    tspan, ...
    y0, ...
    options);

%% ============================================================
% 7. EXTRACT THE EIGHT SOLUTIONS
% =============================================================
% Each column of Y corresponds to one state variable.

E  = Y(:,1);        % Membrane potential
n  = Y(:,2);        % Potassium activation
m  = Y(:,3);        % Fast sodium activation
h  = Y(:,4);        % Fast sodium inactivation
ms = Y(:,5);        % Slow sodium activation
hs = Y(:,6);        % Adaptive sodium inactivation
z  = Y(:,7);        % Adaptive shunt response
a  = Y(:,8);        % Adaptation/history variable

%% ============================================================
% 8. CALCULATE AUXILIARY QUANTITIES
% =============================================================

% Equation (45):
P = ms.^3 .* hs;

% Equation (46):
Pth_eff = p.Pth + p.gamma.*a;

% Adaptive shunt current:
Ish = p.gsh .* z .* (E - p.Eref);

fprintf('\nFINAL VALUES AT t = %.2f ms:\n', t(end));
fprintf('E(end)       = %.8f mV\n', E(end));
fprintf('n(end)       = %.8f\n', n(end));
fprintf('m(end)       = %.8f\n', m(end));
fprintf('h(end)       = %.8f\n', h(end));
fprintf('ms(end)      = %.8f\n', ms(end));
fprintf('hs(end)      = %.8f\n', hs(end));
fprintf('z(end)       = %.8f\n', z(end));
fprintf('a(end)       = %.8f\n', a(end));
fprintf('P(end)       = %.8f\n', P(end));
fprintf('Pth_eff(end) = %.8f\n', Pth_eff(end));
fprintf('Ish(end)     = %.8f pA\n', Ish(end));

%% ============================================================
% 9. CREATE THE OUTPUT FOLDER
% =============================================================

outputFolder = 'Adaptive_Shunt_8eq_JPG';

if ~exist(outputFolder, 'dir')
    mkdir(outputFolder);
end

%% ============================================================
% 10. INFORMATION FOR THE EIGHT SEPARATE FIGURES
% =============================================================

solutions = {E, n, m, h, ms, hs, z, a};

plotTitles = { ...
    'Membrane Potential E(t)', ...
    'Potassium Activation Gate n(t)', ...
    'Fast Sodium Activation Gate m(t)', ...
    'Fast Sodium Inactivation Gate h(t)', ...
    'Slow Sodium Activation Gate m_s(t)', ...
    'Slow Sodium Inactivation Gate h_s(t)', ...
    'Adaptive Shunt Response z(t)', ...
    'Adaptation Variable a(t)'};

yAxisLabels = { ...
    'E(t) (mV)', ...
    'n(t)', ...
    'm(t)', ...
    'h(t)', ...
    'm_s(t)', ...
    'h_s(t)', ...
    'z(t)', ...
    'a(t)'};

fileNames = { ...
    '01_E_membrane_potential.jpg', ...
    '02_n_potassium_activation.jpg', ...
    '03_m_fast_sodium_activation.jpg', ...
    '04_h_fast_sodium_inactivation.jpg', ...
    '05_ms_slow_sodium_activation.jpg', ...
    '06_hs_slow_sodium_inactivation.jpg', ...
    '07_z_adaptive_shunt_response.jpg', ...
    '08_a_adaptation_variable.jpg'};

%% ============================================================
% 11. DRAW AND SAVE EIGHT INDIVIDUAL JPG FIGURES
% =============================================================

for figureNumber = 1:8

    fig = figure( ...
        'Color', 'w', ...
        'Position', [100 100 900 550]);

    plot(t, solutions{figureNumber}, ...
        'LineWidth', 1.5);

    grid on;
    box on;

    xlabel('Time (ms)', 'FontSize', 12);
    ylabel(yAxisLabels{figureNumber}, 'FontSize', 12);

    title(plotTitles{figureNumber}, ...
        'FontSize', 14, ...
        'FontWeight', 'bold');

    xlim([tStart tEnd]);

    set(gca, ...
        'FontSize', 11, ...
        'LineWidth', 1);

    % Save the current figure as a 300-dpi JPG.
    exportgraphics( ...
        fig, ...
        fullfile(outputFolder, fileNames{figureNumber}), ...
        'Resolution', 300);
end

fprintf('\nSimulation completed successfully.\n');
fprintf('Eight JPG files were saved inside:\n');
fprintf('%s\n\n', fullfile(pwd, outputFolder));


%% ============================================================
% LOCAL FUNCTION 1: EIGHT-EQUATION ADAPTIVE-SHUNT SYSTEM
% =============================================================
function dy = adaptive_shunt_eight_equations(~, y, p)

    %% State variables

    E  = y(1);      % Membrane potential, mV
    n  = y(2);      % Potassium activation
    m  = y(3);      % Fast sodium activation
    h  = y(4);      % Fast sodium inactivation
    ms = y(5);      % Slow sodium activation
    hs = y(6);      % Slow sodium inactivation
    z  = y(7);      % Adaptive shunt response
    a  = y(8);      % Adaptation/history variable

    %% Voltage-dependent transition rates

    [alpha_n, beta_n, ...
     alpha_m, beta_m, ...
     alpha_h, beta_h, ...
     alpha_ms, beta_ms, ...
     alpha_hs, beta_hs] = transition_rates(E);

    %% Ionic currents

    % Fast sodium current:
    INaF = p.gNaF * m^3 * h * (E - p.ENa);

    % Potassium current:
    IK = p.gK * n^4 * (E - p.EK);

    % Leak current:
    IL = p.gL * (E - p.EL);

    % Slow sodium/Nav1.8 current:
    INaS = p.gNaS * ms^3 * hs * (E - p.ENa);

    %% Adaptive quantities

    % Equation (45):
    % Slow sodium activity index.
    P = ms^3 * hs;

    % Equation (46):
    % Adaptation raises the effective threshold.
    Pth_eff = p.Pth + p.gamma*a;

    % Sigmoid controller input:
    %
    % sigmoidInput > 0 when P > Pth_eff.
    % sigmoidInput < 0 when P < Pth_eff.
    sigmoidInput = p.k*(P - Pth_eff);

    % Limit the exponential argument to avoid numerical overflow.
    sigmoidInput = max(min(sigmoidInput, 60), -60);

    % Bounded sigmoid response between approximately 0 and 1.
    sigmoidResponse = 1/(1 + exp(-sigmoidInput));

    % Adaptive shunt current:
    Ish = p.gsh * z * (E - p.Eref);

    %% Equation (27): membrane-potential equation

    dE_dt = ( ...
        p.Iapp ...
        - INaF ...
        - IK ...
        - IL ...
        - INaS ...
        - Ish) / p.Cm;

    %% Equation (28): potassium activation

    dn_dt = alpha_n*(1 - n) - beta_n*n;

    %% Equation (29): fast sodium activation

    dm_dt = alpha_m*(1 - m) - beta_m*m;

    %% Equation (30): fast sodium inactivation

    dh_dt = alpha_h*(1 - h) - beta_h*h;

    %% Equation (31): slow sodium activation

    dms_dt = alpha_ms*(1 - ms) - beta_ms*ms;

    %% Equation (32): slow sodium inactivation

    dhs_dt = alpha_hs*(1 - hs) - beta_hs*hs;

    %% Equation (33): adaptive shunt-response variable

    % Original equation:
    %
    % tau_z*dz/dt = -z + sigmoidResponse
    %
    % Therefore:
    %
    % dz/dt = (-z + sigmoidResponse)/tau_z

    dz_dt = (-z + sigmoidResponse)/p.tau_z;

    %% Equation (34): adaptation/history variable

    % Original equation:
    %
    % tau_a*da/dt = -a + z
    %
    % Therefore:
    %
    % da/dt = (-a + z)/tau_a

    da_dt = (-a + z)/p.tau_a;

    %% Return derivatives in the same order as the state vector

    dy = [dE_dt;
          dn_dt;
          dm_dt;
          dh_dt;
          dms_dt;
          dhs_dt;
          dz_dt;
          da_dt];
end


%% ============================================================
% LOCAL FUNCTION 2: VOLTAGE-DEPENDENT TRANSITION RATES
% =============================================================
function [alpha_n, beta_n, ...
          alpha_m, beta_m, ...
          alpha_h, beta_h, ...
          alpha_ms, beta_ms, ...
          alpha_hs, beta_hs] = transition_rates(E)

    %% Potassium activation rates

    % This is the same numerically stable alpha_n expression used
    % in Part 1.
    %
    % alpha_n(E) =
    %
    % 0.006(E+45) / [1-exp(-(E+45)/12)]
    %
    % At E = -45 mV, the expression has a removable singularity.
    % Its limiting value is 0.072.

    x = E + 45.0;

    if abs(x) < 1e-7
        alpha_n = 0.072;
    else
        alpha_n = 0.006*x/(1 - exp(-x/12));
    end

    beta_n = 0.13*exp(-(E + 45)/30);

    %% Fast sodium activation rates

    alpha_m = ...
        0.115*(1 + exp((E + 70)/10)) ...
        /(1 + exp((E + 40)/42));

    beta_m = ...
        0.015*(1 + exp((E + 25)/8));

    %% Fast sodium inactivation rates

    alpha_h = ...
        0.012*(1 + exp(-(E + 43)/10));

    beta_h = ...
        1.32/(1 + 0.2*exp((E + 10)/7));

    %% Slow sodium activation rates

    alpha_ms = exp(0.0769*E - 0.553);

    beta_ms = exp(-0.00029*E - 2.523);

    %% Slow sodium inactivation rates

    alpha_hs = ...
        0.0015*exp(-(E + 40)/30);

    beta_hs = ...
        0.1/(1 + 0.2*exp(-(E + 10)/7));
end