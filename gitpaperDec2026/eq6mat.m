%% PART 1: MODIFIED HODGKIN-HUXLEY PAIN-NEURON MODEL
% Equations (11)-(16) from the Asma-Tatyana draft.
%
% This script solves the six-variable system:
%
% y(1) = E(t)   : membrane potential, mV
% y(2) = n(t)   : potassium-channel activation gate
% y(3) = m(t)   : fast sodium-channel activation gate
% y(4) = h(t)   : fast sodium-channel inactivation gate
% y(5) = ms(t)  : slow sodium-channel activation gate
% y(6) = hs(t)  : slow sodium-channel inactivation gate
%
% Six separate JPG images are automatically saved.
%
% Unit consistency:
%   Conductance: nS
%   Voltage:     mV
%   Current:     pA
%   Capacitance: pF
%   Time:        ms
%
% Since:
%   nS * mV = pA
% and
%   pF * mV/ms = pA
%
% the voltage derivative is obtained in mV/ms.

clear;
clc;
close all;

%% 1. MODEL PARAMETERS
% Parameter values taken from the modified HH pain-neuron model.

p.Cm   = 5.0;       % Membrane capacitance, pF

p.gNaF = 25.0;      % Maximum fast sodium conductance, nS
p.gK   = 20.0;      % Maximum potassium conductance, nS
p.gL   = 5.0;       % Leak conductance, nS
p.gNaS = 100.0;     % Maximum slow sodium conductance, nS

p.ENa  = 60.0;      % Sodium reversal potential, mV
p.EK   = -75.0;     % Potassium reversal potential, mV
p.EL   = -55.0;     % Leak reversal potential, mV

% Applied current representing the noxious/pain stimulus.
% The source paper considers values including 5, 15 and 30 pA.
% We choose the middle value for this first simulation.
p.Iapp = 15.0;      % Constant applied current, pA

%% 2. SIMULATION TIME
tStart = 0.0;       % Initial time, ms
tEnd   = 500.0;     % Final time, ms

tspan = [tStart tEnd];

%% 3. INITIAL CONDITIONS
% Chosen initial membrane potential:
E0 = -60.0;         % E(0), mV

% Calculate all transition rates at E = E0.
[alpha_n0, beta_n0, ...
 alpha_m0, beta_m0, ...
 alpha_h0, beta_h0, ...
 alpha_ms0, beta_ms0, ...
 alpha_hs0, beta_hs0] = transition_rates(E0);

% Each gating variable is initially placed at its voltage-dependent
% steady-state value:
%
% q_infinity(E0) = alpha_q(E0)/(alpha_q(E0) + beta_q(E0))

n0  = alpha_n0  / (alpha_n0  + beta_n0);
m0  = alpha_m0  / (alpha_m0  + beta_m0);
h0  = alpha_h0  / (alpha_h0  + beta_h0);
ms0 = alpha_ms0 / (alpha_ms0 + beta_ms0);
hs0 = alpha_hs0 / (alpha_hs0 + beta_hs0);

% Complete initial-condition vector.
% The order MUST remain:
% [E; n; m; h; ms; hs]

y0 = [E0;
      n0;
      m0;
      h0;
      ms0;
      hs0];

% Display every parameter and initial condition in the Command Window.
fprintf('\n===============================================\n');
fprintf('PART 1: SIX-EQUATION MODIFIED HH MODEL\n');
fprintf('===============================================\n');

fprintf('\nPARAMETERS:\n');
fprintf('Cm   = %.4f pF\n', p.Cm);
fprintf('gNaF = %.4f nS\n', p.gNaF);
fprintf('gK   = %.4f nS\n', p.gK);
fprintf('gL   = %.4f nS\n', p.gL);
fprintf('gNaS = %.4f nS\n', p.gNaS);
fprintf('ENa  = %.4f mV\n', p.ENa);
fprintf('EK   = %.4f mV\n', p.EK);
fprintf('EL   = %.4f mV\n', p.EL);
fprintf('Iapp = %.4f pA\n', p.Iapp);

fprintf('\nINITIAL CONDITIONS:\n');
fprintf('E(0)  = %.8f mV\n', E0);
fprintf('n(0)  = %.8f\n', n0);
fprintf('m(0)  = %.8f\n', m0);
fprintf('h(0)  = %.8f\n', h0);
fprintf('ms(0) = %.8f\n', ms0);
fprintf('hs(0) = %.8f\n', hs0);

%% 4. SOLVE THE SIX DIFFERENTIAL EQUATIONS
% ode15s is selected because Hodgkin-Huxley systems may be numerically stiff.
%
% RelTol and AbsTol control numerical accuracy.
% MaxStep prevents MATLAB from taking excessively large time steps.
% NonNegative keeps the five gating variables nonnegative.

options = odeset( ...
    'RelTol', 1e-7, ...
    'AbsTol', 1e-9, ...
    'MaxStep', 0.1, ...
    'NonNegative', 2:6);

[t, Y] = ode15s( ...
    @(t,y) modified_HH_six_equations(t, y, p), ...
    tspan, ...
    y0, ...
    options);

%% 5. EXTRACT THE SIX SOLUTIONS
% Columns correspond exactly to the state ordering in y0.

E  = Y(:,1);        % Membrane potential
n  = Y(:,2);        % Potassium activation
m  = Y(:,3);        % Fast sodium activation
h  = Y(:,4);        % Fast sodium inactivation
ms = Y(:,5);        % Slow sodium activation
hs = Y(:,6);        % Slow sodium inactivation

%% 6. CREATE THE OUTPUT FOLDER
outputFolder = 'MHH_6eq_JPG';

if ~exist(outputFolder, 'dir')
    mkdir(outputFolder);
end

%% 7. INFORMATION FOR THE SIX SEPARATE PLOTS
solutions = {E, n, m, h, ms, hs};

plotTitles = { ...
    'Membrane Potential E(t)', ...
    'Potassium Activation Gate n(t)', ...
    'Fast Sodium Activation Gate m(t)', ...
    'Fast Sodium Inactivation Gate h(t)', ...
    'Slow Sodium Activation Gate m_s(t)', ...
    'Slow Sodium Inactivation Gate h_s(t)'};

yAxisLabels = { ...
    'E(t) (mV)', ...
    'n(t)', ...
    'm(t)', ...
    'h(t)', ...
    'm_s(t)', ...
    'h_s(t)'};

fileNames = { ...
    '01_E_membrane_potential.jpg', ...
    '02_n_potassium_activation.jpg', ...
    '03_m_fast_sodium_activation.jpg', ...
    '04_h_fast_sodium_inactivation.jpg', ...
    '05_ms_slow_sodium_activation.jpg', ...
    '06_hs_slow_sodium_inactivation.jpg'};

%% 8. DRAW AND SAVE SIX INDIVIDUAL JPG FIGURES
for figureNumber = 1:6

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

    % Save the current figure as a high-resolution JPG.
    exportgraphics( ...
        fig, ...
        fullfile(outputFolder, fileNames{figureNumber}), ...
        'Resolution', 300);
end

fprintf('\nSimulation completed successfully.\n');
fprintf('Six JPG files were saved inside:\n');
fprintf('%s\n\n', fullfile(pwd, outputFolder));


%% ============================================================
% LOCAL FUNCTION 1: SIX-EQUATION MODIFIED HH SYSTEM
% =============================================================
function dy = modified_HH_six_equations(~, y, p)

    % State variables:
    E  = y(1);      % Membrane potential, mV
    n  = y(2);      % Potassium activation
    m  = y(3);      % Fast sodium activation
    h  = y(4);      % Fast sodium inactivation
    ms = y(5);      % Slow sodium activation
    hs = y(6);      % Slow sodium inactivation

    % Calculate all voltage-dependent transition rates.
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

    %% Equation (11): membrane-potential equation
    dE_dt = ( ...
        p.Iapp ...
        - INaF ...
        - IK ...
        - IL ...
        - INaS) / p.Cm;

    %% Equation (12): potassium activation
    dn_dt = alpha_n*(1 - n) - beta_n*n;

    %% Equation (13): fast sodium activation
    dm_dt = alpha_m*(1 - m) - beta_m*m;

    %% Equation (14): fast sodium inactivation
    dh_dt = alpha_h*(1 - h) - beta_h*h;

    %% Equation (15): slow sodium activation
    dms_dt = alpha_ms*(1 - ms) - beta_ms*ms;

    %% Equation (16): slow sodium inactivation
    dhs_dt = alpha_hs*(1 - hs) - beta_hs*hs;

    % Return derivatives in the same order as the state vector.
    dy = [dE_dt;
          dn_dt;
          dm_dt;
          dh_dt;
          dms_dt;
          dhs_dt];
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

    % IMPORTANT:
    % The printed alpha_n formula in the working draft/source has a
    % sign/transcription ambiguity.
    %
    % This simulation uses the nonnegative form:
    %
    % alpha_n(E) =
    % 0.006(E+45) / [1 - exp(-(E+45)/12)]
    %
    % It has a removable singularity at E = -45 mV.
    % Its limiting value there is 0.072.

    x = E + 45.0;

    if abs(x) < 1e-7
        alpha_n = 0.072;
    else
        alpha_n = 0.006*x / (1 - exp(-x/12));
    end

    beta_n = 0.13*exp(-(E + 45)/30);

    %% Fast sodium activation rates
    alpha_m = ...
        0.115*(1 + exp((E + 70)/10)) ...
        / (1 + exp((E + 40)/42));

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