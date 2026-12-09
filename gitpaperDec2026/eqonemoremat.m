%% ============================================================
%  GRAPH 11: P(t) = m_s^3 * h_s
%  Adaptive Hodgkin-Huxley Model - Equations (27)-(34)
%  State order:
%  Y = [E, n, m, h, ms, hs, z, a]
% =============================================================

clear;
clc;
close all;

%% ============================================================
% PARAMETERS
% =============================================================

p.Cm   = 5;       % pF

p.gNaF = 25;      % nS
p.gK   = 20;      % nS
p.gL   = 5;       % nS
p.gNaS = 100;     % nS

p.ENa  = 60;      % mV
p.EK   = -75;     % mV
p.EL   = -55;     % mV

p.I    = 15;      % pA


% Adaptive shunt parameters
p.gsh   = 10;     % nS
p.Eref  = -65;    % mV

p.tau_z = 20;     % ms
p.tau_a = 200;    % ms

p.k     = 300;
p.Pth   = 0.003;
p.gamma = 0.01;


%% ============================================================
% INITIAL CONDITIONS
% =============================================================

E0 = -60;         % mV

% Get transition rates at initial voltage
[an,bn,am,bm,ah,bh,ams,bms,ahs,bhs] = rates(E0);

% Initial gating variables = steady-state values
n0  = an  / (an  + bn);
m0  = am  / (am  + bm);
h0  = ah  / (ah  + bh);
ms0 = ams / (ams + bms);
hs0 = ahs / (ahs + bhs);

% Adaptive variables start at zero
z0 = 0;
a0 = 0;

% Complete initial state vector
Y0 = [E0; n0; m0; h0; ms0; hs0; z0; a0];


%% Display initial conditions
fprintf('Initial conditions:\n');
fprintf('E  = %.8f mV\n',E0);
fprintf('n  = %.8f\n',n0);
fprintf('m  = %.8f\n',m0);
fprintf('h  = %.8f\n',h0);
fprintf('ms = %.8f\n',ms0);
fprintf('hs = %.8f\n',hs0);
fprintf('z  = %.8f\n',z0);
fprintf('a  = %.8f\n\n',a0);


%% ============================================================
% SIMULATION
% =============================================================

tspan = [0 500];       % ms

options = odeset('RelTol',1e-8,'AbsTol',1e-10);

[t,Y] = ode15s(@(t,Y) HH8(t,Y,p), ...
               tspan,Y0,options);


%% ============================================================
% EXTRACT VARIABLES
% =============================================================

E  = Y(:,1);
n  = Y(:,2);
m  = Y(:,3);
h  = Y(:,4);
ms = Y(:,5);
hs = Y(:,6);
z  = Y(:,7);
a  = Y(:,8);


%% ============================================================
% CALCULATE P(t)
%
% Equation (45):
%
%       P(t) = m_s(t)^3 * h_s(t)
%
% =============================================================

P = (ms.^3) .* hs;


%% ============================================================
% GRAPH 11
% =============================================================

figure;

plot(t,P,'LineWidth',2);

grid on;

xlabel('Time (ms)');
ylabel('P(t) = m_s^3 h_s');

title('Slow Sodium Activation Index P(t)');

set(gca,'FontSize',12);

%% Save as JPG
saveas(gcf,'11_P_t.jpg');


%% ============================================================
% CONFIRM FILE
% =============================================================

fprintf('Simulation complete.\n');
fprintf('Graph saved as: 11_P_t.jpg\n');



%% ============================================================
% 8-STATE ADAPTIVE HODGKIN-HUXLEY MODEL
% Equations (27)-(34)
% =============================================================

function dY = HH8(~,Y,p)

    % ---------------------------------------------------------
    % State variables
    % ---------------------------------------------------------

    E  = Y(1);
    n  = Y(2);
    m  = Y(3);
    h  = Y(4);
    ms = Y(5);
    hs = Y(6);
    z  = Y(7);
    a  = Y(8);


    % ---------------------------------------------------------
    % Transition rates
    % ---------------------------------------------------------

    [an,bn,am,bm,ah,bh,ams,bms,ahs,bhs] = rates(E);


    % ---------------------------------------------------------
    % P(t) = ms^3 hs
    % ---------------------------------------------------------

    P = ms^3 * hs;


    % ---------------------------------------------------------
    % Effective threshold
    %
    % Pth_eff = Pth + gamma*a
    % ---------------------------------------------------------

    Pth_eff = p.Pth + p.gamma*a;


    % ---------------------------------------------------------
    % Controller sigmoid
    % ---------------------------------------------------------

    S = 1 / (1 + exp(-p.k*(P - Pth_eff)));


    % ---------------------------------------------------------
    % Equation (27): membrane voltage
    % ---------------------------------------------------------

    INaF = p.gNaF * m^3  * h  * (E - p.ENa);

    IK   = p.gK   * n^4       * (E - p.EK);

    IL   = p.gL               * (E - p.EL);

    INaS = p.gNaS * ms^3 * hs * (E - p.ENa);

    Ish  = p.gsh  * z         * (E - p.Eref);


    dE = ( ...
          p.I ...
          - INaF ...
          - IK ...
          - IL ...
          - INaS ...
          - Ish ...
         ) / p.Cm;


    % ---------------------------------------------------------
    % Equations (28)-(32): gating variables
    % ---------------------------------------------------------

    dn  = an  * (1-n)  - bn  * n;

    dm  = am  * (1-m)  - bm  * m;

    dh  = ah  * (1-h)  - bh  * h;

    dms = ams * (1-ms) - bms * ms;

    dhs = ahs * (1-hs) - bhs * hs;


    % ---------------------------------------------------------
    % Equation (33): adaptive shunt response z
    %
    % tau_z dz/dt = -z + S
    % ---------------------------------------------------------

    dz = (-z + S) / p.tau_z;


    % ---------------------------------------------------------
    % Equation (34): adaptation variable a
    %
    % tau_a da/dt = -a + z
    % ---------------------------------------------------------

    da = (-a + z) / p.tau_a;


    % Complete derivative vector
    dY = [dE;
          dn;
          dm;
          dh;
          dms;
          dhs;
          dz;
          da];

end



%% ============================================================
% TRANSITION RATE FUNCTIONS
% Equations (35)-(44)
% =============================================================

function [an,bn,am,bm,ah,bh,ams,bms,ahs,bhs] = rates(E)

    % ---------------------------------------------------------
    % alpha_n
    %
    % Same corrected form used in our previous MATLAB work:
    %
    % 0.006(E+45)
    % -----------------------
    % 1-exp(-(E+45)/12)
    %
    % At E = -45 mV, use limiting value 0.072
    % ---------------------------------------------------------

    x = E + 45;

    if abs(x) < 1e-7
        an = 0.072;
    else
        an = 0.006*x / (1-exp(-x/12));
    end


    % beta_n
    bn = 0.13 * exp(-(E+45)/30);


    % alpha_m
    am = 0.115 * ...
        (1 + exp(7 + 0.1*E)) / ...
        (1 + exp((E+40)/42));


    % beta_m
    bm = 0.015 * ...
        (1 + exp((E+25)/8));


    % alpha_h
    ah = 0.012 * ...
        (1 + exp(-4.3 - 0.1*E));


    % beta_h
    bh = 1.32 / ...
        (1 + 0.2*exp((E+10)/7));


    % alpha_ms
    ams = exp(0.0769*E - 0.553);


    % beta_ms
    bms = exp(-0.00029*E - 2.523);


    % alpha_hs
    ahs = 0.0015 * ...
        exp(-(E+40)/30);


    % beta_hs
    bhs = 0.1 / ...
        (1 + 0.2*exp(-(E+10)/7));

end
