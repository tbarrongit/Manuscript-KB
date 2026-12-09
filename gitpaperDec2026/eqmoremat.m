%% ============================================================
% TWO EXTRA GRAPHS FOR THE 8-EQUATION MODEL
%
% OUTPUT:
% 1. 09_Pth_eff.jpg
% 2. 10_starred_term_eq27.jpg
%
% Same parameters + initial conditions as our previous
% 8-equation simulation.
% =============================================================

clear;
clc;
close all;

%% ============================================================
% 1. PARAMETERS
% =============================================================

p.Cm   = 5.0;       % membrane capacitance, pF

p.gNaF = 25.0;      % fast sodium conductance, nS
p.gK   = 20.0;      % potassium conductance, nS
p.gL   = 5.0;       % leak conductance, nS
p.gNaS = 100.0;     % slow sodium conductance, nS

p.ENa  = 60.0;      % sodium reversal potential, mV
p.EK   = -75.0;     % potassium reversal potential, mV
p.EL   = -55.0;     % leak reversal potential, mV

p.Iapp = 15.0;      % applied current, pA


%% NEW ADAPTIVE SHUNT PARAMETERS

p.gsh   = 10.0;     % shunt conductance, nS
p.Eref  = -65.0;    % reference potential, mV

p.tau_z = 20.0;     % z time constant, ms
p.tau_a = 200.0;    % a time constant, ms

p.k     = 300.0;    % sigmoid steepness
p.Pth   = 0.003;    % base threshold
p.gamma = 0.01;     % adaptation strength


%% ============================================================
% 2. SIMULATION TIME
% =============================================================

tspan = [0 500];    % milliseconds


%% ============================================================
% 3. INITIAL CONDITIONS
% =============================================================

% Same initial membrane voltage used previously

E0 = -60.0;         % mV


% Find steady-state initial values of gates at E0

[an,bn,am,bm,ah,bh,ams,bms,ahs,bhs] = rates(E0);

n0  = an  / (an  + bn);
m0  = am  / (am  + bm);
h0  = ah  / (ah  + bh);

ms0 = ams / (ams + bms);
hs0 = ahs / (ahs + bhs);


% Adaptive variables initially OFF

z0 = 0.0;
a0 = 0.0;


% Complete state vector:
%
% y = [E n m h ms hs z a]

y0 = [E0;
      n0;
      m0;
      h0;
      ms0;
      hs0;
      z0;
      a0];


%% ============================================================
% 4. SOLVE EQUATIONS (27)-(34)
% =============================================================

options = odeset( ...
    'RelTol',1e-7, ...
    'AbsTol',1e-9, ...
    'MaxStep',0.1);

[t,Y] = ode15s( ...
    @(t,y) model8(t,y,p), ...
    tspan, ...
    y0, ...
    options);


%% ============================================================
% 5. EXTRACT VARIABLES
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
% GRAPH 1: Pth_eff(t)
% =============================================================
%
% Equation (46):
%
% Pth_eff = Pth + gamma*a(t)

Pth_eff = p.Pth + p.gamma.*a;


fig1 = figure( ...
    'Color','w', ...
    'Position',[100 100 900 550]);

plot(t,Pth_eff,'LineWidth',1.7);

grid on;
box on;

xlabel('Time (ms)');
ylabel('P_{th,eff}(t)');

title('Effective Threshold P_{th,eff}(t)');

xlim([0 500]);

set(gca,'FontSize',12);


% SAVE JPG

exportgraphics( ...
    fig1, ...
    '09_Pth_eff.jpg', ...
    'Resolution',300);


%% ============================================================
% GRAPH 2: CIRCLED (*) PART OF EQUATION (27)
% =============================================================
%
% Professor circled:
%
% -gNaS ms^3 hs (E - ENa)
% -gsh z (E - Eref)
%
% We plot the SUM of these two terms.

star_term = ...
    -p.gNaS .* ms.^3 .* hs .* (E - p.ENa) ...
    -p.gsh  .* z .* (E - p.Eref);


fig2 = figure( ...
    'Color','w', ...
    'Position',[100 100 900 550]);

plot(t,star_term,'LineWidth',1.7);

grid on;
box on;

xlabel('Time (ms)');
ylabel('Circled (*) term (pA)');

title('Circled (*) Term from Equation (27)');

xlim([0 500]);

set(gca,'FontSize',12);


% SAVE JPG

exportgraphics( ...
    fig2, ...
    '10_starred_term_eq27.jpg', ...
    'Resolution',300);


%% ============================================================
% CONFIRMATION
% =============================================================

fprintf('\nDONE!\n');
fprintf('Created:\n');
fprintf('09_Pth_eff.jpg\n');
fprintf('10_starred_term_eq27.jpg\n');


%% ============================================================
% FUNCTION: EIGHT-EQUATION MODEL
% =============================================================

function dy = model8(~,y,p)

    % Variables

    E  = y(1);
    n  = y(2);
    m  = y(3);
    h  = y(4);
    ms = y(5);
    hs = y(6);
    z  = y(7);
    a  = y(8);


    % Voltage-dependent rates

    [an,bn,am,bm,ah,bh,ams,bms,ahs,bhs] = rates(E);


    %% P(t)

    P = ms^3 * hs;


    %% Effective threshold

    Pth_eff = p.Pth + p.gamma*a;


    %% Sigmoid response

    S = 1 / (1 + exp(-p.k*(P - Pth_eff)));


    %% Ionic currents

    INaF = p.gNaF * m^3 * h  * (E - p.ENa);

    IK   = p.gK   * n^4      * (E - p.EK);

    IL   = p.gL              * (E - p.EL);

    INaS = p.gNaS * ms^3*hs  * (E - p.ENa);


    %% Adaptive shunt current

    Ish = p.gsh * z * (E - p.Eref);


    %% Equation (27)

    dE = ( ...
        p.Iapp ...
        - INaF ...
        - IK ...
        - IL ...
        - INaS ...
        - Ish ) / p.Cm;


    %% Equations (28)-(32)

    dn  = an *(1-n)  - bn*n;

    dm  = am *(1-m)  - bm*m;

    dh  = ah *(1-h)  - bh*h;

    dms = ams*(1-ms) - bms*ms;

    dhs = ahs*(1-hs) - bhs*hs;


    %% Equation (33)

    dz = (-z + S) / p.tau_z;


    %% Equation (34)

    da = (-a + z) / p.tau_a;


    %% Return derivatives

    dy = [dE;
          dn;
          dm;
          dh;
          dms;
          dhs;
          dz;
          da];

end


%% ============================================================
% FUNCTION: RATE EQUATIONS
% =============================================================

function [an,bn,am,bm,ah,bh,ams,bms,ahs,bhs] = rates(E)

    %% alpha_n

    x = E + 45;

    if abs(x) < 1e-7

        an = 0.072;

    else

        an = 0.006*x / ...
             (1 - exp(-x/12));

    end


    %% beta_n

    bn = 0.13 * exp(-(E+45)/30);


    %% alpha_m

    am = ...
        0.115 * ...
        (1 + exp(7 + 0.1*E)) / ...
        (1 + exp((E+40)/42));


    %% beta_m

    bm = ...
        0.015 * ...
        (1 + exp((E+25)/8));


    %% alpha_h

    ah = ...
        0.012 * ...
        (1 + exp(-4.3 - 0.1*E));


    %% beta_h

    bh = ...
        1.32 / ...
        (1 + 0.2*exp((E+10)/7));


    %% alpha_ms

    ams = exp(0.0769*E - 0.553);


    %% beta_ms

    bms = exp(-0.00029*E - 2.523);


    %% alpha_hs

    ahs = ...
        0.0015 * ...
        exp(-(E+40)/30);


    %% beta_hs

    bhs = ...
        0.1 / ...
        (1 + 0.2*exp(-(E+10)/7));

end