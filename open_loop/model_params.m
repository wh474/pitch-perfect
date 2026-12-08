function models = model_params()
%MODEL_PARAMS  Linear pitch-dynamics models for the "Pitch Perfect" open-loop analysis.
%
%   models = model_params() returns a struct array. Each element has fields
%     name, short, A, B, C, D, states, units, input_unit, de_sign, source, cond
%   open_loop_analysis.m loops over every element, so adding or swapping a
%   model here is the only edit needed.
%
%   ---------------------------------------------------------------------
%   TEAMMATE HOOK (Lisa Chen's official state-space model)
%   USE_TEAM_MODEL = true loads her corrected model from ../lisa_model/pitch_model.m.
%   It is analysed as an extra model with the same figures and tables.
%   Required: input = elevator deflection in rad, output = theta in rad.
%   Each model also sets speed_states ('', 'uw' or 'ualpha') for mode labelling.
%   ---------------------------------------------------------------------
USE_TEAM_MODEL = true;

models = struct([]);

%% ======================================================================
%  Model 1: 3-state CTMS "Aircraft Pitch" model (Boeing commercial aircraft)
%  ======================================================================
%  Source: Control Tutorials for MATLAB (CTMS), Univ. of Michigan / CMU,
%  "Modeling a Pitch Controller" (Aircraft Pitch: System Modeling).
%  Verified text: https://www.ece.ualberta.ca/~tchen/ctm/examples/pitch/Mpitch.html
%  ("These values are taken from the data from one of the Boeing's
%  commercial aircraft"; steady cruise at constant altitude and velocity;
%  airspeed assumed constant, so there is no phugoid mode.)
%
%  States:
%    x1 = alpha   angle-of-attack perturbation           [rad]
%    x2 = q_hat   pitch-rate perturbation, NON-DIMENSIONAL (see note) [-]
%    x3 = theta   pitch-angle perturbation               [rad]
%  Input:  delta_e  elevator deflection                  [rad]
%  Output: theta                                          [rad]
%  Time:   seconds.
%
%  Note on 56.7 (theta_dot = 56.7 q): CTMS does not explain this factor.
%  It equals 2*U0/cbar for the Etkin & Reid 747 cruise condition used in
%  Model 2 (2*235.9/8.324 = 56.68), so q here is the non-dimensional pitch
%  rate q_hat = q*cbar/(2*U0) and 56.7*q_hat is the pitch rate in rad/s.
%  This is our inference, checked numerically in open_loop_analysis.m.
%
%  Units consistency (check 7): every A entry multiplies a state in rad (or
%  the dimensionless q_hat) and produces a rate in rad/s or 1/s; every B
%  entry is (rad/s or 1/s) per rad of elevator. No degrees appear anywhere;
%  a 1 deg step is applied as pi/180 rad.
%
%  Sign convention: CTMS does not state one. The published B has
%  B(1)>0 and B(2)>0, i.e. positive delta_e INCREASES alpha and pitch rate
%  (nose-up moment). With a conventional aft tail that is trailing-edge-UP
%  positive, the opposite of the TED-positive default. We keep the source
%  numbers unchanged so they match the tutorial the class uses.
m.name   = '3-state CTMS Boeing pitch model';
m.short  = 'ctms3';
m.A = [-0.313   56.7   0;
       -0.0139  -0.426 0;
        0       56.7   0];
m.B = [0.232; 0.0203; 0];
m.C = [0 0 1];
m.D = 0;
m.states = {'\alpha','\hat{q}','\theta'};
m.units  = {'rad','- (q c/2U_0)','rad'};
m.input_unit = 'rad';
m.de_sign = +1;   % +1: positive delta_e is nose-up (TEU); -1: TED positive (nose-down)
m.source = 'CTMS Aircraft Pitch: System Modeling (Univ. of Michigan); mirror ece.ualberta.ca/~tchen/ctm/examples/pitch/Mpitch.html';
m.cond   = 'Steady cruise, constant altitude and speed (speed not given by CTMS)';
m.params = struct();
m.speed_states = '';        % no speed state
models = [models, m]; clear m

%% ======================================================================
%  Model 2: 4-state longitudinal Boeing 747 model (Etkin & Reid)
%  ======================================================================
%  Source: B. Etkin & L.D. Reid, Dynamics of Flight: Stability and Control,
%  3rd ed., Wiley, 1996, p. 166 (Boeing 747 dimensional derivatives), as
%  coded in MIT OCW 16.333 Aircraft Stability and Control (J. How, Fall
%  2004), supporting file lecture4.m for Lecture 6:
%  https://ocw.mit.edu/courses/16-333-aircraft-stability-and-control-fall-2004/65d2451d3566ca3a6daa8171040d43d3_lecture4.m
%  Flight condition: level flight, Mach 0.8, 40,000 ft,
%  U0 = 235.9 m/s (774 ft/s), rho = 0.3045 kg/m^3, theta0 = 0.
%  Kept as a textbook reference jet transport alongside the 737 (Model 3).
%
%  States (body/stability axes, SI units):
%    x1 = u      forward-speed perturbation               [m/s]
%    x2 = w      vertical-speed perturbation (alpha = w/U0) [m/s]
%    x3 = q      pitch rate                                 [rad/s]
%    x4 = theta  pitch angle                                [rad]
%  Input:  delta_e elevator deflection                    [rad]
%  Output: theta                                           [rad]
%
%  Units consistency (check 7): derivatives are in SI (N per m/s, N per
%  rad/s, N*m per m/s, N*m*s per rad). m = W/g in kg, Iyy in kg*m^2,
%  g = 9.81 m/s^2, U0 in m/s. Row 1 and 2 of A therefore give m/s^2,
%  row 3 gives rad/s^2, row 4 rad/s; B is (m/s^2 or rad/s^2) per rad.
%  verify.py rebuilds A from the source's ENGLISH-unit branch (ft, slug,
%  lbf) and confirms the same eigenvalues, which catches unit errors.
%
%  Sign convention (Etkin): delta_e positive = trailing edge DOWN.
%  C_m_delta_e = -1.444 < 0, so positive delta_e gives a NOSE-DOWN moment.
p.Xu = -1.982e3;  p.Xw =  4.025e3;
p.Zu = -2.595e4;  p.Zw = -9.030e4;  p.Zq = -4.524e5;  p.Zwd =  1.909e3;
p.Mu =  1.593e4;  p.Mw = -1.563e5;  p.Mq = -1.521e7;  p.Mwd = -1.702e4;
p.g = 9.81;  p.theta0 = 0;  p.S = 511;  p.cbar = 8.324;
p.U0 = 235.9;  p.Iyy = 0.449e8;  p.m = 2.83176e6/p.g;  p.rho = 0.3045;
qS  = 0.5*p.rho*p.U0^2*p.S;                 % dynamic pressure * area [N]
p.Xde = -3.818e-6*qS;                       % [N/rad]
p.Zde = -0.3648*qS;                         % [N/rad]
p.Mde = -1.444*qS*p.cbar;                   % [N*m/rad]

mz = p.m - p.Zwd;                           % effective mass for w-dot [kg]
A = [p.Xu/p.m, p.Xw/p.m, 0, -p.g*cos(p.theta0);
     [p.Zu, p.Zw, p.Zq + p.m*p.U0, -p.m*p.g*sin(p.theta0)]/mz;
     [p.Mu + p.Zu*p.Mwd/mz, p.Mw + p.Zw*p.Mwd/mz, p.Mq + (p.Zq + p.m*p.U0)*p.Mwd/mz, ...
      -p.m*p.g*sin(p.theta0)*p.Mwd/mz]/p.Iyy;
     0, 0, 1, 0];
B = [p.Xde/p.m; p.Zde/mz; (p.Mde + p.Zde*p.Mwd/mz)/p.Iyy; 0];

m.name   = '4-state Boeing 747 longitudinal model (Etkin & Reid)';
m.short  = 'b747';
m.A = A;
m.B = B;
m.C = [0 0 0 1];
m.D = 0;
m.states = {'u','w','q','\theta'};
m.units  = {'m/s','m/s','rad/s','rad'};
m.input_unit = 'rad';
m.de_sign = -1;   % TED positive => nose-down
m.source = 'Etkin & Reid (1996) p.166, via MIT OCW 16.333 lecture4.m';
m.cond   = 'Level flight, M = 0.8, h = 40,000 ft, U0 = 235.9 m/s';
m.params = p;
m.speed_states = 'uw';      % u, w (alpha = w/U0)
models = [models, m]; clear m

%% ======================================================================
%  Model 3: 4-state Boeing 737 (NASA TSRV) cruise model
%  ======================================================================
%  Source: I. Kaminer, R.A. Benson, E.E. Coleman, Y.S. Ebrahimi (Boeing
%  Commercial Airplane Co.), "Design of Integrated Pitch Axis for
%  Autopilot/Autothrottle and Integrated Lateral Axis for Autopilot/Yaw
%  Damper for NASA TSRV Airplane Using Integral LQG Methodology,"
%  NASA CR-4268, Jan. 1990, Appendix A p. 82, "Nominal flight condition for
%  cruise controller design" (condition #159). Matrices were linearised by
%  Boeing (program MATGEN) from the NASA Langley TSRV Boeing 737 simulation;
%  the flight envelope is from the 737-200 operations manual (CR-4268 s.4).
%  https://ntrs.nasa.gov/api/citations/19900008323/downloads/19900008323.pdf
%  Flight condition: Mach 0.78, 35,000 ft, V_TAS = 758.85 ft/s,
%  V_CAS = 264.53 kt, W = 110,000 lb, c.g. 0.30 MAC, flaps 0, gear up,
%  trim alpha = 3.3496 deg, dynamic pressure 246.54 lb/ft^2.
%
%  As printed (ft, deg): states U [ft/s, body-axis forward speed],
%  ALPHA [deg], Q [deg/s], THETA [deg], H [ft]; input DE [deg].
%  The H column of the printed A is identically zero (H feeds nothing
%  back), so H is dropped: keeping it would only add a pole at s = 0 that
%  is unobservable from theta (it would cancel in Theta/DE).
%
%  Units consistency (check 7): CR-4268 states "units are feet and degrees
%  where appropriate". Confirmed numerically: -A(1,4)*180/pi = 32.1190
%  = g*cos(theta0) with theta0 = alpha0 = 3.3496 deg, g = 32.174 ft/s^2;
%  and -A(5,2)*57.3 = 758.85 = V_TAS (H-dot = V(theta - alpha)/57.3).
%  We convert to rad so all three models share units: with
%  T = diag(1, d, d, d), d = pi/180:  A_rad = T*A*inv(T),  B_rad = T*B/d.
%  Theta/delta_e is dimensionless (deg/deg = rad/rad), so G(s) is unchanged.
%
%  Sign convention: B(3) = -2.97967 (deg/s^2)/deg < 0, so positive DE gives
%  a NOSE-DOWN pitch acceleration: trailing-edge-down positive (standard).
Adeg = [-0.422307E-01 -0.391491E+00 -0.775813E+00 -0.560582E+00;
        -0.279749E-02 -0.542493E+00  0.999048E+00  0.247901E-05;
         0.686186E-01 -0.207439E+01 -0.907272E+00  0.170303E-03;
         0             0             0.100000E+01  0           ];
Bdeg = [-0.661506E-01; -0.321807E-01; -0.297967E+01; 0];   % DE column only
d = pi/180;  T = diag([1 d d d]);
m.name   = '4-state Boeing 737 TSRV cruise model (NASA CR-4268)';
m.short  = 'b737';
m.A = T*Adeg/T;
m.B = T*Bdeg/d;
m.C = [0 0 0 1];
m.D = 0;
m.states = {'u','\alpha','q','\theta'};
m.units  = {'ft/s','rad','rad/s','rad'};
m.input_unit = 'rad';
m.de_sign = -1;   % TED positive => nose-down
m.source = 'NASA CR-4268 (Kaminer et al., Boeing, 1990), App. A p.82, condition #159';
m.cond   = 'Cruise, M = 0.78, h = 35,000 ft, V_TAS = 758.85 ft/s, W = 110,000 lb, flaps 0';
m.params = struct('U0', 758.85, 'alpha0_deg', 3.3496, 'g', 32.174, ...
                  'Adeg', Adeg, 'Bdeg', Bdeg, 'A52_printed', -0.132435E+02);
m.speed_states = 'ualpha';  % u, alpha
models = [models, m]; clear m

%% ======================================================================
%  Optional: teammate's official model
%  ======================================================================
if USE_TEAM_MODEL
    % Lisa Chen's corrected Boeing 737-800 cruise model (../lisa_model).
    % Built from Nelson's derivative formulas with her mass/geometry data
    % (Wolfram System Modeler Boeing737800); see ../lisa_model/CHANGES.md.
    % States u, w [m/s], q [rad/s], theta [rad]; delta_e [rad], TED positive.
    % Flight condition: Mach 0.78, 35,000 ft (ISA), U0 = 231.3 m/s.
    % Units consistency (check 7): SI throughout, angles in rad; the A/B
    % entries are formed from SI derivatives, so no conversion is needed.
    here = fileparts(mfilename('fullpath'));
    addpath(fullfile(here, '..', 'lisa_model'));
    [At, Bt, Ct, Dt, info] = pitch_model();   %#ok<ASGLU>
    m.name  = '4-state Boeing 737-800 team model (L. Chen)';
    m.short = 'b738';
    m.A = At;  m.B = Bt;  m.C = Ct;  m.D = Dt;
    m.states = {'u','w','q','\theta'};
    m.units  = {'m/s','m/s','rad/s','rad'};
    m.input_unit = 'rad';
    m.de_sign = info.de_sign;   % -1: TED positive => nose-down
    m.source = 'Team model: L. Chen, lisa_model/pitch_model.m (Nelson method, Wolfram Boeing737800 data)';
    m.cond   = 'Cruise, M = 0.78, h = 10,668 m (35,000 ft), ISA, U0 = 231.3 m/s';
    m.params = info;
    m.speed_states = 'uw';
    models = [models, m];
    full = m;  clear m

    %% ------------------------------------------------------------------
    %  Reduced-order approximations of the team model (built from its A, B)
    %  ------------------------------------------------------------------
    U0 = info.U0;

    % (a) SHORT-PERIOD APPROXIMATION: speed constant during the fast motion,
    %     u = 0. Delete the u row/column -> states [w, q, theta]. theta = int q
    %     is kept so the output is still pitch angle (adds a pole at s = 0).
    m = full;
    m.name  = 'Short-period approximation of the 737-800 team model';
    m.short = 'b738sp';
    m.A = full.A(2:4, 2:4);  m.B = full.B(2:4);  m.C = [0 0 1];  m.D = 0;
    m.states = {'w','q','\theta'};  m.units = {'m/s','rad/s','rad'};
    m.source = 'Team model with u = 0 (Nelson short-period approximation)';
    m.speed_states = 'w';
    models = [models, m]; clear m

    % (b) PHUGOID APPROXIMATION (quasi-steady short period): the fast states
    %     w, q settle instantly, so w-dot = q-dot = 0 and the w- and moment
    %     equations become algebraic constraints. Eliminating w, q leaves
    %     states [u, theta]:  A_ph = A11 - A12 A22^-1 A21, B_ph = B1 - A12 A22^-1 B2.
    %     The moment equation is kept, so the elevator still reaches theta
    %     (DC gain identical to the full model). Nelson's simpler form
    %     (alpha = const, moment equation dropped) is evaluated in
    %     open_loop_analysis.m as the closed-form check; on its own it gives
    %     the wrong elevator-to-pitch gain.
    sl = [1 4];  fs = [2 3];
    A11 = full.A(sl, sl);  A12 = full.A(sl, fs);  A21 = full.A(fs, sl);  A22 = full.A(fs, fs);
    m = full;
    m.name  = 'Phugoid approximation of the 737-800 team model';
    m.short = 'b738ph';
    m.A = A11 - A12*(A22\A21);
    m.B = full.B(sl) - A12*(A22\full.B(fs));
    m.C = [0 1];  m.D = 0;
    m.states = {'u','\theta'};  m.units = {'m/s','rad'};
    m.source = 'Team model with w-dot = q-dot = 0 (quasi-steady short period)';
    m.speed_states = 'u';
    models = [models, m]; clear m
    % (c) The plain Lanchester estimate wp = sqrt(2) g/U0 has no drag and no
    %     elevator path, so it is not an input-output model; it is computed
    %     and compared in open_loop_analysis.m (reduced-models section).
end
end
